"""The end-to-end analysis pipeline.

This is the orchestration layer: it resolves an input, retrieves what it can,
runs the analysis modules in order, writes everything into a run record and
returns a result whose every scientific value carries provenance.

Two properties worth noting:

* **Degradation is explicit.**  Every stage can fail or be skipped - no
  network, no KLIFS annotation, no pocket engine installed - and in each case
  the pipeline records *why* that stage is absent and carries on.  A missing
  stage never becomes a silent default.
* **The run record is the deliverable.**  The returned object is a convenience;
  the directory written under ``runs_dir`` is what makes the analysis
  reproducible, and it contains the inputs, the environment manifest, every
  engine command line and all outputs.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any

from ..core.config import Config, load_config
from ..core.errors import DataSourceError, EngineError, InputError
from ..core.provenance import Caveat, Evidence
from ..data.alphafold import AlphaFoldClient
from ..data.cache import Cache
from ..data.fetch import Fetcher
from ..data.interpro import InterProClient
from ..data.klifs import KlifsClient
from ..data.rcsb import RcsbClient
from ..data.uniprot import UniProtClient
from ..engines.base import EngineRegistry
from ..io.formats import InputKind, detect_identifier, detect_structure_format
from ..io.prepare import PreparationMode, PreparationRequest, prepare_structure, write_pdb
from ..io.structure import ParsedStructure, parse_structure
from ..runs.store import RunRecord, RunStore
from .classification import classify_protein
from .covalent import assess_covalent_potential
from .kinase import annotate_kinase_structure
from .motifs import find_motifs
from .pockets import PocketEngineResult, build_consensus, detect_pockets_grid
from .selectivity import build_selectivity_rationale

__all__ = ["AnalysisRequest", "AnalysisResult", "Pipeline"]


@dataclasses.dataclass(slots=True)
class AnalysisRequest:
    """What the user asked for."""

    input: str
    """A PDB ID, UniProt accession, AlphaFold identifier, sequence, or a path."""
    input_is_path: bool = False
    chain_id: str | None = None
    preparation_mode: PreparationMode = PreparationMode.PROTEIN_WITH_COFACTORS
    ligand_smiles: str | None = None
    ligand_label: str | None = None
    mutations: tuple[str, ...] = ()
    run_pocket_detection: bool = True
    run_selectivity: bool = False
    selectivity_comparison_pdb_ids: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["preparation_mode"] = self.preparation_mode.value
        return d


@dataclasses.dataclass(slots=True)
class AnalysisResult:
    """Everything the pipeline established, with provenance throughout."""

    run_id: str
    run_dir: Path
    request: AnalysisRequest
    input_kind: str
    resolved_identifier: str
    stages: dict[str, str]
    """Stage name -> ``completed``, ``skipped: <reason>`` or ``failed: <reason>``."""
    structure: dict[str, Any] | None = None
    preparation: Evidence[Any] | None = None
    motifs: Evidence[Any] | None = None
    classification: Evidence[Any] | None = None
    kinase: Evidence[Any] | None = None
    pockets: Evidence[Any] | None = None
    interactions: Evidence[Any] | None = None
    covalent: Evidence[Any] | None = None
    mutations: list[Evidence[Any]] = dataclasses.field(default_factory=list)
    selectivity: Evidence[Any] | None = None
    sources: list[dict[str, Any]] = dataclasses.field(default_factory=list)
    caveats: list[Caveat] = dataclasses.field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        def ev(evidence: Evidence[Any] | None) -> dict[str, Any] | None:
            return evidence.to_dict() if evidence is not None else None

        return {
            "run_id": self.run_id,
            "run_dir": str(self.run_dir),
            "request": self.request.to_dict(),
            "input_kind": self.input_kind,
            "resolved_identifier": self.resolved_identifier,
            "stages": self.stages,
            "structure": self.structure,
            "preparation": ev(self.preparation),
            "motifs": ev(self.motifs),
            "classification": ev(self.classification),
            "kinase_annotation": ev(self.kinase),
            "pockets": ev(self.pockets),
            "interactions": ev(self.interactions),
            "covalent": ev(self.covalent),
            "mutations": [ev(m) for m in self.mutations],
            "selectivity": ev(self.selectivity),
            "sources": self.sources,
            "caveats": [c.to_dict() for c in self.caveats],
        }


class Pipeline:
    """Runs the full analysis for one input."""

    def __init__(self, config: Config | None = None) -> None:
        self.config = config or load_config()
        self.cache = Cache(self.config.cache_dir)
        self.fetcher = Fetcher(self.config, self.cache)
        self.rcsb = RcsbClient(self.fetcher)
        self.alphafold = AlphaFoldClient(self.fetcher)
        self.uniprot = UniProtClient(self.fetcher)
        self.interpro = InterProClient(self.fetcher)
        self.klifs = KlifsClient(self.fetcher)
        self.engines = EngineRegistry(self.config)
        self.runs = RunStore(self.config.runs_dir)

    # ------------------------------------------------------------------- entry

    def analyse(self, request: AnalysisRequest) -> AnalysisResult:
        record = self.runs.create(
            analysis="universal_protein_analysis",
            request=request.to_dict(),
            engine_registry=self.engines,
            config=self.config,
        )
        stages: dict[str, str] = {}
        sources: list[dict[str, Any]] = []
        caveats: list[Caveat] = []

        with record:
            result = AnalysisResult(
                run_id=record.run_id,
                run_dir=record.root,
                request=request,
                input_kind="unknown",
                resolved_identifier=request.input,
                stages=stages,
                sources=sources,
                caveats=caveats,
            )

            payload, kind, identifier, uniprot_accession, is_predicted = self._resolve_input(
                request, record, stages, sources, caveats
            )
            result.input_kind = kind.value
            result.resolved_identifier = identifier

            sequence: str | None = None
            parsed: ParsedStructure | None = None

            if payload is not None:
                parsed, sequence = self._parse_stage(
                    payload, identifier, request, record, stages, caveats, is_predicted
                )
            elif kind in (InputKind.SEQUENCE, InputKind.FASTA):
                sequence = _sequence_from_payload(identifier, kind)
                stages["parse_structure"] = "skipped: sequence input, no coordinates"
            if parsed is not None:
                result.structure = parsed.to_dict()
                record.write_output("structure", parsed.to_dict())

            # ----------------------------------------------------- preparation
            prepared = parsed
            if parsed is not None:
                try:
                    # A ligand the caller named must survive preparation, or the
                    # contact and covalent stages measure against a structure
                    # that no longer contains it and report "no nucleophile in
                    # range" for a ligand that is demonstrably bound.
                    prepared, prep_evidence = prepare_structure(
                        parsed,
                        PreparationRequest(
                            mode=request.preparation_mode,
                            keep_heterogroups=_heterogroup_names(request.ligand_label),
                        ),
                    )
                    result.preparation = prep_evidence
                    record.write_output("preparation", prep_evidence)
                    stages["prepare"] = "completed"
                    pdb_text = write_pdb(prepared)
                    prepared_path = record.outputs_dir / "prepared.pdb"
                    prepared_path.write_text(pdb_text, encoding="utf-8")
                except Exception as exc:  # noqa: BLE001 - recorded, not hidden
                    stages["prepare"] = f"failed: {type(exc).__name__}: {exc}"
                    caveats.append(
                        Caveat("preparation_failed", f"Structure preparation failed: {exc}")
                    )

            # --------------------------------------------------------- annotation
            uniprot_evidence = None
            interpro_evidence = None
            if uniprot_accession:
                uniprot_evidence, interpro_evidence = self._annotation_stage(
                    uniprot_accession, record, stages, sources, caveats
                )
                if (
                    sequence is None
                    and uniprot_evidence is not None
                    and uniprot_evidence.is_known
                ):
                    sequence = uniprot_evidence.value.sequence
            else:
                stages["annotation"] = (
                    "skipped: no UniProt accession available for this input, so "
                    "curated annotation and domain assignment are unavailable"
                )
                caveats.append(
                    Caveat(
                        "no_accession",
                        "Without a UniProt accession, domain annotation falls back "
                        "to motif patterns only. Supply an accession for a "
                        "defensible classification.",
                    )
                )

            # ------------------------------------------------------------ motifs
            domain_range = None
            if uniprot_evidence is not None and uniprot_evidence.is_known:
                pk = uniprot_evidence.value.protein_kinase_domains
                if pk and pk[0].start and pk[0].end:
                    domain_range = (pk[0].start, pk[0].end)

            if sequence:
                result.motifs = find_motifs(sequence, window=domain_range)
                record.write_output("motifs", result.motifs)
                stages["motifs"] = "completed"
            else:
                stages["motifs"] = "skipped: no sequence available"

            # -------------------------------------------------------------- KLIFS
            klifs_evidence = None
            if kind is InputKind.PDB_ID or (parsed is not None and len(identifier) == 4):
                try:
                    klifs_evidence = self.klifs.structures_for_pdb(identifier)
                    stages["klifs"] = (
                        "completed" if klifs_evidence.is_known
                        else f"no annotation: {klifs_evidence.caveats[0].message}"
                    )
                    if klifs_evidence.source:
                        sources.append(klifs_evidence.source.to_dict())
                    record.write_output("klifs", klifs_evidence)
                except DataSourceError as exc:
                    stages["klifs"] = f"failed: {exc}"
                    caveats.append(
                        Caveat(
                            "klifs_unreachable",
                            f"KLIFS could not be reached ({exc}); kinase pocket "
                            "numbering and curated conformational state are "
                            "unavailable for this run.",
                        )
                    )
            else:
                stages["klifs"] = "skipped: KLIFS is indexed by PDB entry"

            # ----------------------------------------------------- classification
            result.classification = classify_protein(
                uniprot=uniprot_evidence,
                interpro=interpro_evidence,
                motifs=result.motifs,
                klifs=klifs_evidence,
                sequence_length=len(sequence) if sequence else None,
            )
            record.write_output("classification", result.classification)
            stages["classification"] = "completed"

            is_kinase = (
                result.classification.is_known
                and result.classification.value.kinase_verdict.value.startswith(
                    ("kinase", "pseudokinase")
                )
            )

            # ------------------------------------------------- kinase annotation
            if prepared is not None and is_kinase:
                result.kinase = annotate_kinase_structure(
                    prepared,
                    chain_id=request.chain_id,
                    klifs=klifs_evidence,
                    domain_range=domain_range,
                )
                record.write_output("kinase_annotation", result.kinase)
                stages["kinase_annotation"] = (
                    "completed" if result.kinase.is_known
                    else f"insufficient: {result.kinase.caveats[0].message}"
                )
            elif prepared is None:
                stages["kinase_annotation"] = "skipped: no structure"
            else:
                stages["kinase_annotation"] = (
                    "skipped: the protein was not established to be a kinase "
                    f"(verdict: {result.classification.value.kinase_verdict.value})"
                    if result.classification.is_known
                    else "skipped: classification abstained"
                )

            # ------------------------------------------------------------ pockets
            if prepared is not None and request.run_pocket_detection:
                result.pockets = self._pocket_stage(
                    prepared, result, record, stages, caveats
                )

            # ------------------------------------------------------- interactions
            if prepared is not None:
                result.interactions = self._interaction_stage(
                    record, stages, caveats, ligand_label=request.ligand_label
                )

            # ----------------------------------------------------------- covalent
            if prepared is not None:
                pocket_labels: tuple[str, ...] = ()
                if result.pockets is not None and result.pockets.is_known and result.pockets.value.pockets:
                    pocket_labels = result.pockets.value.pockets[0].residue_labels
                result.covalent = assess_covalent_potential(
                    prepared,
                    ligand_label=request.ligand_label,
                    ligand_smiles=request.ligand_smiles,
                    chain_id=request.chain_id,
                    kinase=result.kinase,
                    pocket_residue_labels=pocket_labels,
                )
                record.write_output("covalent", result.covalent)
                stages["covalent"] = "completed"

            # ---------------------------------------------------------- mutations
            if request.mutations:
                if prepared is None:
                    stages["mutations"] = "skipped: mutation analysis needs a structure"
                else:
                    from .mutations import assess_mutation

                    for mutation in request.mutations:
                        try:
                            result.mutations.append(
                                assess_mutation(
                                    prepared,
                                    mutation,
                                    kinase=result.kinase,
                                    uniprot=uniprot_evidence,
                                    ligand_label=request.ligand_label,
                                )
                            )
                        except ValueError as exc:
                            caveats.append(
                                Caveat("mutation_unparsed", f"{mutation!r}: {exc}")
                            )
                    record.write_output("mutations", list(result.mutations))
                    stages["mutations"] = "completed"

            # -------------------------------------------------------- selectivity
            if request.run_selectivity:
                result.selectivity = self._selectivity_stage(
                    request, klifs_evidence, record, stages, caveats
                )

            # ------------------------------------------------------------ wrap-up
            if parsed is not None:
                caveats.extend(parsed.caveats)
            record.write_output("stages", stages)
            record.write_output("caveats", [c.to_dict() for c in caveats])
            record.write_output("sources", sources)
            # The whole serialised result, so that a finished run can be read
            # back and displayed later without re-running anything.  A run that
            # cannot be re-read is not reproducible in any useful sense.
            record.write_output("result", result.to_dict())
            record.set_status("completed")

        return result

    # ------------------------------------------------------------------ stages

    def _resolve_input(
        self,
        request: AnalysisRequest,
        record: RunRecord,
        stages: dict[str, str],
        sources: list[dict[str, Any]],
        caveats: list[Caveat],
    ) -> tuple[bytes | None, InputKind, str, str | None, bool]:
        """Turn the request into coordinates and/or a sequence."""
        if request.input_is_path:
            path = Path(request.input)
            if not path.exists():
                raise InputError(f"input file not found: {path}")
            payload = path.read_bytes()
            kind = detect_structure_format(payload, filename=path.name)
            record.add_input_bytes(path.name, payload, description="user-supplied structure")
            stages["resolve_input"] = f"completed: local file parsed as {kind.value}"
            return payload, kind, path.stem, None, False

        kind, value = detect_identifier(request.input)

        if kind is InputKind.PDB_ID:
            try:
                payload, source = self.rcsb.fetch_structure(value)
            except DataSourceError as exc:
                stages["resolve_input"] = f"failed: {exc}"
                raise
            sources.append(source.to_dict())
            record.add_input_bytes(f"{value}.cif", payload, description=f"RCSB PDB {value}")
            try:
                metadata = self.rcsb.fetch_metadata(value)
                record.write_output("structure_metadata", metadata)
                if metadata.is_known:
                    caveats.extend(metadata.value.quality_caveats())
                if metadata.source:
                    sources.append(metadata.source.to_dict())
            except DataSourceError as exc:
                caveats.append(
                    Caveat(
                        "metadata_unavailable",
                        f"Structure quality metadata could not be retrieved ({exc}); "
                        "resolution and R-free are unknown for this run.",
                    )
                )
            stages["resolve_input"] = "completed: experimental structure from RCSB PDB"
            return payload, kind, value, None, False

        if kind in (InputKind.UNIPROT_ACCESSION, InputKind.ALPHAFOLD_ID):
            entry = self.alphafold.lookup(value)
            if entry.is_known:
                payload, source = self.alphafold.fetch_model(entry.value)
                sources.append(source.to_dict())
                record.add_input_bytes(
                    f"AF-{value}.cif", payload, description=f"AlphaFold DB model for {value}"
                )
                caveats.extend(entry.caveats)
                stages["resolve_input"] = (
                    "completed: predicted structure from AlphaFold DB "
                    "(not an experimental observation)"
                )
                return payload, kind, value, value, True
            stages["resolve_input"] = (
                "completed: accession resolved, but no AlphaFold model is available, "
                "so the analysis is sequence-only"
            )
            caveats.extend(entry.caveats)
            return None, kind, value, value, False

        # Sequence or FASTA: no coordinates at all.
        stages["resolve_input"] = "completed: sequence input (no coordinates)"
        caveats.append(
            Caveat(
                "sequence_only_input",
                "No structure was supplied, so pocket detection, conformational "
                "state and interaction analysis are impossible for this input.",
                "info",
            )
        )
        record.add_input_bytes("input.fasta", request.input.encode("utf-8"), description="sequence")
        return None, kind, value, None, False

    def _parse_stage(
        self,
        payload: bytes,
        identifier: str,
        request: AnalysisRequest,
        record: RunRecord,
        stages: dict[str, str],
        caveats: list[Caveat],
        is_predicted: bool,
    ) -> tuple[ParsedStructure | None, str | None]:
        try:
            parsed = parse_structure(
                payload,
                identifier=identifier,
                source_is_predicted=is_predicted,
            )
        except InputError as exc:
            stages["parse_structure"] = f"failed: {exc}"
            caveats.append(Caveat("parse_failed", f"Structure could not be parsed: {exc}", "critical"))
            return None, None
        stages["parse_structure"] = "completed"
        chain = (
            parsed.chain(request.chain_id)
            if request.chain_id
            else max((c for c in parsed.chains if c.polymer), key=lambda c: c.length, default=None)
        )
        return parsed, chain.sequence if chain else None

    def _annotation_stage(
        self,
        accession: str,
        record: RunRecord,
        stages: dict[str, str],
        sources: list[dict[str, Any]],
        caveats: list[Caveat],
    ) -> tuple[Evidence[Any] | None, Evidence[Any] | None]:
        uniprot_evidence = None
        interpro_evidence = None
        try:
            uniprot_evidence = self.uniprot.fetch(accession)
            record.write_output("uniprot", uniprot_evidence)
            if uniprot_evidence.source:
                sources.append(uniprot_evidence.source.to_dict())
        except DataSourceError as exc:
            caveats.append(Caveat("uniprot_unreachable", f"UniProt lookup failed: {exc}"))
        try:
            interpro_evidence = self.interpro.domains_for_accession(accession)
            record.write_output("interpro", interpro_evidence)
            if interpro_evidence.source:
                sources.append(interpro_evidence.source.to_dict())
        except DataSourceError as exc:
            caveats.append(Caveat("interpro_unreachable", f"InterPro lookup failed: {exc}"))

        known = [
            name
            for name, evidence in (("UniProt", uniprot_evidence), ("InterPro", interpro_evidence))
            if evidence is not None and evidence.is_known
        ]
        stages["annotation"] = (
            f"completed: {', '.join(known)}" if known else "no curated annotation retrieved"
        )
        return uniprot_evidence, interpro_evidence

    def _interaction_stage(
        self,
        record: RunRecord,
        stages: dict[str, str],
        caveats: list[Caveat],
        *,
        ligand_label: str | None,
    ) -> Evidence[Any] | None:
        """Profile non-covalent ligand contacts with PLIP.

        PLIP reads the prepared coordinates and reports hydrogen bonds,
        hydrophobic contacts, pi-stacking, salt bridges, water bridges, halogen
        bonds and metal complexes. These are *geometric* assignments made from
        an experimental model, not measurements of binding, so the record is
        marked ``STRUCTURALLY_INFERRED`` however good the structure is, and the
        caveats say so. A missing PLIP is reported, never approximated.
        """
        engine = self.engines.get("plip")
        if engine is None or not engine.is_available():
            stages["interactions"] = (
                "skipped: PLIP is not installed, so non-covalent interaction "
                "profiling cannot be performed; nothing is substituted for it"
            )
            caveats.append(
                Caveat(
                    "plip_unavailable",
                    "PLIP is not installed, so hydrogen bonds, hydrophobic "
                    "contacts and pi-stacking were not profiled. Their absence "
                    "here means 'not computed', not 'not present'.",
                )
            )
            return None

        structure_path = record.outputs_dir / "prepared.pdb"
        if not structure_path.exists():
            stages["interactions"] = "skipped: no prepared structure on disk"
            return None

        try:
            ligands, call = engine.profile(structure_path)
            record.record_engine_call(call.record())
        except EngineError as exc:
            stages["interactions"] = f"failed: {exc}"
            caveats.append(
                Caveat(
                    "plip_failed",
                    f"PLIP was available but failed ({exc}); no interaction "
                    "profile was produced and none was approximated.",
                )
            )
            return None

        wanted = _heterogroup_names(ligand_label)
        selected = [
            lig for lig in ligands if not wanted or lig.ligand_code.upper() in wanted
        ]
        if wanted and not selected:
            # The named ligand was not profiled: say so rather than silently
            # reporting a different ligand's contacts.
            caveats.append(
                Caveat(
                    "requested_ligand_not_profiled",
                    f"PLIP profiled {[lig.ligand_code for lig in ligands]} but not "
                    f"the requested {ligand_label!r}; the contacts below are for "
                    "every ligand PLIP found.",
                )
            )
            selected = list(ligands)

        if not selected:
            stages["interactions"] = "completed: PLIP found no ligand to profile"
            caveats.append(
                Caveat(
                    "no_ligand_in_prepared_structure",
                    "Interaction profiling needs a ligand in the prepared "
                    "coordinates. This structure has none, or preparation "
                    "removed it; name one with --ligand to keep it.",
                )
            )
            return Evidence.insufficient(
                "PLIP ran but the prepared structure contains no ligand to profile. "
                "Name a ligand with --ligand, or use a preparation mode that keeps it.",
                code="no_ligand_to_profile",
            )

        totals: dict[str, int] = {}
        for lig in selected:
            for key, count in lig.counts().items():
                totals[key] = totals.get(key, 0) + count

        payload = {
            "engine": "plip",
            "engine_version": engine.version(),
            "ligands": [lig.to_dict() for lig in selected],
            "interaction_totals": totals,
            "total_interactions": sum(totals.values()),
            "scope_note": (
                "Non-covalent interaction geometry detected by PLIP from the "
                "prepared coordinates. An interaction listed here is a geometric "
                "assignment, not a measured binding contribution, and no "
                "affinity follows from the counts."
            ),
        }
        evidence = Evidence.inferred(
            payload,
            call.method(
                "PLIP non-covalent interaction profiling",
                {"ligand_label": ligand_label, "source": "prepared.pdb"},
            ),
            caveats=[
                Caveat(
                    "interaction_geometry_not_energetics",
                    "PLIP assigns interactions from distance and angle criteria. "
                    "The counts describe geometry; they are not binding energies "
                    "and do not rank ligands.",
                ),
                Caveat(
                    "hydrogens_not_experimental",
                    "Hydrogen positions in an X-ray model are inferred, so "
                    "hydrogen-bond assignment depends on PLIP's protonation "
                    "treatment rather than on observed atoms.",
                ),
            ],
        )
        record.write_output("interactions", evidence)
        stages["interactions"] = (
            f"completed: {sum(totals.values())} interactions across "
            f"{len(selected)} ligand(s)"
        )
        return evidence

    def _pocket_stage(
        self,
        prepared: ParsedStructure,
        result: AnalysisResult,
        record: RunRecord,
        stages: dict[str, str],
        caveats: list[Caveat],
    ) -> Evidence[Any] | None:
        engine_results: list[PocketEngineResult] = []
        unavailable: list[str] = []
        structure_path = record.outputs_dir / "prepared.pdb"
        if not structure_path.exists():
            structure_path.write_text(write_pdb(prepared), encoding="utf-8")

        # P2Rank (primary, ML) and fpocket (independent, geometric).
        for engine_name, runner in (("p2rank", self._run_p2rank), ("fpocket", self._run_fpocket)):
            engine = self.engines.get(engine_name)
            if engine is None or not engine.is_available():
                unavailable.append(engine_name)
                continue
            try:
                produced, call = runner(structure_path)
                engine_results.extend(produced)
                record.record_engine_call(call.record())
            except EngineError as exc:
                unavailable.append(engine_name)
                caveats.append(
                    Caveat(
                        f"{engine_name}_failed",
                        f"{engine_name} was available but failed ({exc}); its "
                        "results are absent from the consensus.",
                    )
                )

        # Internal triage scan, clearly labelled, so the stage is never empty.
        grid_results, grid_method = detect_pockets_grid(prepared, chain_id=result.request.chain_id)
        engine_results.extend(grid_results)
        record.set_parameter("kpai_grid", grid_method.parameters)

        consensus = build_consensus(
            prepared,
            engine_results,
            kinase=result.kinase,
            engines_unavailable=unavailable,
        )
        record.write_output("pockets", consensus)
        stages["pockets"] = (
            "completed" if consensus.is_known else f"insufficient: {consensus.caveats[0].message}"
        )
        return consensus

    def _run_p2rank(self, structure_path: Path):
        from ..engines.p2rank import P2RankEngine

        engine = self.engines["p2rank"]
        assert isinstance(engine, P2RankEngine)
        pockets, call = engine.predict(structure_path)
        return [
            PocketEngineResult(
                engine="p2rank",
                engine_version=engine.version(),
                rank=p.rank,
                score=p.score,
                score_name="p2rank_score",
                residue_labels=tuple(
                    _normalise_p2rank_label(label) for label in p.residue_labels
                ),
                centre=p.centre,
                descriptors={"probability": p.probability} if p.probability is not None else {},
            )
            for p in pockets
        ], call

    def _run_fpocket(self, structure_path: Path):
        from ..engines.fpocket import FpocketEngine

        engine = self.engines["fpocket"]
        assert isinstance(engine, FpocketEngine)
        pockets, call = engine.detect(structure_path)
        return [
            PocketEngineResult(
                engine="fpocket",
                engine_version=engine.version(),
                rank=p.index,
                score=p.score,
                score_name="fpocket_score",
                residue_labels=p.residue_labels,
                centre=p.centre,
                descriptors=p.descriptors,
            )
            for p in pockets
        ], call

    def _selectivity_stage(
        self,
        request: AnalysisRequest,
        klifs_evidence: Evidence[Any] | None,
        record: RunRecord,
        stages: dict[str, str],
        caveats: list[Caveat],
    ) -> Evidence[Any] | None:
        if klifs_evidence is None or not klifs_evidence.is_known or not klifs_evidence.value:
            stages["selectivity"] = (
                "skipped: selectivity comparison requires a KLIFS-annotated query "
                "structure"
            )
            return None
        query = klifs_evidence.value[0]
        comparison: list[Any] = []
        for pdb_id in request.selectivity_comparison_pdb_ids:
            try:
                other = self.klifs.structures_for_pdb(pdb_id)
            except DataSourceError as exc:
                caveats.append(
                    Caveat("selectivity_comparison_fetch_failed", f"{pdb_id}: {exc}")
                )
                continue
            if other.is_known:
                comparison.extend(other.value)
        if not comparison:
            stages["selectivity"] = (
                "skipped: no comparison kinase structures were retrieved, so no "
                "rationale could be built (the platform does not substitute a "
                "bundled table)"
            )
            return None
        rationale = build_selectivity_rationale(query, comparison)
        record.write_output("selectivity", rationale)
        stages["selectivity"] = "completed" if rationale.is_known else "insufficient"
        return rationale


def _heterogroup_names(ligand_label: str | None) -> tuple[str, ...]:
    """Residue names to retain through preparation for a caller-named ligand.

    Accepts either a bare residue name (``MI1``) or a full residue label
    (``A:MI11125``) and returns the candidates that
    :func:`kinasepocket.io.prepare.prepare_structure` matches on, which compares
    against ``Residue.name``.  Returning both forms costs nothing and means the
    caller does not have to know which spelling the parser produced.
    """
    if not ligand_label:
        return ()
    raw = ligand_label.strip()
    if not raw:
        return ()
    names = {raw.upper()}
    # "A:MI11125" -> "MI11125" -> "MI1"
    tail = raw.rpartition(":")[2].strip().upper()
    if tail:
        names.add(tail)
        names.add(tail.rstrip("0123456789") or tail)
    return tuple(sorted(n for n in names if n))


def _normalise_p2rank_label(label: str) -> str:
    """P2Rank writes residue ids as ``A_745``; the platform uses ``A:XXX745``.

    Only the chain and number are known from P2Rank, so the residue name is left
    as ``???`` rather than invented; consensus matching uses chain and number.
    """
    if "_" in label:
        chain, _, number = label.partition("_")
        return f"{chain}:???{number}"
    return label


def _sequence_from_payload(value: str, kind: InputKind) -> str:
    if kind is InputKind.FASTA:
        return "".join(
            line.strip()
            for line in value.splitlines()
            if line and not line.startswith(">")
        ).upper()
    return value.upper()
