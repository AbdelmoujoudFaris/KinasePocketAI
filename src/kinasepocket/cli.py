"""Command-line interface.

Mirrors the API: it adds no science, and it prints provenance alongside every
value, because a terminal user needs the same information the GUI shows.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from .analysis.pipeline import AnalysisRequest, Pipeline
from .core.config import load_config
from .core.errors import KinasePocketError
from .core.provenance import Evidence
from .io.prepare import PreparationMode

__all__ = ["main", "build_parser"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="kinasepocket",
        description=(
            "KinasePocket AI - protein structural intelligence and kinase drug "
            "discovery. Every value printed carries its provenance. Docking "
            "scores are not binding affinities."
        ),
    )
    parser.add_argument("--config", type=Path, default=None, help="path to kinasepocket.toml")
    parser.add_argument("--offline", action="store_true", help="use only cached data")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("analyse", help="run the full analysis on one input")
    run.add_argument("input", help="PDB ID, UniProt accession, AlphaFold id, sequence, or file path")
    run.add_argument("--file", action="store_true", help="treat the input as a local file path")
    run.add_argument("--chain", default=None, help="chain to analyse (default: longest)")
    run.add_argument(
        "--mode",
        default=PreparationMode.PROTEIN_WITH_COFACTORS.value,
        choices=[m.value for m in PreparationMode],
        help="structure preparation mode",
    )
    run.add_argument("--smiles", default=None, help="ligand SMILES, enables warhead analysis")
    run.add_argument("--ligand", default=None, help="ligand residue label or code in the structure")
    run.add_argument("--mutations", default="", help="comma-separated, e.g. T790M,L858R")
    run.add_argument("--no-pockets", action="store_true", help="skip pocket detection")
    run.add_argument("--selectivity-against", default="", help="comma-separated PDB IDs")
    run.add_argument("--json", action="store_true", help="print the full result as JSON")

    sub.add_parser("engines", help="show which external engines are installed")
    sub.add_parser("runs", help="list past runs")

    show = sub.add_parser("show", help="print a past run's manifest")
    show.add_argument("run_id")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    config = load_config(args.config)
    if args.offline:
        config.offline = True
    pipeline = Pipeline(config)

    try:
        if args.command == "engines":
            return _engines(pipeline)
        if args.command == "runs":
            return _runs(pipeline)
        if args.command == "show":
            print(json.dumps(pipeline.runs.load(args.run_id), indent=2))
            return 0
        if args.command == "analyse":
            return _analyse(pipeline, args)
    except KinasePocketError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:  # pragma: no cover
        return 130
    return 1


# ---------------------------------------------------------------- subcommands


def _engines(pipeline: Pipeline) -> int:
    print(f"{'engine':10} {'runner':9} {'available':10} version / licence")
    print("-" * 72)
    for entry in pipeline.engines.manifest():
        available = "yes" if entry["available"] else "no"
        detail = entry["version"] or entry["licence"] or ""
        print(f"{entry['name']:10} {entry['runner']:9} {available:10} {detail}")
    missing = [e["name"] for e in pipeline.engines.manifest() if not e["available"]]
    if missing:
        print()
        print(
            "Not installed: "
            + ", ".join(missing)
            + ". Their analyses will be omitted and reported as unavailable; "
            "nothing is substituted for them. See docs/installation.md."
        )
    return 0


def _runs(pipeline: Pipeline) -> int:
    runs = pipeline.runs.list_runs()
    if not runs:
        print("no runs yet")
        return 0
    for manifest in runs:
        request = manifest.get("request") or {}
        print(
            f"{manifest.get('run_id')}  {manifest.get('status'):10} "
            f"{str(request.get('input'))[:40]:40} {manifest.get('started_at')}"
        )
    return 0


def _looks_like_existing_path(value: str) -> bool:
    """True only if ``value`` names a file on disk.

    A pasted protein sequence is a legal argument and can be longer than any
    path the operating system accepts, so the stat call raises OSError
    (ENAMETOOLONG) rather than returning False.  That is not an error in the
    input: it simply means the argument is not a path.
    """
    try:
        return Path(value).exists()
    except OSError:
        return False


def _analyse(pipeline: Pipeline, args: argparse.Namespace) -> int:
    request = AnalysisRequest(
        input=args.input,
        input_is_path=args.file or _looks_like_existing_path(args.input),
        chain_id=args.chain,
        preparation_mode=PreparationMode(args.mode),
        ligand_smiles=args.smiles,
        ligand_label=args.ligand,
        mutations=tuple(m.strip() for m in args.mutations.split(",") if m.strip()),
        run_pocket_detection=not args.no_pockets,
        run_selectivity=bool(args.selectivity_against),
        selectivity_comparison_pdb_ids=tuple(
            p.strip() for p in args.selectivity_against.split(",") if p.strip()
        ),
    )
    result = pipeline.analyse(request)

    if args.json:
        print(json.dumps(result.to_dict(), indent=2))
        return 0

    _print_report(result)
    return 0


# ------------------------------------------------------------------ reporting


def _badge(evidence: Evidence[Any] | None) -> str:
    if evidence is None:
        return ""
    label = evidence.provenance.label
    confidence = (
        f", confidence {evidence.confidence:.0%}" if evidence.confidence is not None else ""
    )
    return f"  [{label}{confidence}]"


def _print_report(result: Any) -> None:
    print(f"\nKinasePocket AI - run {result.run_id}")
    print(f"input: {result.request.input}  (recognised as {result.input_kind})")
    print(f"run directory: {result.run_dir}")

    print("\nPipeline stages")
    for name, state in result.stages.items():
        marker = (
            "ok  " if state.startswith("completed")
            else "FAIL" if state.startswith("failed")
            else "--  "
        )
        print(f"  {marker} {name}: {state}")

    if result.structure:
        quality = result.structure["quality"]
        print("\nStructure")
        print(
            f"  {quality['chain_count']} chain(s), {quality['residue_count']} residues, "
            f"{quality['atom_count']} atoms"
        )
        for key, title in (
            ("metals", "metals"),
            ("cofactors", "cofactors"),
            ("candidate_ligands", "candidate ligands"),
        ):
            if quality.get(key):
                print(f"  {title}: {', '.join(quality[key])}")

    if result.motifs is not None and result.motifs.is_known:
        profile = result.motifs.value
        print("\nCatalytic motifs" + _badge(result.motifs))
        window = (
            f"residues {profile.window[0]}-{profile.window[1]}"
            if profile.window
            else "whole sequence (no domain window)"
        )
        print(f"  scanned: {window}, {profile.sequence_length} residues")
        for name in profile.found:
            hit = profile.hits[name]
            note = "" if hit.is_canonical else f"  (variant: {hit.variant_note})"
            key = (
                f", key residue {hit.key_residue}{hit.key_residue_position}"
                if hit.key_residue and hit.key_residue_position
                else ""
            )
            print(f"  {name:6} {hit.matched_sequence} at {hit.start}-{hit.end}{key}{note}")
        if profile.missing:
            print(f"  not matched: {', '.join(profile.missing)}")
        print(
            "  canonical order: "
            + ("yes" if profile.order_is_canonical else "no")
            + f", {profile.canonical_count}/{len(profile.hits)} canonical"
        )

    if result.classification is not None:
        print("\nClassification" + _badge(result.classification))
        if result.classification.is_known:
            value = result.classification.value
            print(f"  verdict: {value.kinase_verdict.value}")
            print(f"  class:   {value.protein_class.value}")
            if value.kinase_group:
                print(f"  group:   {value.kinase_group}")
            for line in value.explanation:
                print(f"  - {line}")
        else:
            print(f"  {result.classification.caveats[0].message}")

    if result.kinase is not None and result.kinase.is_known:
        annotation = result.kinase.value
        print("\nKinase annotation" + _badge(result.kinase))
        print(f"  conformation: {annotation.conformation_summary}")
        print(f"    DFG: {annotation.dfg_state_basis}")
        print(f"    aC:  {annotation.alpha_c_state_basis}")
        elements = annotation.elements
        for title, label in (
            ("beta3 lysine", elements.beta3_lysine),
            ("alphaC glutamate", elements.alpha_c_glutamate),
            ("HRD aspartate", elements.hrd_aspartate),
            ("DFG aspartate", elements.dfg_aspartate),
            ("gatekeeper", elements.gatekeeper),
        ):
            print(f"  {title}: {label or 'not located'}")

    if result.pockets is not None:
        print("\nPockets" + _badge(result.pockets))
        if result.pockets.is_known:
            consensus = result.pockets.value
            print(f"  engines used: {', '.join(consensus.engines_used) or 'none'}")
            if consensus.engines_unavailable:
                print(f"  engines unavailable: {', '.join(consensus.engines_unavailable)}")
            for pocket in consensus.pockets[:5]:
                ranks = ", ".join(
                    f"{r.engine} #{r.rank}" + (f" ({r.score})" if r.score is not None else "")
                    for r in pocket.engine_results
                )
                print(
                    f"  {pocket.pocket_id}: {pocket.site_assignment} "
                    f"[{pocket.consensus_level}] {len(pocket.residue_labels)} residues - {ranks}"
                )
                print(f"      {pocket.site_assignment_basis}")
        else:
            print(f"  {result.pockets.caveats[0].message}")

    if result.interactions is not None and result.interactions.is_known:
        value = result.interactions.value
        print("\nLigand interactions" + _badge(result.interactions))
        counted = {k: n for k, n in value["interaction_totals"].items() if n}
        print(
            f"  {value['engine']} {value['engine_version']}: "
            f"{value['total_interactions']} interactions"
        )
        print("  " + ", ".join(f"{k.replace('_', ' ')}: {n}" for k, n in counted.items()))
        for ligand in value["ligands"]:
            print(f"  ligand {ligand['ligand_code']} (chain {ligand['chain']})")
            for item in ligand["interactions"]:
                bits = [f"{item['type'].replace('_', ' ')}", item["residue_label"]]
                if item.get("distance_a") is not None:
                    bits.append(f"{item['distance_a']} A")
                if item.get("angle_deg") is not None:
                    bits.append(f"{item['angle_deg']} deg")
                print("    " + "  ".join(bits))

    if result.covalent is not None and result.covalent.is_known:
        value = result.covalent.value
        print("\nCovalent analysis" + _badge(result.covalent))
        print(f"  {value.classification}")
        print(f"  {value.basis}")

    for mutation in result.mutations:
        if mutation.is_known:
            value = mutation.value
            print(f"\nMutation {value.substitution.label}" + _badge(mutation))
            print(f"  {value.hypothesis}")

    if result.selectivity is not None and result.selectivity.is_known:
        print("\nSelectivity rationale" + _badge(result.selectivity))
        print(f"  {result.selectivity.value.summary}")

    caveats = list(result.caveats)
    for evidence in (
        result.preparation,
        result.classification,
        result.kinase,
        result.pockets,
        result.covalent,
        result.selectivity,
        *result.mutations,
    ):
        if evidence is not None:
            caveats.extend(evidence.caveats)
    if caveats:
        print("\nCaveats")
        seen: set[str] = set()
        for caveat in caveats:
            key = (caveat.code, caveat.message)
            if key in seen:
                continue
            seen.add(key)
            prefix = {"critical": "!!", "warning": " !", "info": "  "}.get(caveat.severity, "  ")
            print(f"  {prefix} [{caveat.code}] {caveat.message}")

    print(
        "\nReminder: predictions are not experimental evidence, and docking "
        "scores are not binding affinities.\n"
    )


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
