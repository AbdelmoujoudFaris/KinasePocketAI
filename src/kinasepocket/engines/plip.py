"""PLIP adapter - non-covalent protein-ligand interaction profiling.

PLIP is GPL-2.0-only and depends on Open Babel, so it is invoked strictly as a
subprocess and its XML report is parsed: nothing from PLIP is imported into this
package.  That keeps the licence boundary at the process edge (see
SCIENTIFIC_TOOLS_AUDIT.md section 8).

Citation: Adasme et al., NAR 2021; Schake, Bolz et al., NAR 2025.
"""

from __future__ import annotations

import dataclasses
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from ..core.errors import EngineExecutionError
from .base import Engine, EngineResult

__all__ = ["Interaction", "LigandInteractions", "PlipEngine", "INTERACTION_TYPES"]

INTERACTION_TYPES: tuple[str, ...] = (
    "hydrophobic_interaction",
    "hydrogen_bond",
    "water_bridge",
    "salt_bridge",
    "pi_stack",
    "pi_cation_interaction",
    "halogen_bond",
    "metal_complex",
)


@dataclasses.dataclass(frozen=True, slots=True)
class Interaction:
    """One detected non-covalent interaction."""

    type: str
    residue_label: str
    residue_type: str | None
    distance_a: float | None
    angle_deg: float | None
    protein_is_donor: bool | None
    ligand_atom: str | None
    protein_atom: str | None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(slots=True)
class LigandInteractions:
    """All interactions PLIP found for one ligand."""

    ligand_code: str
    chain: str | None
    seq_id: int | None
    interactions: list[Interaction]

    def counts(self) -> dict[str, int]:
        out = dict.fromkeys(INTERACTION_TYPES, 0)
        for item in self.interactions:
            out[item.type] = out.get(item.type, 0) + 1
        return out

    @property
    def contacted_residues(self) -> list[str]:
        seen: list[str] = []
        for item in self.interactions:
            if item.residue_label not in seen:
                seen.append(item.residue_label)
        return seen

    def to_dict(self) -> dict[str, Any]:
        return {
            "ligand_code": self.ligand_code,
            "chain": self.chain,
            "seq_id": self.seq_id,
            "counts": self.counts(),
            "contacted_residues": self.contacted_residues,
            "interactions": [i.to_dict() for i in self.interactions],
        }


class PlipEngine(Engine):
    name = "plip"
    # PLIP has no --version flag: argparse rejects it and prints its usage,
    # which was being stored as the version string. Its -h banner carries the
    # real version ("...(PLIP) Version 3.0.1 is a command-line tool...").
    version_args = ("-h",)
    version_pattern = r"(?<=Version )\d+\.\d+(\.\d+)?"
    citation = "Adasme et al., Nucleic Acids Res 2021; Schake et al., NAR 2025"
    licence = "GPL-2.0-only (invoked as a subprocess; not linked)"

    def profile(
        self, structure_path: Path, *, out_dir: Path | None = None
    ) -> tuple[tuple[LigandInteractions, ...], EngineResult]:
        """Profile every ligand in a PDB file."""
        self.require()
        structure_path = Path(structure_path)
        temp_dir = None
        if out_dir is None:
            temp_dir = tempfile.TemporaryDirectory(prefix="kpai-plip-")
            out_dir = Path(temp_dir.name)
        out_dir.mkdir(parents=True, exist_ok=True)

        args = ["-f", str(structure_path), "-o", str(out_dir), "--xml"]
        result = self.run(args, paths_to_translate=(1, 3))

        report = out_dir / "report.xml"
        if not report.exists():
            candidates = list(out_dir.glob("*.xml"))
            if not candidates:
                raise EngineExecutionError(
                    f"PLIP produced no XML report in {out_dir}",
                    command=" ".join(result.command),
                    stderr=result.stderr[-2000:],
                )
            report = candidates[0]
        ligands = self._parse_xml(report.read_text(encoding="utf-8", errors="replace"))
        return ligands, result

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse_xml(xml_text: str) -> tuple[LigandInteractions, ...]:
        try:
            root = ET.fromstring(xml_text)  # noqa: S314 - output of a local tool
        except ET.ParseError as exc:
            raise EngineExecutionError(f"could not parse PLIP XML report: {exc}") from exc

        out: list[LigandInteractions] = []
        for site in root.iter("bindingsite"):
            identifiers = site.find("identifiers")
            ligand_code = _text(identifiers, "hetid") or "UNK"
            chain = _text(identifiers, "chain")
            seq_id = _int(_text(identifiers, "position"))
            interactions: list[Interaction] = []
            container = site.find("interactions")
            if container is None:
                continue
            for group in container:
                itype = _normalise_type(group.tag)
                for node in group:
                    interactions.append(
                        Interaction(
                            type=itype,
                            residue_label=(
                                f"{_text(node, 'reschain') or '?'}:"
                                f"{_text(node, 'restype') or '???'}"
                                f"{_text(node, 'resnr') or ''}"
                            ),
                            residue_type=_text(node, "restype"),
                            distance_a=_float(
                                _text(node, "dist")
                                or _text(node, "dist_h-a")
                                or _text(node, "centdist")
                            ),
                            angle_deg=_float(_text(node, "don_angle") or _text(node, "angle")),
                            protein_is_donor=_bool(_text(node, "protisdon")),
                            ligand_atom=_text(node, "acceptoridx") or _text(node, "ligcarbonidx"),
                            protein_atom=_text(node, "donoridx") or _text(node, "protcarbonidx"),
                        )
                    )
            out.append(
                LigandInteractions(
                    ligand_code=ligand_code,
                    chain=chain,
                    seq_id=seq_id,
                    interactions=interactions,
                )
            )
        return tuple(out)


def _normalise_type(tag: str) -> str:
    mapping = {
        "hydrophobic_interactions": "hydrophobic_interaction",
        "hydrogen_bonds": "hydrogen_bond",
        "water_bridges": "water_bridge",
        "salt_bridges": "salt_bridge",
        "pi_stacks": "pi_stack",
        "pi_cation_interactions": "pi_cation_interaction",
        "halogen_bonds": "halogen_bond",
        "metal_complexes": "metal_complex",
    }
    return mapping.get(tag, tag.rstrip("s"))


def _text(node: ET.Element | None, tag: str) -> str | None:
    if node is None:
        return None
    found = node.find(tag)
    if found is None or found.text is None:
        return None
    text = found.text.strip()
    return text or None


def _float(value: str | None) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _int(value: str | None) -> int | None:
    try:
        return int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _bool(value: str | None) -> bool | None:
    if value is None:
        return None
    return value.strip().lower() in {"true", "1", "yes"}
