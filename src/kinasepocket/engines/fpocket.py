"""fpocket adapter - purely geometric pocket detection (alpha spheres).

fpocket is the platform's independent, non-ML pocket detector.  Its value is
precisely that it shares no methodology with P2Rank: agreement between the two
is a meaningful consensus signal, and disagreement is the uncertainty that
:mod:`kinasepocket.analysis.pockets` reports rather than hides.

Platform note: fpocket is Linux/macOS; on Windows it runs through WSL2.
Licence: MIT.  Citation: Le Guilloux et al., BMC Bioinformatics 2009.
"""

from __future__ import annotations

import dataclasses
import re
import shutil
from pathlib import Path
from typing import Any

from ..core.errors import EngineExecutionError
from .base import Engine, EngineResult, scratch_directory

__all__ = ["FpocketPocket", "FpocketEngine"]

_DESCRIPTOR_KEYS = {
    "Score": "score",
    "Druggability Score": "druggability_score",
    "Number of Alpha Spheres": "alpha_sphere_count",
    "Total SASA": "total_sasa",
    "Polar SASA": "polar_sasa",
    "Apolar SASA": "apolar_sasa",
    "Volume": "volume_a3",
    "Mean local hydrophobic density": "mean_local_hydrophobic_density",
    "Mean alpha sphere radius": "mean_alpha_sphere_radius",
    "Hydrophobicity score": "hydrophobicity_score",
    "Polarity score": "polarity_score",
    "Charge score": "charge_score",
    "Proportion of polar atoms": "polar_atom_proportion",
    "Alpha sphere density": "alpha_sphere_density",
    "Cent. of mass - Alpha Sphere max dist": "centre_to_alpha_max_dist",
    "Flexibility": "flexibility",
}


@dataclasses.dataclass(frozen=True, slots=True)
class FpocketPocket:
    """One fpocket cavity and its descriptors."""

    index: int
    descriptors: dict[str, float]
    residue_labels: tuple[str, ...]
    centre: tuple[float, float, float] | None

    @property
    def score(self) -> float | None:
        return self.descriptors.get("score")

    @property
    def volume_a3(self) -> float | None:
        return self.descriptors.get("volume_a3")

    @property
    def druggability_score(self) -> float | None:
        return self.descriptors.get("druggability_score")

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


class FpocketEngine(Engine):
    name = "fpocket"
    version_args = ("--version",)
    version_pattern = r"\d+\.\d+(\.\d+)?"
    citation = "Le Guilloux, Schmidtke & Tuffery, BMC Bioinformatics 2009"
    licence = "MIT"

    def detect(
        self,
        structure_path: Path,
        *,
        min_sphere_radius: float | None = None,
        max_sphere_radius: float | None = None,
        keep_output: bool = False,
    ) -> tuple[tuple[FpocketPocket, ...], EngineResult]:
        """Detect cavities in a PDB file.

        fpocket writes its output beside the input, so the input is copied into
        a scratch directory to keep the user's files untouched.
        """
        # Check availability before touching any file, so a missing engine
        # never leaves scratch copies or half-built directories behind.
        self.require()
        structure_path = Path(structure_path)
        with scratch_directory("kpai-fpocket-") as work:
            local = work / structure_path.name
            shutil.copy2(structure_path, local)

            args = ["-f", str(local)]
            if min_sphere_radius is not None:
                args += ["-m", str(min_sphere_radius)]
            if max_sphere_radius is not None:
                args += ["-M", str(max_sphere_radius)]

            result = self.run(args, cwd=work, paths_to_translate=(1,))

            out_dir = work / f"{local.stem}_out"
            if not out_dir.exists():
                raise EngineExecutionError(
                    f"fpocket produced no output directory at {out_dir}",
                    command=" ".join(result.command),
                    stderr=result.stderr[-2000:],
                )
            pockets = self._parse(out_dir, local.stem)
            if keep_output:
                destination = structure_path.parent / out_dir.name
                if destination.exists():
                    shutil.rmtree(destination)
                shutil.copytree(out_dir, destination)
                result.work_dir = destination
        return pockets, result

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse(out_dir: Path, stem: str) -> tuple[FpocketPocket, ...]:
        info_path = out_dir / f"{stem}_info.txt"
        if not info_path.exists():
            matches = list(out_dir.glob("*_info.txt"))
            if not matches:
                raise EngineExecutionError(f"fpocket info file not found in {out_dir}")
            info_path = matches[0]

        descriptors = FpocketEngine._parse_info(info_path.read_text(encoding="utf-8"))
        residues = FpocketEngine._parse_pocket_residues(out_dir / "pockets")

        pockets: list[FpocketPocket] = []
        for index in sorted(descriptors):
            labels = residues.get(index, ())
            pockets.append(
                FpocketPocket(
                    index=index,
                    descriptors=descriptors[index],
                    residue_labels=labels,
                    centre=None,
                )
            )
        return tuple(pockets)

    @staticmethod
    def _parse_info(text: str) -> dict[int, dict[str, float]]:
        out: dict[int, dict[str, float]] = {}
        current: int | None = None
        for line in text.splitlines():
            stripped = line.strip()
            header = re.match(r"^Pocket\s+(\d+)\s*:", stripped)
            if header:
                current = int(header.group(1))
                out[current] = {}
                continue
            if current is None or ":" not in stripped:
                continue
            raw_key, raw_value = stripped.split(":", 1)
            key = _DESCRIPTOR_KEYS.get(raw_key.strip())
            if key is None:
                continue
            try:
                out[current][key] = float(raw_value.strip())
            except ValueError:
                continue
        return out

    @staticmethod
    def _parse_pocket_residues(pockets_dir: Path) -> dict[int, tuple[str, ...]]:
        """Residue labels per pocket, read from the per-pocket ATOM records."""
        out: dict[int, tuple[str, ...]] = {}
        if not pockets_dir.exists():
            return out
        for path in sorted(pockets_dir.glob("pocket*_atm.pdb")):
            match = re.search(r"pocket(\d+)_atm", path.name)
            if not match:
                continue
            index = int(match.group(1))
            labels: list[str] = []
            seen: set[str] = set()
            for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                resname = line[17:20].strip()
                chain = line[21:22].strip() or "?"
                seq = line[22:26].strip()
                icode = line[26:27].strip()
                label = f"{chain}:{resname}{seq}{icode}"
                if label not in seen:
                    seen.add(label)
                    labels.append(label)
            out[index] = tuple(labels)
        return out
