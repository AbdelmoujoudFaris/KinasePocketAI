"""AutoDock Vina adapter.

Platform note: Vina's Python wheels and binaries are Linux-only, so on Windows
this engine runs through WSL2.  Testing whether the source distribution builds
natively on Windows is the highest-leverage open experiment in the environment
audit; if it does, this adapter's ``native`` runner works unchanged.

**The rule this adapter exists to enforce:** a Vina score is a dimensionless
docking score from a specific scoring function, box and seed.  It is not a
binding affinity, it is not comparable across different receptors, and it is
not experimental data.  :class:`DockingPose` therefore has no affinity field,
and every result carries the full parameter record needed to interpret it.

Licence: Apache-2.0.  Citation: Eberhardt et al., JCIM 2021; Trott & Olson 2010.
"""

from __future__ import annotations

import dataclasses
import re
import tempfile
from pathlib import Path
from typing import Any

from ..core.errors import EngineExecutionError
from .base import Engine, EngineResult

__all__ = ["DockingBox", "DockingPose", "VinaEngine"]


@dataclasses.dataclass(frozen=True, slots=True)
class DockingBox:
    """The search box.  Part of the result, because a score is meaningless without it."""

    centre: tuple[float, float, float]
    size: tuple[float, float, float]

    @classmethod
    def around(
        cls, points: list[tuple[float, float, float]], *, padding: float = 5.0
    ) -> DockingBox:
        """Smallest axis-aligned box containing ``points`` plus padding."""
        if not points:
            raise ValueError("cannot build a docking box from an empty point set")
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]
        zs = [p[2] for p in points]
        centre = (
            (min(xs) + max(xs)) / 2,
            (min(ys) + max(ys)) / 2,
            (min(zs) + max(zs)) / 2,
        )
        size = (
            max(max(xs) - min(xs), 1.0) + 2 * padding,
            max(max(ys) - min(ys), 1.0) + 2 * padding,
            max(max(zs) - min(zs), 1.0) + 2 * padding,
        )
        return cls(centre=centre, size=size)

    def to_dict(self) -> dict[str, Any]:
        return {"centre": list(self.centre), "size": list(self.size)}


@dataclasses.dataclass(frozen=True, slots=True)
class DockingPose:
    """One docked pose.

    ``score_kcal_per_mol`` is Vina's reported value in its own units.  The name
    keeps the unit explicit while the surrounding documentation and the API
    layer make clear that this is a scoring-function output, not a measured
    affinity.  There is deliberately no ``affinity`` or ``Kd`` field anywhere in
    this platform.
    """

    mode: int
    score_kcal_per_mol: float
    rmsd_lower_bound: float | None
    rmsd_upper_bound: float | None
    scoring_function: str
    box: DockingBox
    exhaustiveness: int
    seed: int | None

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["box"] = self.box.to_dict()
        d["interpretation"] = (
            f"Value reported by the {self.scoring_function} scoring function, in "
            "kcal/mol by that program's own convention. It is a scoring-function "
            "output, not a measured binding affinity and not a computed binding "
            "free energy, and it is not comparable across receptors or box "
            "definitions."
        )
        return d


class VinaEngine(Engine):
    name = "vina"
    version_args = ("--version",)
    version_pattern = r"\d+\.\d+(\.\d+)?"
    citation = "Eberhardt, Santos-Martins, Tillack & Forli, JCIM 2021"
    licence = "Apache-2.0"

    def dock(
        self,
        *,
        receptor_pdbqt: Path,
        ligand_pdbqt: Path,
        box: DockingBox,
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: int | None = 42,
        scoring_function: str = "vina",
        out_dir: Path | None = None,
    ) -> tuple[tuple[DockingPose, ...], Path, EngineResult]:
        """Dock one ligand into one receptor.

        A fixed default ``seed`` is used so that a run is reproducible; the seed
        is recorded on every pose.  Returns the poses, the output pose file and
        the invocation record.
        """
        self.require()
        receptor_pdbqt = Path(receptor_pdbqt)
        ligand_pdbqt = Path(ligand_pdbqt)
        temp_dir = None
        if out_dir is None:
            temp_dir = tempfile.TemporaryDirectory(prefix="kpai-vina-")
            out_dir = Path(temp_dir.name)
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / f"{ligand_pdbqt.stem}_docked.pdbqt"

        args = [
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--out", str(out_path),
            "--center_x", f"{box.centre[0]:.3f}",
            "--center_y", f"{box.centre[1]:.3f}",
            "--center_z", f"{box.centre[2]:.3f}",
            "--size_x", f"{box.size[0]:.3f}",
            "--size_y", f"{box.size[1]:.3f}",
            "--size_z", f"{box.size[2]:.3f}",
            "--exhaustiveness", str(exhaustiveness),
            "--num_modes", str(num_modes),
            "--scoring", scoring_function,
        ]
        if seed is not None:
            args += ["--seed", str(seed)]

        result = self.run(args, paths_to_translate=(1, 3, 5))
        poses = self._parse_log(
            result.stdout,
            box=box,
            exhaustiveness=exhaustiveness,
            seed=seed,
            scoring_function=scoring_function,
        )
        if not poses:
            raise EngineExecutionError(
                "Vina reported no poses; check the box definition and the "
                "receptor/ligand preparation",
                command=" ".join(result.command),
                stderr=result.stderr[-2000:],
            )
        return poses, out_path, result

    def score_only(
        self, *, receptor_pdbqt: Path, ligand_pdbqt: Path, scoring_function: str = "vina"
    ) -> tuple[float | None, EngineResult]:
        """Score an existing pose without searching (useful for re-docking controls)."""
        args = [
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--score_only",
            "--scoring", scoring_function,
        ]
        result = self.run(args, paths_to_translate=(1, 3))
        match = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?\d+\.\d+)", result.stdout)
        if match is None:
            match = re.search(r"Affinity:\s*(-?\d+\.\d+)", result.stdout)
        return (float(match.group(1)) if match else None), result

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse_log(
        stdout: str,
        *,
        box: DockingBox,
        exhaustiveness: int,
        seed: int | None,
        scoring_function: str,
    ) -> tuple[DockingPose, ...]:
        poses: list[DockingPose] = []
        for line in stdout.splitlines():
            match = re.match(
                r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line
            )
            if not match:
                continue
            mode, score, lower, upper = match.groups()
            poses.append(
                DockingPose(
                    mode=int(mode),
                    score_kcal_per_mol=float(score),
                    rmsd_lower_bound=float(lower),
                    rmsd_upper_bound=float(upper),
                    scoring_function=scoring_function,
                    box=box,
                    exhaustiveness=exhaustiveness,
                    seed=seed,
                )
            )
        return tuple(poses)
