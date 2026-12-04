"""P2Rank adapter - machine-learning ligand-binding-site prediction.

P2Rank runs on the JVM, which makes it the one pocket engine in this platform
that works natively on Windows (requires a JRE; version 2.5.1 supports Java
17-24).  It is the primary pocket predictor.

Scientific caveat carried on every result: P2Rank is trained predominantly on
orthosteric, ligandable sites, so a high score is evidence of ligandability, not
of biological relevance, and allosteric recall is a known weakness.  That is
why :mod:`kinasepocket.analysis.pockets` combines it with a geometric method
rather than treating it as the answer.
"""

from __future__ import annotations

import csv
import dataclasses
import tempfile
from pathlib import Path
from typing import Any

from ..core.errors import EngineExecutionError
from .base import Engine, EngineResult, remove_scratch_tree

__all__ = ["P2RankPocket", "P2RankEngine"]


@dataclasses.dataclass(frozen=True, slots=True)
class P2RankPocket:
    """One pocket predicted by P2Rank."""

    rank: int
    name: str
    score: float
    probability: float | None
    centre: tuple[float, float, float]
    residue_labels: tuple[str, ...]
    surface_atom_count: int | None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


class P2RankEngine(Engine):
    name = "p2rank"
    version_args = ("-h",)
    version_pattern = r"\d+\.\d+(\.\d+)?"
    citation = "Krivak & Hoksza, J Cheminform 2018; Jakubec et al., NAR 2022"
    licence = "see upstream repository - confirm before redistribution"

    def predict(
        self,
        structure_path: Path,
        *,
        work_dir: Path | None = None,
        model: str | None = None,
    ) -> tuple[tuple[P2RankPocket, ...], EngineResult]:
        """Predict pockets for a structure file.

        Returns the parsed pockets and the full invocation record.  Raises
        :class:`EngineNotAvailableError` when P2Rank is not installed - the
        caller must then omit P2Rank from the consensus and say so, never
        substitute an approximation.
        """
        self.require()
        structure_path = Path(structure_path)
        scratch = None
        if work_dir is None:
            scratch = Path(tempfile.mkdtemp(prefix="kpai-p2rank-"))
            work_dir = scratch
        work_dir.mkdir(parents=True, exist_ok=True)

        args = ["predict", "-f", str(structure_path), "-o", str(work_dir)]
        if model:
            args += ["-c", model]

        try:
            result = self.run(args, timeout=self.engine_config.timeout_s, paths_to_translate=(2, 4))
            pockets = self._parse_predictions(work_dir, structure_path)
        finally:
            if scratch is not None and not pocket_files_kept(work_dir):
                remove_scratch_tree(scratch)
        return pockets, result

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse_predictions(work_dir: Path, structure_path: Path) -> tuple[P2RankPocket, ...]:
        candidates = sorted(work_dir.glob(f"{structure_path.name}_predictions.csv"))
        if not candidates:
            candidates = sorted(work_dir.glob("*_predictions.csv"))
        if not candidates:
            raise EngineExecutionError(
                "P2Rank produced no predictions CSV; the structure may have been "
                f"rejected (searched {work_dir})"
            )
        path = candidates[0]
        pockets: list[P2RankPocket] = []
        with path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                clean = { (k or "").strip(): (v or "").strip() for k, v in row.items() }
                try:
                    pockets.append(
                        P2RankPocket(
                            rank=int(float(clean.get("rank", len(pockets) + 1))),
                            name=clean.get("name", f"pocket{len(pockets) + 1}"),
                            score=float(clean.get("score", "nan")),
                            probability=_opt_float(clean.get("probability")),
                            centre=(
                                float(clean.get("center_x", "nan")),
                                float(clean.get("center_y", "nan")),
                                float(clean.get("center_z", "nan")),
                            ),
                            residue_labels=tuple(
                                token for token in (clean.get("residue_ids") or "").split() if token
                            ),
                            surface_atom_count=_opt_int(clean.get("surf_atom_ids_count"))
                            or (
                                len((clean.get("surf_atom_ids") or "").split())
                                if clean.get("surf_atom_ids")
                                else None
                            ),
                        )
                    )
                except (TypeError, ValueError) as exc:
                    raise EngineExecutionError(
                        f"could not parse a P2Rank prediction row from {path}: {exc}"
                    ) from exc
        return tuple(pockets)


def pocket_files_kept(work_dir: Path) -> bool:
    """Whether the caller asked for the engine's own files to be preserved."""
    return (work_dir / ".keep").exists()


def _opt_float(value: str | None) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _opt_int(value: str | None) -> int | None:
    try:
        return int(float(value))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
