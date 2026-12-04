"""Phase 4 exit criterion: do the computed conformational labels match KLIFS?

The DFG and alphaC state labels in :mod:`kinasepocket.analysis.kinase` come from
distance thresholds that are **provisional** until this benchmark has been run.
Until then every annotation carries the
``conformation_thresholds_provisional`` caveat, and this script is what removes
the basis for it.

What it does
------------

For each PDB entry in the benchmark set:

1. fetch the structure and its KLIFS annotation;
2. compute the conformational state from the coordinates;
3. compare with KLIFS's curated call.

It then reports the agreement rate, a confusion matrix, and every disagreement
with the measured distances, so the thresholds can be tuned against evidence
rather than guessed.

**It does not tune the thresholds automatically.** Fitting thresholds to the
same data you then report agreement on would be circular. Use the output to
choose thresholds deliberately, record them in ``kinasepocket.toml``, and keep a
held-out set.

Requirements: network access to RCSB and KLIFS. Run::

    python benchmarks/conformation_benchmark.py
    python benchmarks/conformation_benchmark.py --pdb-ids 3POZ,1M17,2ITY --json out.json
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from kinasepocket.analysis.kinase import DEFAULT_THRESHOLDS, annotate_kinase_structure
from kinasepocket.core.config import load_config
from kinasepocket.core.errors import DataSourceError, KinasePocketError
from kinasepocket.data.fetch import Fetcher
from kinasepocket.data.klifs import KlifsClient
from kinasepocket.data.rcsb import RcsbClient
from kinasepocket.io.structure import parse_structure

# A starting set spanning conformational states and kinase groups.  It is
# deliberately small and deliberately not curated by this project: extend it
# from KLIFS itself, and keep a held-out portion.
DEFAULT_SET: tuple[str, ...] = (
    # EGFR (TK): active-like and inactive-like
    "3POZ", "1M17", "2ITY", "4HJO",
    # ABL1 (TK): imatinib-bound DFG-out and type-I bound
    "2HYY", "2GQG", "3OXZ",
    # CDK2 (CMGC)
    "1HCK", "1FIN",
    # p38alpha (CMGC): DFG-out with BIRB-796
    "1KV2", "1A9U",
    # BRAF (TKL)
    "4MNE", "1UWH",
    # SRC (TK)
    "2SRC", "1Y57",
    # AURKA (Other)
    "3H0Y",
    # PKA (AGC): the reference active kinase
    "1ATP",
)


def run(pdb_ids: tuple[str, ...], *, offline: bool = False) -> dict[str, Any]:
    config = load_config()
    config.offline = offline
    fetcher = Fetcher(config)
    rcsb = RcsbClient(fetcher)
    klifs = KlifsClient(fetcher)

    rows: list[dict[str, Any]] = []
    for pdb_id in pdb_ids:
        row: dict[str, Any] = {"pdb_id": pdb_id}
        try:
            payload, _source = rcsb.fetch_structure(pdb_id)
            klifs_evidence = klifs.structures_for_pdb(pdb_id)
            if not klifs_evidence.is_known:
                row["status"] = "no_klifs_annotation"
                row["detail"] = klifs_evidence.caveats[0].message
                rows.append(row)
                continue

            entry = klifs_evidence.value[0]
            parsed = parse_structure(payload, identifier=pdb_id, filename=f"{pdb_id}.cif")
            annotation = annotate_kinase_structure(
                parsed, chain_id=entry.chain, klifs=klifs_evidence
            )
            if not annotation.is_known:
                row["status"] = "annotation_insufficient"
                row["detail"] = annotation.caveats[0].message
                rows.append(row)
                continue

            value = annotation.value
            row.update(
                status="compared",
                kinase=entry.kinase_name,
                group=entry.kinase_group,
                klifs_dfg=(entry.dfg or "unassigned"),
                klifs_alpha_c=(entry.alpha_c or "unassigned"),
                computed_dfg=value.dfg_state,
                computed_alpha_c=value.alpha_c_state,
                salt_bridge_a=value.measurements.salt_bridge_a,
                dfg_d1_a=value.measurements.dfg_d1_a,
                dfg_d2_a=value.measurements.dfg_d2_a,
                dfg_agrees=_agrees(entry.dfg, value.dfg_state),
                alpha_c_agrees=_agrees(entry.alpha_c, value.alpha_c_state),
            )
        except (DataSourceError, KinasePocketError) as exc:
            row["status"] = "failed"
            row["detail"] = f"{type(exc).__name__}: {exc}"
        rows.append(row)

    return {"thresholds": DEFAULT_THRESHOLDS, "rows": rows, "summary": _summarise(rows)}


def _agrees(klifs_state: str | None, computed: str) -> bool | None:
    """True/False only when both sides made a definite call."""
    if not klifs_state or klifs_state.lower() not in {"in", "out"}:
        return None
    if computed not in {"in", "out"}:
        return None
    return klifs_state.lower() == computed


def _summarise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    compared = [r for r in rows if r.get("status") == "compared"]
    summary: dict[str, Any] = {
        "entries_requested": len(rows),
        "entries_compared": len(compared),
        "entries_without_klifs": sum(1 for r in rows if r.get("status") == "no_klifs_annotation"),
        "entries_failed": sum(1 for r in rows if r.get("status") == "failed"),
    }
    for field in ("dfg", "alpha_c"):
        decided = [r for r in compared if r.get(f"{field}_agrees") is not None]
        agree = sum(1 for r in decided if r[f"{field}_agrees"])
        summary[field] = {
            "decided": len(decided),
            "agree": agree,
            "agreement_rate": round(agree / len(decided), 3) if decided else None,
            "undecided": len(compared) - len(decided),
            "confusion": dict(
                Counter(
                    f"klifs={r[f'klifs_{field}']}|computed={r[f'computed_{field}']}"
                    for r in compared
                )
            ),
        }
    summary["disagreements"] = [
        {
            "pdb_id": r["pdb_id"],
            "kinase": r.get("kinase"),
            "field": field,
            "klifs": r[f"klifs_{field}"],
            "computed": r[f"computed_{field}"],
            "salt_bridge_a": r.get("salt_bridge_a"),
            "dfg_d1_a": r.get("dfg_d1_a"),
            "dfg_d2_a": r.get("dfg_d2_a"),
        }
        for r in compared
        for field in ("dfg", "alpha_c")
        if r.get(f"{field}_agrees") is False
    ]
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pdb-ids", default=",".join(DEFAULT_SET), help="comma-separated PDB IDs"
    )
    parser.add_argument("--json", type=Path, default=None, help="write the full result here")
    parser.add_argument("--offline", action="store_true", help="use only cached data")
    args = parser.parse_args()

    ids = tuple(p.strip().upper() for p in args.pdb_ids.split(",") if p.strip())
    result = run(ids, offline=args.offline)
    summary = result["summary"]

    print(f"\nConformational-state benchmark: {summary['entries_compared']} of "
          f"{summary['entries_requested']} entries compared")
    if summary["entries_without_klifs"]:
        print(f"  {summary['entries_without_klifs']} entry(ies) had no KLIFS annotation")
    if summary["entries_failed"]:
        print(f"  {summary['entries_failed']} entry(ies) failed to process")

    for field, label in (("dfg", "DFG"), ("alpha_c", "alphaC")):
        stats = summary[field]
        rate = stats["agreement_rate"]
        print(
            f"\n{label}: {stats['agree']}/{stats['decided']} agree"
            + (f" ({rate:.0%})" if rate is not None else " (no decided comparisons)")
            + f", {stats['undecided']} undecided"
        )
        for key, count in sorted(stats["confusion"].items()):
            print(f"    {key}: {count}")

    if summary["disagreements"]:
        print("\nDisagreements (the thresholds must be judged against these):")
        for item in summary["disagreements"]:
            print(
                f"  {item['pdb_id']} {item['kinase'] or ''} {item['field']}: "
                f"KLIFS {item['klifs']} vs computed {item['computed']} "
                f"(salt bridge {item['salt_bridge_a']} A, D1 {item['dfg_d1_a']} A, "
                f"D2 {item['dfg_d2_a']} A)"
            )

    print(
        "\nThresholds used: "
        + ", ".join(f"{k}={v}" for k, v in result["thresholds"].items())
    )
    print(
        "These thresholds were NOT fitted to this data. Choose them deliberately, "
        "record them in kinasepocket.toml, and keep a held-out set.\n"
    )

    if args.json:
        args.json.write_text(json.dumps(result, indent=2), encoding="utf-8")
        print(f"full result written to {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
