"""Render the JAK3 molecular figures from real platform output.

Every coordinate comes from a structure the platform downloaded; every residue
highlighted comes from a KinasePocket AI run record or from PLIP's interaction
report. Nothing here invents a contact, a residue or a distance.

Usage:  python tools/render/render_figures.py [--frames]
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
DEMO = ROOT / "demo" / "jak3"
FIGS = DEMO / "figures"
DOMAINS = DEMO / "domains"
SCENE = (Path(__file__).resolve().parent / "scene.html").as_uri()

# One palette, used for every figure and every video scene.
COLOURS = {
    "FERM": "#e8893a",
    "SH2": "#e8c93a",
    "JH2": "#2fa84f",
    "JH1": "#9aa4af",
    "ligand": "#ff5fa2",
    "pocket": "#4da3ff",
    "hbond": "#4da3ff",
    "hydrophobic": "#c8a24a",
    "pi": "#39b56a",
    "salt": "#e06c9f",
}
INTERACTION_COLOUR = {
    "hydrogen_bond": COLOURS["hbond"],
    "hydrophobic_interaction": COLOURS["hydrophobic"],
    "pi_stacking": COLOURS["pi"],
    "pi_cation_interaction": COLOURS["pi"],
    "salt_bridge": COLOURS["salt"],
    "water_bridge": "#58c6d6",
    "halogen_bond": "#9a7bd6",
    "metal_complex": "#d08a4a",
}

WIDTH, HEIGHT = 1920, 1080


def latest_run(predicate) -> Path | None:
    runs = sorted(
        [p for p in (ROOT / "runs").glob("*") if p.is_dir()],
        key=os.path.getmtime,
        reverse=True,
    )
    for run in runs:
        try:
            if predicate(run):
                return run
        except Exception:
            continue
    return None


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


class Renderer:
    def __init__(self, page):
        self.page = page

    def scene(self, spec: dict, pdb_text: str) -> None:
        self.page.goto(SCENE)
        self.page.wait_for_function("typeof window.loadScene === 'function'")
        self.page.evaluate("([s, p]) => window.loadScene(s, p)", [spec, pdb_text])
        self.page.wait_for_function("window.renderReady === true", timeout=120000)
        self.page.wait_for_timeout(700)

    def shot(self, out: Path) -> None:
        out.parent.mkdir(parents=True, exist_ok=True)
        self.page.screenshot(path=str(out))
        print("  wrote", out.relative_to(ROOT))

    def spin_frames(self, out_dir: Path, n: int, deg: float, prefix: str) -> int:
        out_dir.mkdir(parents=True, exist_ok=True)
        for i in range(n):
            self.page.screenshot(path=str(out_dir / f"{prefix}_{i:04d}.png"))
            self.page.evaluate(f"window.spinBy({deg}, 'y')")
            self.page.wait_for_timeout(16)
        print(f"  wrote {n} frames to {out_dir.relative_to(ROOT)}/{prefix}_*.png")
        return n


# --------------------------------------------------------------------- scenes


def scene_full_length(r: Renderer, frames: bool) -> None:
    pdb = (DOMAINS / "P52333_full_length.pdb").read_text(encoding="utf-8")
    index = read_json(DOMAINS / "domain_index.json")
    regions = [
        {"start": index[k]["start"], "end": index[k]["end"], "color": COLOURS[k]}
        for k in ("FERM", "SH2", "JH2", "JH1")
        if k in index
    ]
    spec = {
        "title": "JAK3 — full-length domain architecture",
        "subtitle": (
            "AlphaFold model of UniProt P52333 (1124 aa). Domain boundaries are "
            "UniProt-curated annotation retrieved by KinasePocket AI, not a "
            "prediction made here."
        ),
        "baseColor": "#3d444d",
        "regions": regions,
        "legend": [
            {"color": COLOURS[k], "text": f"{index[k]['name']}  {index[k]['start']}–{index[k]['end']}"}
            for k in ("FERM", "SH2", "JH2", "JH1")
            if k in index
        ],
        "credit": [
            "Coordinates: AlphaFold DB · predicted structure, not an experimental observation",
            "Annotation: UniProt P52333 · database annotated",
        ],
        "rotate": {"y": 20},
    }
    r.scene(spec, pdb)
    r.shot(FIGS / "fig1_full_length_domains.png")
    if frames:
        r.spin_frames(DEMO / "video" / "frames", 180, 2.0, "s1_full")


def scene_domain_pair(r: Renderer) -> None:
    """JH2 beside JH1, the two kinase folds, coloured as in the architecture figure."""
    pdb = (DOMAINS / "P52333_full_length.pdb").read_text(encoding="utf-8")
    index = read_json(DOMAINS / "domain_index.json")
    spec = {
        "title": "Two kinase folds in one protein",
        "subtitle": (
            "JH2 pseudokinase (521–781) and JH1 catalytic kinase (822–1111). "
            "KinasePocket AI finds all five catalytic motifs in JH1 and a "
            "substituted HRD (HKN) and DFG (DLN) in JH2."
        ),
        "base": "hidden",
        "regions": [
            {"start": index["JH2"]["start"], "end": index["JH2"]["end"],
             "color": COLOURS["JH2"], "surface": True, "surfaceOpacity": 0.45},
            {"start": index["JH1"]["start"], "end": index["JH1"]["end"],
             "color": COLOURS["JH1"], "surface": True, "surfaceOpacity": 0.45},
        ],
        "legend": [
            {"color": COLOURS["JH2"], "text": "JH2 pseudokinase · HRD→HKN, DFG→DLN"},
            {"color": COLOURS["JH1"], "text": "JH1 catalytic kinase · 5/5 motifs canonical"},
        ],
        "credit": ["Coordinates: AlphaFold DB · predicted structure",
                   "Motifs: KinasePocket AI motif scan · structurally inferred"],
        "zoomTo": {"resi": f"{index['JH2']['start']}-{index['JH1']['end']}"},
        "rotate": {"y": -25},
    }
    r.scene(spec, pdb)
    r.shot(FIGS / "fig2_JH2_vs_JH1.png")


def _interaction_run():
    def ok(run: Path) -> bool:
        inter = run / "outputs" / "interactions.json"
        if not inter.exists():
            return False
        data = read_json(inter)
        return bool(data.get("value", {}).get("ligands"))
    return latest_run(ok)


def scene_atp_pocket(r: Renderer, frames: bool) -> None:
    run = _interaction_run()
    if run is None:
        print("  !! no run with PLIP interactions; skipping ATP-site figures")
        return
    pdb = (run / "outputs" / "prepared.pdb").read_text(encoding="utf-8")
    inter = read_json(run / "outputs" / "interactions.json")["value"]
    pockets = read_json(run / "outputs" / "pockets.json")["value"]
    lig = inter["ligands"][0]
    code = lig["ligand_code"]

    top = pockets["pockets"][0]
    pocket_resi = sorted({
        int("".join(ch for ch in lab.split(":")[1] if ch.isdigit()))
        for lab in top["residue_labels"]
        if ":" in lab and any(ch.isdigit() for ch in lab)
    })

    spec = {
        "title": f"JH1 ATP-binding pocket — {code}",
        "subtitle": (
            f"Consensus pocket 1: {top['consensus_level'].replace('_', ' ')} across "
            f"{', '.join(top['engines'])}. "
            f"{code} occupies this site in the deposited model."
        ),
        "baseColor": "#6e7681",
        "baseOpacity": 1.0,
        "regions": [
            {"start": min(pocket_resi), "end": max(pocket_resi), "color": "#6e7681"},
        ],
        "sticks": [
            {"select": {"resn": code}, "radius": 0.3, "colorscheme": "magentaCarbon"},
        ],
        "surfaces": [
            {"select": {"resi": pocket_resi}, "opacity": 0.55, "color": COLOURS["pocket"]},
        ],
        "legend": [
            {"color": COLOURS["ligand"], "text": f"{code} · experimentally observed in the model"},
            {"color": COLOURS["pocket"], "text": f"Consensus pocket 1 · {len(pocket_resi)} residues"},
        ],
        "credit": [f"Run {run.name}", "Pockets: P2Rank + fpocket + kpai-grid consensus"],
        "zoom": 1.25,
        "rotate": {"y": 15},
    }
    r.scene(spec, pdb)
    r.shot(FIGS / "fig3_JH1_ATP_pocket.png")
    if frames:
        r.spin_frames(DEMO / "video" / "frames", 150, 2.4, "s3_pocket")


def scene_interactions(r: Renderer, frames: bool) -> None:
    run = _interaction_run()
    if run is None:
        return
    pdb_path = run / "outputs" / "prepared.pdb"
    pdb = pdb_path.read_text(encoding="utf-8")
    inter = read_json(run / "outputs" / "interactions.json")["value"]
    lig = inter["ligands"][0]
    code = lig["ligand_code"]

    # Atom serial -> coordinate, straight out of the prepared PDB.
    coords: dict[int, dict] = {}
    for line in pdb.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                serial = int(line[6:11])
                coords[serial] = {"x": float(line[30:38]),
                                  "y": float(line[38:46]),
                                  "z": float(line[46:54])}
            except ValueError:
                continue

    lines, labels, resi = [], [], []
    for item in lig["interactions"]:
        a = coords.get(item.get("ligand_atom") and int(item["ligand_atom"]))
        b = coords.get(item.get("protein_atom") and int(item["protein_atom"]))
        num = "".join(ch for ch in item["residue_label"].split(":")[-1] if ch.isdigit())
        if num:
            resi.append(int(num))
        if not a or not b:
            continue
        colour = INTERACTION_COLOUR.get(item["type"], "#cccccc")
        lines.append({"start": a, "end": b, "color": colour, "width": 5})
        # One label per contact, at the protein atom, carrying residue and
        # measured distance together so nothing has to be read off a line.
        dist = f"  {item['distance_a']} Å" if item.get("distance_a") is not None else ""
        labels.append({
            "text": item["residue_label"].split(":")[-1] + dist,
            "position": {"x": b["x"], "y": b["y"] + 1.9, "z": b["z"]},
            "color": colour, "fontSize": 19,
        })

    present = sorted(set(t["type"] for t in lig["interactions"]))
    spec = {
        "title": f"{code} — detected non-covalent interactions",
        "subtitle": (
            f"{len(lig['interactions'])} interactions found by PLIP "
            f"{inter['engine_version']} from the prepared coordinates. "
            "Distances are measured; interaction type is a geometric assignment."
        ),
        "base": "hidden",
        "sticks": [
            {"select": {"resn": code}, "radius": 0.26, "colorscheme": "magentaCarbon"},
            {"select": {"resi": sorted(set(resi))}, "radius": 0.17,
             "colorscheme": "whiteCarbon"},
        ],
        "lines": lines,
        "labels": labels,
        "legend": [
            {"color": INTERACTION_COLOUR.get(t, "#ccc"), "text": t.replace("_", " ")}
            for t in present
        ],
        "credit": [f"PLIP {inter['engine_version']} · structurally inferred",
                   f"Run {run.name}"],
        "zoomTo": {"resn": code},
        "zoom": 0.78,
    }
    r.scene(spec, pdb)
    r.shot(FIGS / "fig4_interactions_3d.png")
    if frames:
        r.spin_frames(DEMO / "video" / "frames", 150, 2.4, "s4_inter")


# Established JAK biology, used only as the one-line caption for each domain.
# It is NOT computed by this platform and the figures say so in their credit
# line, so that a reader never mistakes a textbook statement of function for a
# result produced here. The boundaries and pLDDT beside it ARE retrieved data.
DOMAIN_FUNCTION = {
    "FERM": "Binds the cytokine receptor (common gamma chain) and anchors JAK3 "
            "to it; required for kinase activity.",
    "SH2":  "Atypical SH2 fold. Structural rather than phosphotyrosine-reading; "
            "with FERM it forms the receptor-binding module.",
    "JH2":  "Pseudokinase. Autoinhibits the catalytic domain; activating "
            "mutations here drive constitutive JAK3 signalling.",
    "JH1":  "The catalytic tyrosine kinase domain. Binds ATP and phosphorylates "
            "substrates — the domain every JAK3 inhibitor targets.",
}
DOMAIN_ORDER = ("FERM", "SH2", "JH2", "JH1")


def scene_domain_spotlight(r: Renderer, frames: bool) -> None:
    """One scene per domain: that domain lit, the rest of the chain dimmed.

    Same coordinates and same palette as the architecture figure, so the four
    scenes read as a tour of one protein rather than four unrelated pictures.
    """
    pdb = (DOMAINS / "P52333_full_length.pdb").read_text(encoding="utf-8")
    index = read_json(DOMAINS / "domain_index.json")
    for n, key in enumerate(DOMAIN_ORDER, start=1):
        if key not in index:
            continue
        d = index[key]
        spec = {
            "title": f"{d['name']} — residues {d['start']}–{d['end']}",
            "subtitle": DOMAIN_FUNCTION[key],
            "baseColor": "#2b3138",
            "baseOpacity": 0.16,
            "regions": [{
                "start": d["start"], "end": d["end"], "color": COLOURS[key],
                "surface": True, "surfaceOpacity": 0.34,
            }],
            "legend": [
                {"color": COLOURS[key],
                 "text": f"{d['short']} · {d['residues']} residues · "
                         f"mean pLDDT {d['mean_plddt']}"},
                {"color": "#2b3138",
                 "text": "rest of the 1124-residue chain, dimmed"},
            ],
            "credit": [
                "Coordinates: AlphaFold DB · predicted structure",
                f"Boundaries: UniProt P52333 '{d['uniprot_feature']}' · database annotated",
                "Domain function in the caption is established JAK biology, not computed here",
            ],
            "zoomTo": {"resi": f"{d['start']}-{d['end']}"},
            "zoom": 0.80,
            "rotate": {"y": 15},
        }
        r.scene(spec, pdb)
        r.shot(FIGS / f"fig6_{n}_{d['short']}_domain.png")
        if frames:
            # 150 x 2.4 deg = one full revolution, so the clip loops seamlessly.
            r.spin_frames(DEMO / "video" / "frames", 150, 2.4, f"s_dom{n}_{d['short']}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--frames", action="store_true", help="also write rotation frames")
    args = ap.parse_args()

    FIGS.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(args=["--force-color-profile=srgb"])
        page = browser.new_page(viewport={"width": WIDTH, "height": HEIGHT},
                                device_scale_factor=1)
        page.on("console", lambda m: print("   [browser]", m.type, m.text[:200])
                if m.type == "error" else None)
        r = Renderer(page)
        print("rendering figures:")
        scene_full_length(r, args.frames)
        scene_domain_spotlight(r, args.frames)
        scene_domain_pair(r)
        scene_atp_pocket(r, args.frames)
        scene_interactions(r, args.frames)
        browser.close()


if __name__ == "__main__":
    main()
