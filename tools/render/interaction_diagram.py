"""Build a 2D ligand-interaction diagram from PLIP output.

The ligand depiction is drawn by RDKit from the ligand's own SMILES. The
residues, interaction types and distances come from the PLIP report in the run
record.

Honest scope: residue *positions* around the ligand are laid out for legibility
and carry no structural meaning. The interaction type, the partner residue and
the distance are real. The figure says so on its face.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Draw
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parents[2]
DEMO = ROOT / "demo" / "jak3"
FIGS = DEMO / "figures"

COLOUR = {
    "hydrogen_bond": "#2f7fd4",
    "hydrophobic_interaction": "#b8862f",
    "pi_stacking": "#2f9e55",
    "pi_cation_interaction": "#2f9e55",
    "salt_bridge": "#cc5588",
    "water_bridge": "#3aa8bb",
    "halogen_bond": "#8060c0",
    "metal_complex": "#c07a35",
}
PRETTY = {
    "hydrogen_bond": "hydrogen bond",
    "hydrophobic_interaction": "hydrophobic",
    "pi_stacking": "π-stacking",
    "pi_cation_interaction": "π-cation",
    "salt_bridge": "salt bridge",
    "water_bridge": "water bridge",
    "halogen_bond": "halogen bond",
    "metal_complex": "metal complex",
}

W, H = 1920, 1080
CX, CY = 960, 560
MOL_W, MOL_H = 560, 420


def latest_interaction_run() -> Path:
    runs = sorted((ROOT / "runs").glob("*"), key=os.path.getmtime, reverse=True)
    for run in runs:
        p = run / "outputs" / "interactions.json"
        if p.exists():
            data = json.loads(p.read_text(encoding="utf-8"))
            if data.get("value", {}).get("ligands"):
                return run
    raise SystemExit("no run with PLIP interactions found")


def mol_svg(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(f"RDKit could not parse the ligand SMILES: {smiles}")
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(MOL_W, MOL_H)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 3
    opts.setBackgroundColour((0, 0, 0, 0))
    # Light-on-dark palette for the atoms
    opts.updateAtomPalette({
        6: (0.92, 0.94, 0.96), 7: (0.42, 0.62, 0.94), 8: (0.90, 0.36, 0.33),
        9: (0.55, 0.85, 0.55), 16: (0.90, 0.78, 0.35), 17: (0.45, 0.82, 0.45),
        35: (0.76, 0.50, 0.30), 15: (0.95, 0.60, 0.30),
    })
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    return svg.split("?>", 1)[-1].strip()


def esc(text: str) -> str:
    return (text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def build(run: Path, smiles: str, ligand_name: str) -> Path:
    data = json.loads((run / "outputs" / "interactions.json").read_text(encoding="utf-8"))
    v = data["value"]
    lig = v["ligands"][0]
    code = lig["ligand_code"]

    # One node per (residue, interaction type), in PLIP's own order.
    nodes = []
    seen = set()
    for item in lig["interactions"]:
        key = (item["residue_label"], item["type"])
        if key in seen:
            continue
        seen.add(key)
        nodes.append(item)

    n = len(nodes)
    rx, ry = 620, 350
    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" font-family="Segoe UI, Inter, system-ui, sans-serif">'
    )
    parts.append(f'<rect width="{W}" height="{H}" fill="#0d1117"/>')

    parts.append(
        f'<text x="34" y="58" fill="#e6edf3" font-size="34" font-weight="650">'
        f'{esc(ligand_name)} — 2D interaction map</text>'
    )
    parts.append(
        f'<text x="34" y="94" fill="#9aa4af" font-size="17">'
        f'{len(lig["interactions"])} interactions detected by PLIP {esc(str(v["engine_version"]))} '
        f'in run {esc(run.name)}. Ligand drawn by RDKit from its RCSB SMILES.</text>'
    )

    # Ligand depiction in the centre
    parts.append(
        f'<g transform="translate({CX - MOL_W // 2},{CY - MOL_H // 2})">{mol_svg(smiles)}</g>'
    )
    # Ligand code as a badge next to the title, not over the diagram, where a
    # connector would cross it.
    parts.append(
        f'<rect x="34" y="112" rx="7" width="{46 + 11 * len(code)}" height="30" '
        f'fill="#2a1420" stroke="#ff5fa2" stroke-width="1.6"/>'
        f'<text x="{34 + (46 + 11 * len(code)) / 2:.0f}" y="133" fill="#ff5fa2" '
        f'font-size="17" font-weight="650" text-anchor="middle">ligand {esc(code)}</text>'
    )

    # Residue nodes on an ellipse
    for i, item in enumerate(nodes):
        angle = -math.pi / 2 + (2 * math.pi * i / max(n, 1))
        x, y = CX + rx * math.cos(angle), CY + ry * math.sin(angle)
        colour = COLOUR.get(item["type"], "#9aa4af")
        # connector stops short of the ligand box
        ex = CX + (MOL_W * 0.42) * math.cos(angle)
        ey = CY + (MOL_H * 0.46) * math.sin(angle)
        parts.append(
            f'<line x1="{ex:.1f}" y1="{ey:.1f}" x2="{x:.1f}" y2="{y:.1f}" '
            f'stroke="{colour}" stroke-width="2.6" stroke-dasharray="9 7" opacity="0.95"/>'
        )
        label = item["residue_label"].split(":")[-1]
        dist = item.get("distance_a")
        ang = item.get("angle_deg")
        parts.append(
            f'<rect x="{x - 96:.1f}" y="{y - 34:.1f}" rx="10" width="192" height="68" '
            f'fill="#161b22" stroke="{colour}" stroke-width="2.4"/>'
        )
        parts.append(
            f'<text x="{x:.1f}" y="{y - 8:.1f}" fill="#e6edf3" font-size="21" '
            f'font-weight="650" text-anchor="middle">{esc(label)}</text>'
        )
        detail = PRETTY.get(item["type"], item["type"])
        if dist is not None:
            detail += f" · {dist} Å"
        parts.append(
            f'<text x="{x:.1f}" y="{y + 15:.1f}" fill="{colour}" font-size="15" '
            f'text-anchor="middle">{esc(detail)}</text>'
        )
        if ang is not None:
            parts.append(
                f'<text x="{x:.1f}" y="{y + 32:.1f}" fill="#8b949e" font-size="13" '
                f'text-anchor="middle">angle {ang}°</text>'
            )

    # Legend
    present = []
    for item in nodes:
        if item["type"] not in present:
            present.append(item["type"])
    for i, t in enumerate(present):
        y = 980 + i * 0
        x = 34 + i * 250
        parts.append(
            f'<rect x="{x}" y="{980}" width="16" height="16" rx="3" fill="{COLOUR.get(t, "#999")}"/>'
        )
        parts.append(
            f'<text x="{x + 26}" y="{993}" fill="#c9d1d9" font-size="16">'
            f'{esc(PRETTY.get(t, t))}</text>'
        )

    parts.append(
        f'<text x="34" y="1046" fill="#6e7681" font-size="14">'
        f'Interaction type, partner residue, distance and angle are PLIP output. '
        f'Residue positions in this diagram are laid out for legibility and carry '
        f'no structural meaning — see the 3D figure for real geometry.</text>'
    )
    parts.append(
        f'<text x="{W - 34}" y="1046" fill="#6e7681" font-size="14" text-anchor="end">'
        f'KinasePocket AI · structurally inferred</text>'
    )
    parts.append("</svg>")

    FIGS.mkdir(parents=True, exist_ok=True)
    out = FIGS / f"fig5_{code}_2D_interaction_map.svg"
    out.write_text("\n".join(parts), encoding="utf-8")
    print("wrote", out.relative_to(ROOT))
    return out


if __name__ == "__main__":
    import sys

    # Tofacitinib (MI1), SMILES as retrieved from RCSB for the ligand in 3LXK.
    smiles = sys.argv[1] if len(sys.argv) > 1 else \
        r"C[C@@H]1CCN(C[C@@H]1N(C)c2ncnc3[nH]ccc23)C(=O)CC#N"
    name = sys.argv[2] if len(sys.argv) > 2 else "Tofacitinib (CP-690550)"
    build(latest_interaction_run(), smiles, name)
