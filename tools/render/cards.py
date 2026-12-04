"""Render the video's title and section cards.

The engine card is filled from the platform's own `kinasepocket engines`
output, so the versions on screen are the versions that actually ran.
"""

from __future__ import annotations

import html
import json
import subprocess
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "demo" / "jak3" / "video" / "cards"
PY = ROOT / ".venv" / "Scripts" / "python.exe"

BASE_CSS = """
  *{box-sizing:border-box} html,body{margin:0;padding:0;width:1920px;height:1080px}
  body{background:#0d1117;color:#e6edf3;font-family:"Segoe UI",Inter,system-ui,sans-serif;
       display:flex;flex-direction:column;justify-content:center;padding:0 128px;}
  h1{font-size:76px;margin:0 0 10px;font-weight:700;letter-spacing:-1px}
  h2{font-size:44px;margin:0 0 26px;font-weight:650}
  .kicker{font-size:21px;letter-spacing:4.5px;text-transform:uppercase;color:#4da3ff;
          margin-bottom:26px;font-weight:600}
  p{font-size:28px;line-height:1.62;color:#c9d1d9;max-width:1450px;margin:0 0 20px}
  .accent{height:5px;width:150px;background:linear-gradient(90deg,#4da3ff,#2fa84f);
          margin:30px 0 38px;border-radius:3px}
  table{border-collapse:collapse;font-size:27px;margin-top:14px}
  td{padding:13px 40px 13px 0;border-bottom:1px solid #21262d}
  .ok{color:#2fa84f;font-weight:650} .no{color:#8b949e}
  .mono{font-family:"Cascadia Code",Consolas,monospace}
  ul{font-size:28px;line-height:1.85;color:#c9d1d9;margin:6px 0 0;padding-left:30px}
  .foot{position:absolute;left:128px;bottom:62px;font-size:19px;color:#6e7681}
  .brand{position:absolute;right:128px;bottom:62px;font-size:19px;color:#6e7681}
"""


def page_html(body: str) -> str:
    return f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{BASE_CSS}</style>" \
           f"</head><body>{body}</body></html>"


def engines_table() -> str:
    try:
        raw = subprocess.run(
            [str(PY), "-m", "kinasepocket.cli", "engines"],
            capture_output=True, text=True, cwd=str(ROOT), timeout=600,
        ).stdout
    except Exception:
        raw = ""
    rows = []
    for line in raw.splitlines():
        parts = line.split()
        if len(parts) >= 3 and parts[1] in {"native", "wsl", "docker", "disabled"}:
            name, runner, avail = parts[0], parts[1], parts[2]
            version = " ".join(parts[3:])[:46]
            mark = "<span class='ok'>installed</span>" if avail == "yes" \
                else "<span class='no'>not installed</span>"
            rows.append(
                f"<tr><td class='mono'>{html.escape(name)}</td>"
                f"<td>{mark}</td><td class='mono'>{html.escape(version)}</td>"
                f"<td class='no'>{html.escape(runner)}</td></tr>"
            )
    return "<table>" + "".join(rows) + "</table>" if rows else "<p>engine list unavailable</p>"


CARDS: dict[str, str] = {
    "c1_title": """
      <div class='kicker'>Scientific software demonstration</div>
      <h1>KinasePocket AI</h1>
      <div class='accent'></div>
      <p>Protein structural intelligence and kinase drug discovery —
         structural bioinformatics, cheminformatics, molecular modelling and
         AI-assisted analysis in one reproducible platform.</p>
      <div class='foot'>Case study: human JAK3 · UniProt P52333</div>
      <div class='brand'>Every value carries its provenance</div>""",

    "c2_problem": """
      <div class='kicker'>The problem</div>
      <h2>Which pocket matters, and how much of the answer is measured?</h2>
      <div class='accent'></div>
      <ul>
        <li>A top-ranked pocket is not automatically the biological site</li>
        <li>A docking score is not a binding affinity</li>
        <li>A prediction is not experimental evidence</li>
        <li>A missing engine must not become a silent approximation</li>
      </ul>
      <div class='foot'>Enforced in code, not only in documentation</div>""",

    "c3_engines": """
      <div class='kicker'>Architecture</div>
      <h2>External engines, verified at run time</h2>
      __ENGINES__
      <div class='foot'>Live output of <span class='mono'>kinasepocket engines</span> on the
        machine that produced this demonstration</div>""",

    "c4_provenance": """
      <div class='kicker'>Provenance model</div>
      <h2>Five classes, attached to every value</h2>
      <div class='accent'></div>
      <ul>
        <li><b>Experimental</b> — observed in a deposited structure</li>
        <li><b>Database annotated</b> — curated by UniProt, InterPro or KLIFS</li>
        <li><b>Computationally predicted</b> — produced by an engine or model</li>
        <li><b>Structurally inferred</b> — geometry read off coordinates</li>
        <li><b>Insufficient evidence</b> — always a reachable answer</li>
      </ul>
      <div class='foot'>Provenance can only degrade; upgrading it raises an error</div>""",

    "c5_close": """
      <div class='kicker'>Summary</div>
      <h1>Traceable by construction</h1>
      <div class='accent'></div>
      <p>Five engines. Four JAK3 domains. One crystal structure, one AlphaFold
         model, and every interaction measured rather than asserted.
         Each run is written to disk with its inputs, engine versions and
         caveats, so any number on screen can be traced back to the tool that
         produced it.</p>
      <div class='foot'>KinasePocket AI</div>
      <div class='brand'>Predictions are not experimental evidence</div>""",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    table = engines_table()
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        page = browser.new_page(viewport={"width": 1920, "height": 1080})
        for name, body in CARDS.items():
            page.set_content(page_html(body.replace("__ENGINES__", table)))
            page.wait_for_timeout(260)
            path = OUT / f"{name}.png"
            page.screenshot(path=str(path))
            print("wrote", path.relative_to(ROOT))
        browser.close()


if __name__ == "__main__":
    main()
