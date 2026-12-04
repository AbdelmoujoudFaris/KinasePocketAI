"""Record a real KinasePocket AI session in the browser.

This drives the actual GUI at http://127.0.0.1:8010 and records what happens.
Nothing is staged: the analysis runs live against RCSB, UniProt, KLIFS and the
installed engines while the recording is in progress.

Usage: python tools/render/record_gui.py [--base http://127.0.0.1:8010]
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "demo" / "jak3" / "video" / "gui"
SHOTS = ROOT / "demo" / "jak3" / "shots"


def glide(page, to: int, steps: int = 34, pause: int = 42) -> None:
    """Scroll smoothly, so the recording reads as a person reading."""
    current = page.evaluate("window.scrollY")
    for i in range(1, steps + 1):
        y = current + (to - current) * i / steps
        page.evaluate(f"window.scrollTo(0,{y:.0f})")
        page.wait_for_timeout(pause)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="http://127.0.0.1:8010")
    args = ap.parse_args()

    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True, exist_ok=True)
    SHOTS.mkdir(parents=True, exist_ok=True)

    with sync_playwright() as pw:
        browser = pw.chromium.launch(args=["--force-color-profile=srgb"])
        ctx = browser.new_context(
            viewport={"width": 1920, "height": 1080},
            record_video_dir=str(OUT),
            record_video_size={"width": 1920, "height": 1080},
        )
        page = ctx.new_page()

        print("1. opening the GUI")
        page.goto(args.base)
        page.wait_for_selector("#run")
        page.wait_for_timeout(2200)
        page.screenshot(path=str(SHOTS / "20_gui_landing.png"))

        print("2. entering the JAK3 structure and its ligand")
        page.fill("#input", "")
        page.type("#input", "3LXK", delay=135)
        page.wait_for_timeout(500)
        page.fill("#ligand", "")
        page.type("#ligand", "MI1", delay=150)
        page.wait_for_timeout(700)
        page.select_option("#mode", "protein_with_selected_ligands")
        page.wait_for_timeout(900)
        page.screenshot(path=str(SHOTS / "21_gui_request_filled.png"))

        print("3. running the analysis (live: RCSB, KLIFS, P2Rank, fpocket, PLIP)")
        page.click("#run")
        page.wait_for_selector("text=Pipeline stages", timeout=300000)
        page.wait_for_timeout(2600)
        page.screenshot(path=str(SHOTS / "22_gui_result_top.png"))

        print("4. reading the result")
        for target, shot, hold in (
            (520, "23_gui_stages.png", 2100),
            (1150, "24_gui_classification.png", 2400),
            (1900, "25_gui_kinase_annotation.png", 2400),
            (2700, "26_gui_pockets.png", 2600),
            (3450, "27_gui_3d_viewer.png", 3000),
            (4200, "28_gui_interactions.png", 3000),
            (4950, "29_gui_covalent.png", 2400),
        ):
            glide(page, target)
            page.wait_for_timeout(hold)
            page.screenshot(path=str(SHOTS / shot))

        print("5. the 3D viewer, rotated by hand")
        viewer = page.query_selector("#viewer") or page.query_selector("canvas")
        if viewer:
            viewer.scroll_into_view_if_needed()
            page.wait_for_timeout(900)
            box = viewer.bounding_box()
            if box:
                cx = box["x"] + box["width"] / 2
                cy = box["y"] + box["height"] / 2
                page.mouse.move(cx, cy)
                page.mouse.down()
                for dx in range(0, 300, 10):
                    page.mouse.move(cx + dx, cy + dx / 5)
                    page.wait_for_timeout(26)
                page.mouse.up()
                page.wait_for_timeout(1400)
                page.screenshot(path=str(SHOTS / "30_gui_3d_rotated.png"))

        print("6. the stored-run record")
        glide(page, 0)
        page.wait_for_timeout(1200)
        options = page.eval_on_selector_all(
            "#past-runs option", "els => els.map(e => e.value).filter(Boolean)"
        )
        if options:
            page.select_option("#past-runs", options[0])
            page.wait_for_timeout(3000)
            page.screenshot(path=str(SHOTS / "31_gui_past_run.png"))

        page.wait_for_timeout(1500)
        video = page.video
        ctx.close()
        browser.close()
        if video:
            src = Path(video.path())
            dest = OUT / "gui_session.webm"
            if src.exists() and src != dest:
                src.replace(dest)
            print("recorded", dest.relative_to(ROOT))


if __name__ == "__main__":
    main()
