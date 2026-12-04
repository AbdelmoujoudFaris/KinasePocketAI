"""Tests for the command line front end."""

from __future__ import annotations

import pytest
from synthetic import hollow_shell_pdb

from kinasepocket import cli


def test_a_pasted_sequence_is_not_mistaken_for_a_path():
    """Regression: a sequence longer than the OS path limit is still an input.

    ``Path(x).exists()`` raises OSError (ENAMETOOLONG) rather than returning
    False, which used to abort the CLI with a traceback before the analysis
    even started.
    """
    assert cli._looks_like_existing_path("M" * 5000) is False


def test_an_existing_file_is_recognised_as_a_path(tmp_path):
    path = tmp_path / "structure.pdb"
    path.write_text("x", encoding="utf-8")
    assert cli._looks_like_existing_path(str(path)) is True
    assert cli._looks_like_existing_path(str(tmp_path / "absent.pdb")) is False


@pytest.fixture()
def cavity_file(tmp_path):
    path = tmp_path / "cavity.pdb"
    path.write_text(hollow_shell_pdb(), encoding="utf-8")
    return path


def test_cli_run_on_a_cavity_structure_reports_the_internal_detector(
    cavity_file, tmp_path, monkeypatch, capsys
):
    """With no external engine, the internal scan is named and labelled triage.

    The engines are disabled explicitly rather than left to the host: this
    asserts what the platform says when a pocket engine is *absent*, so on a
    machine where P2Rank or fpocket is installed the run would legitimately
    report a real engine instead and the assertions below would not apply.
    """
    monkeypatch.setenv("KPAI_RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("KPAI_CACHE_DIR", str(tmp_path / "cache"))
    for engine in ("P2RANK", "FPOCKET", "VINA", "PLIP", "DSSP", "GNINA"):
        monkeypatch.setenv(f"KPAI_ENGINE_{engine}_RUNNER", "disabled")
    exit_code = cli.main(["--offline", "analyse", str(cavity_file), "--file"])
    out = capsys.readouterr().out
    assert exit_code == 0
    # The internal scan must be named, and labelled as triage only.
    assert "kpai-grid" in out
    assert "internal_triage_only" in out
    assert "engines unavailable" in out
    # No value may be presented where the evidence was insufficient.
    assert "insufficient evidence" in out


def test_cli_prints_the_motif_scan(tmp_path, monkeypatch, capsys):
    from test_analysis import EGFR_KINASE_DOMAIN

    monkeypatch.setenv("KPAI_RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("KPAI_CACHE_DIR", str(tmp_path / "cache"))
    exit_code = cli.main(["--offline", "analyse", EGFR_KINASE_DOMAIN])
    out = capsys.readouterr().out
    assert exit_code == 0
    assert "Catalytic motifs" in out
    assert "VAIK" in out
    assert "canonical order: yes" in out
    # Absence of a motif must never be reported as a conclusion.
    assert "not matched: APE" in out
    assert "does not by itself establish" in out
