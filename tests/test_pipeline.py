"""End-to-end pipeline tests, run entirely offline.

These tests exercise the whole platform on a local structure file with the
network disabled.  That is the hardest case for the integrity rules: with no
UniProt, no InterPro and no KLIFS, almost every stage has to degrade - and each
degradation has to be recorded, with a reason, rather than filled in.
"""

from __future__ import annotations

import json

import pytest
from synthetic import kinase_like_pdb

from kinasepocket.analysis.pipeline import AnalysisRequest, Pipeline
from kinasepocket.core.config import load_config
from kinasepocket.io.prepare import PreparationMode


@pytest.fixture()
def offline_pipeline(tmp_path):
    cfg = load_config()
    cfg.cache_dir = tmp_path / "cache"
    cfg.runs_dir = tmp_path / "runs"
    cfg.cache_dir.mkdir(parents=True)
    cfg.runs_dir.mkdir(parents=True)
    cfg.offline = True
    return Pipeline(cfg)


@pytest.fixture()
def structure_file(tmp_path):
    path = tmp_path / "kinase_like.pdb"
    path.write_text(kinase_like_pdb(include_ligand=True), encoding="utf-8")
    return path


def test_pipeline_runs_offline_on_a_local_file(offline_pipeline, structure_file):
    result = offline_pipeline.analyse(
        AnalysisRequest(
            input=str(structure_file),
            input_is_path=True,
            mutations=("A705W",),
            ligand_smiles="C=CC(=O)Nc1ccccc1",
        )
    )
    assert result.run_dir.exists()
    assert result.stages["resolve_input"].startswith("completed")
    assert result.stages["parse_structure"] == "completed"
    assert result.stages["prepare"] == "completed"
    assert result.stages["classification"] == "completed"
    assert result.stages["covalent"] == "completed"
    assert result.stages["mutations"] == "completed"


def test_offline_stages_say_why_they_were_skipped(offline_pipeline, structure_file):
    result = offline_pipeline.analyse(
        AnalysisRequest(input=str(structure_file), input_is_path=True)
    )
    # A local file carries no accession, so curated annotation is impossible.
    assert "no UniProt accession" in result.stages["annotation"]
    assert "KLIFS is indexed by PDB entry" in result.stages["klifs"]
    codes = {c.code for c in result.caveats}
    assert "no_accession" in codes


def test_classification_abstains_without_curated_annotation(offline_pipeline, structure_file):
    result = offline_pipeline.analyse(
        AnalysisRequest(input=str(structure_file), input_is_path=True)
    )
    assert result.classification is not None
    verdict = result.classification.value.kinase_verdict.value
    # With no UniProt, no InterPro and no KLIFS, the honest answer is abstain.
    assert verdict == "abstain"
    # And kinase-specific annotation must therefore be skipped, not attempted.
    assert result.stages["kinase_annotation"].startswith("skipped")


def test_pocket_stage_reports_unavailable_engines_instead_of_faking_them(
    offline_pipeline, structure_file
):
    result = offline_pipeline.analyse(
        AnalysisRequest(input=str(structure_file), input_is_path=True)
    )
    assert result.pockets is not None
    if result.pockets.is_known:
        consensus = result.pockets.value
        assert "p2rank" in consensus.engines_unavailable
        assert "fpocket" in consensus.engines_unavailable
        assert consensus.engines_used == ["kpai-grid"] or consensus.engines_used == []
    else:
        # No cavity in this fixture is a legitimate outcome; it must then be
        # reported as insufficient evidence rather than as an empty success.
        assert result.pockets.caveats


def test_run_directory_is_complete_and_reproducible(offline_pipeline, structure_file):
    result = offline_pipeline.analyse(
        AnalysisRequest(
            input=str(structure_file),
            input_is_path=True,
            preparation_mode=PreparationMode.DOCKING_RECEPTOR,
        )
    )
    manifest = json.loads((result.run_dir / "manifest.json").read_text())

    assert manifest["status"] == "completed"
    assert manifest["schema_version"] == 1
    # Inputs are stored with digests so the run can be replayed byte-for-byte.
    assert manifest["inputs"][0]["sha256"]
    # The environment is captured, including library versions actually imported.
    assert manifest["environment"]["libraries"]["Bio"]
    assert manifest["environment"]["python"]["platform"]
    # Engine availability at run time is part of the record.
    engines = {e["name"]: e for e in manifest["environment"]["engines"]}
    assert set(engines) >= {"p2rank", "fpocket", "vina", "plip"}
    # Outputs are present on disk.
    assert (result.run_dir / "outputs" / "structure.json").exists()
    assert (result.run_dir / "outputs" / "preparation.json").exists()
    assert (result.run_dir / "outputs" / "prepared.pdb").exists()
    assert (result.run_dir / "outputs" / "stages.json").exists()


def test_serialised_result_carries_provenance_everywhere(offline_pipeline, structure_file):
    result = offline_pipeline.analyse(
        AnalysisRequest(input=str(structure_file), input_is_path=True, ligand_smiles="CCO")
    )
    payload = result.to_dict()
    for key in ("preparation", "classification", "covalent"):
        section = payload[key]
        assert section is not None, key
        assert "provenance" in section, key
        assert "provenance_label" in section, key
        assert "is_prediction" in section, key


def test_offline_mode_refuses_to_reach_the_network(offline_pipeline):
    from kinasepocket.core.errors import DataSourceError

    with pytest.raises(DataSourceError, match="offline mode"):
        offline_pipeline.rcsb.fetch_structure("3POZ")


def test_sequence_input_skips_structural_stages_with_a_reason(offline_pipeline):
    sequence = (
        "MKKFFDSRREQGGSGLGSGSSGGGGSTSGLGSGYIGRVFGIGRQQVTVDEVLAEGGFAIVFLVRTSNGMKCALKRMFVNNEHDL"
        "QVCKREIQIMRDLSGHKNIVGYIDSSINNVSSGDVWEVLILMDFCRGGQVVNLMNQRLQTGFTENEVLQIFCDTCEAVARLHQC"
    )
    result = offline_pipeline.analyse(AnalysisRequest(input=sequence))
    assert result.input_kind == "sequence"
    assert result.stages["parse_structure"].startswith("skipped")
    assert result.stages["motifs"] == "completed"
    codes = {c.code for c in result.caveats}
    assert "sequence_only_input" in codes


def test_api_health_reports_integrity_rules(tmp_path):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from kinasepocket.api.app import create_app

    cfg = load_config()
    cfg.cache_dir = tmp_path / "cache"
    cfg.runs_dir = tmp_path / "runs"
    cfg.cache_dir.mkdir(parents=True)
    cfg.runs_dir.mkdir(parents=True)
    client = TestClient(create_app(cfg))

    health = client.get("/api/health").json()
    assert health["status"] == "ok"
    assert "a docking score is never presented as a binding affinity" in health["integrity_rules"]

    engines = client.get("/api/engines").json()
    assert {e["name"] for e in engines} >= {"p2rank", "fpocket", "vina", "plip"}

    bad = client.post("/api/analyse", json={"input": "3POZ", "preparation_mode": "nonsense"})
    assert bad.status_code == 422
