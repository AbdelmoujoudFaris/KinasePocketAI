"""Tests for the engine adapter layer and the run store.

The behaviour under test is the project's hardest rule: when an external engine
is missing, the platform must raise and omit that analysis.  It must never
substitute an approximation that looks like the engine's output.
"""

from __future__ import annotations

import json

import pytest

from kinasepocket.core.config import Config, EngineConfig, load_config
from kinasepocket.core.errors import EngineExecutionError, EngineNotAvailableError
from kinasepocket.core.provenance import Evidence, Method
from kinasepocket.engines.base import Engine, EngineRegistry, to_posix_path
from kinasepocket.engines.fpocket import FpocketEngine
from kinasepocket.engines.p2rank import P2RankEngine
from kinasepocket.engines.plip import PlipEngine
from kinasepocket.engines.vina import DockingBox, VinaEngine
from kinasepocket.runs.store import RunStore


@pytest.fixture()
def config(tmp_path) -> Config:
    cfg = load_config()
    cfg.cache_dir = tmp_path / "cache"
    cfg.runs_dir = tmp_path / "runs"
    cfg.cache_dir.mkdir(parents=True, exist_ok=True)
    cfg.runs_dir.mkdir(parents=True, exist_ok=True)
    return cfg


# ------------------------------------------------------------ path translation


@pytest.mark.parametrize(
    ("windows", "posix"),
    [
        (r"C:\Users\x\Desktop\KinasePocketAI\in.pdb", "/mnt/c/Users/x/Desktop/KinasePocketAI/in.pdb"),
        (r"D:/data/structure.cif", "/mnt/d/data/structure.cif"),
        ("/home/user/already/posix.pdb", "/home/user/already/posix.pdb"),
    ],
)
def test_windows_paths_are_translated_for_wsl(windows, posix):
    assert to_posix_path(windows) == posix


# --------------------------------------------------------------- availability


def test_a_disabled_engine_refuses_to_run(config):
    config.engines["p2rank"] = EngineConfig(runner="disabled")
    engine = P2RankEngine(config)
    assert engine.is_disabled
    assert not engine.is_available()
    with pytest.raises(EngineNotAvailableError, match="disabled"):
        engine.require()


def test_a_missing_executable_raises_rather_than_falling_back(config):
    config.engines["fpocket"] = EngineConfig(
        runner="native", executable="definitely-not-installed-fpocket"
    )
    engine = FpocketEngine(config)
    assert not engine.is_available()
    with pytest.raises(EngineNotAvailableError):
        engine.detect(config.runs_dir / "nothing.pdb")


def test_vina_requires_the_engine_before_docking(config):
    config.engines["vina"] = EngineConfig(runner="native", executable="definitely-not-installed-vina")
    engine = VinaEngine(config)
    with pytest.raises(EngineNotAvailableError):
        engine.dock(
            receptor_pdbqt=config.runs_dir / "r.pdbqt",
            ligand_pdbqt=config.runs_dir / "l.pdbqt",
            box=DockingBox(centre=(0, 0, 0), size=(20, 20, 20)),
        )


def test_plip_requires_the_engine_before_profiling(config):
    config.engines["plip"] = EngineConfig(runner="native", executable="definitely-not-installed-plip")
    with pytest.raises(EngineNotAvailableError):
        PlipEngine(config).profile(config.runs_dir / "x.pdb")


def test_registry_reports_only_genuinely_available_engines(config):
    for name in list(config.engines):
        config.engines[name] = EngineConfig(runner="native", executable=f"missing-{name}")
    registry = EngineRegistry(config)
    assert registry.available() == []
    manifest = {entry["name"]: entry for entry in registry.manifest()}
    assert all(entry["available"] is False for entry in manifest.values())
    # Licence and citation must travel with the manifest for attribution.
    assert manifest["fpocket"]["licence"] == "MIT"
    assert "Le Guilloux" in manifest["fpocket"]["citation"]
    assert "GPL-2.0-only" in manifest["plip"]["licence"]


def test_unknown_runner_is_a_configuration_error(config):
    config.engines["p2rank"] = EngineConfig(runner="nonsense")
    engine = P2RankEngine(config)
    with pytest.raises(EngineNotAvailableError, match="unknown runner"):
        engine._build_command(["predict"])


def test_gnina_is_disabled_by_default():
    cfg = load_config()
    assert cfg.engine("gnina").runner == "disabled"


# --------------------------------------------------- a real, locally available engine


class EchoEngine(Engine):
    """An engine backed by /bin/echo, so the adapter itself can be tested."""

    name = "p2rank"  # reuse a configured slot
    version_args = ("--version",)

    def __init__(self, config: Config) -> None:
        config.engines["p2rank"] = EngineConfig(runner="native", executable="echo")
        super().__init__(config)


def test_adapter_records_command_version_and_timing(config):
    engine = EchoEngine(config)
    assert engine.is_available()
    result = engine.run(["hello", "world"])
    assert result.ok
    assert "hello world" in result.stdout
    record = result.record()
    assert record["engine"] == "p2rank"
    assert record["returncode"] == 0
    assert record["command"][:1] == ["echo"]
    assert record["duration_s"] >= 0
    # The version must come from the engine, never from a constant.
    assert record["version"] == engine.version()


def test_adapter_builds_a_method_carrying_the_command(config):
    engine = EchoEngine(config)
    result = engine.run(["x"])
    method = result.method("test.algorithm", {"p": 1})
    assert isinstance(method, Method)
    assert method.command.startswith("echo")
    assert method.parameters == {"p": 1}


def test_failing_engine_raises_with_its_stderr(config):
    config.engines["p2rank"] = EngineConfig(runner="native", executable="sh")
    engine = P2RankEngine(config)
    with pytest.raises(EngineExecutionError) as excinfo:
        engine.run(["-c", "echo boom >&2; exit 3"])
    assert "exited with code 3" in str(excinfo.value)
    assert "boom" in (excinfo.value.stderr or "")


# -------------------------------------------------------------- docking box


def test_docking_box_encloses_the_points_with_padding():
    box = DockingBox.around([(0, 0, 0), (4, 2, 6)], padding=5.0)
    assert box.centre == (2.0, 1.0, 3.0)
    assert box.size == (14.0, 12.0, 16.0)


def test_docking_box_refuses_an_empty_point_set():
    with pytest.raises(ValueError, match="empty point set"):
        DockingBox.around([])


def test_a_docking_pose_has_no_affinity_field():
    """A docking score must never be presented as a measured affinity."""
    from kinasepocket.engines.vina import DockingPose

    pose = DockingPose(
        mode=1, score_kcal_per_mol=-9.2, rmsd_lower_bound=0.0, rmsd_upper_bound=0.0,
        scoring_function="vina", box=DockingBox(centre=(0, 0, 0), size=(20, 20, 20)),
        exhaustiveness=8, seed=42,
    )
    payload = pose.to_dict()
    assert "affinity" not in payload
    assert "kd" not in {k.lower() for k in payload}
    assert "not a measured binding affinity" in payload["interpretation"]
    assert payload["seed"] == 42


# --------------------------------------------------------------- run store


def test_run_record_is_self_describing(config):
    store = RunStore(config.runs_dir)
    record = store.create(analysis="test", request={"input": "3POZ"}, config=config)
    record.add_input_bytes("in.pdb", b"ATOM\n", description="test input")
    record.write_output("result", {"value": Evidence.predicted(1.0, Method("x"))})
    record.record_engine_call({"engine": "p2rank", "command": ["prank"], "returncode": 0})
    record.set_status("completed")

    manifest = json.loads(record.manifest_path.read_text())
    assert manifest["status"] == "completed"
    assert manifest["inputs"][0]["sha256"]
    assert manifest["environment"]["python"]["python_version"]
    assert manifest["environment"]["libraries"]["Bio"]
    assert manifest["engine_calls"][0]["engine"] == "p2rank"
    assert manifest["config"]["offline"] is False


def test_run_outputs_serialise_evidence_with_provenance(config):
    store = RunStore(config.runs_dir)
    record = store.create(analysis="test")
    record.write_output("result", {"score": Evidence.predicted(-8.1, Method("vina"))})
    payload = json.loads((record.outputs_dir / "result.json").read_text())
    assert payload["score"]["provenance"] == "COMPUTATIONALLY_PREDICTED"
    assert payload["score"]["is_prediction"] is True


def test_failed_runs_are_recorded_as_failed(config):
    store = RunStore(config.runs_dir)
    with pytest.raises(RuntimeError), store.create(analysis="test") as record:
        run_id = record.run_id
        raise RuntimeError("engine exploded")
    manifest = store.load(run_id)
    assert manifest["status"] == "failed"
    assert "engine exploded" in manifest["error"]


def test_runs_are_listed_newest_first(config):
    store = RunStore(config.runs_dir)
    first = store.create(analysis="a")
    first.set_status("completed")
    second = store.create(analysis="b")
    second.set_status("completed")
    ids = [m["run_id"] for m in store.list_runs()]
    assert ids[0] == second.run_id
