"""Runtime configuration.

Everything that depends on the host environment lives here, so that the
Windows / WSL2 split is configured in one place instead of being spread through
the engine adapters.

Configuration is read from, in increasing precedence:

1. built-in defaults,
2. ``kinasepocket.toml`` in the project root (or ``$KPAI_CONFIG``),
3. environment variables prefixed ``KPAI_``.
"""

from __future__ import annotations

import dataclasses
import os
import sys
import tomllib
from pathlib import Path
from typing import Any

from .errors import ConfigurationError

__all__ = ["Config", "EngineConfig", "load_config", "project_root"]


def project_root() -> Path:
    """Repository root, derived from this file's location."""
    return Path(__file__).resolve().parents[3]


@dataclasses.dataclass(slots=True)
class EngineConfig:
    """How to invoke one external engine.

    ``runner`` is the mechanism, not the tool:

    * ``native``  - run the executable directly on this OS
    * ``wsl``     - run inside a WSL2 distribution (Windows hosts)
    * ``docker``  - run inside a container image
    * ``disabled``- never attempt to run this engine
    """

    runner: str = "native"
    executable: str | None = None
    distro: str | None = None
    image: str | None = None
    extra_args: tuple[str, ...] = ()
    timeout_s: int = 1800

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


_DEFAULT_ENGINES: dict[str, dict[str, Any]] = {
    # P2Rank runs on the JVM and is therefore the one engine that works
    # natively on Windows without WSL2.
    "p2rank": {"runner": "native", "executable": "prank"},
    # fpocket, DSSP and Open Babel are Linux-first; on Windows they are reached
    # through WSL2.  See PROJECT_ENVIRONMENT_AUDIT.md section 3.
    "fpocket": {"runner": "wsl" if sys.platform == "win32" else "native", "executable": "fpocket"},
    "dssp": {"runner": "wsl" if sys.platform == "win32" else "native", "executable": "mkdssp"},
    "obabel": {"runner": "wsl" if sys.platform == "win32" else "native", "executable": "obabel"},
    # AutoDock Vina ships Linux-only wheels/binaries.
    "vina": {"runner": "wsl" if sys.platform == "win32" else "native", "executable": "vina"},
    # PLIP is GPL-2.0-only and depends on Open Babel: always a subprocess.
    "plip": {"runner": "wsl" if sys.platform == "win32" else "native", "executable": "plip"},
    # GNINA requires CUDA >= 12 and has no Windows build; disabled until the
    # GPU add-on phase.
    "gnina": {"runner": "disabled", "image": "gnina/gnina:latest"},
}


@dataclasses.dataclass(slots=True)
class Config:
    """Resolved platform configuration."""

    cache_dir: Path
    runs_dir: Path
    offline: bool = False
    """When true, no network call is attempted; cached data is used and labelled
    with its age, and anything uncached becomes insufficient evidence."""
    request_timeout_s: float = 30.0
    user_agent: str = "KinasePocketAI/0.1 (research platform)"
    """Deliberately generic: no user identity is ever sent to a public API."""
    engines: dict[str, EngineConfig] = dataclasses.field(default_factory=dict)
    wsl_distro: str | None = None
    min_plddt: float = 70.0
    """Regions below this pLDDT are reported as unreliable rather than scored."""

    def engine(self, name: str) -> EngineConfig:
        try:
            return self.engines[name]
        except KeyError:
            raise ConfigurationError(f"no configuration for engine {name!r}") from None

    def to_dict(self) -> dict[str, Any]:
        return {
            "cache_dir": str(self.cache_dir),
            "runs_dir": str(self.runs_dir),
            "offline": self.offline,
            "request_timeout_s": self.request_timeout_s,
            "user_agent": self.user_agent,
            "wsl_distro": self.wsl_distro,
            "min_plddt": self.min_plddt,
            "engines": {k: v.to_dict() for k, v in self.engines.items()},
        }


def _default_base() -> Path:
    env = os.environ.get("KPAI_HOME")
    if env:
        return Path(env)
    if sys.platform == "win32":
        root = os.environ.get("LOCALAPPDATA") or str(Path.home())
        return Path(root) / "KinasePocketAI"
    return Path.home() / ".kinasepocket"


def load_config(path: str | Path | None = None) -> Config:
    """Build a :class:`Config` from defaults, file and environment."""
    data: dict[str, Any] = {}
    candidate = Path(path) if path else None
    if candidate is None:
        env_path = os.environ.get("KPAI_CONFIG")
        if env_path:
            candidate = Path(env_path)
        else:
            default = project_root() / "kinasepocket.toml"
            candidate = default if default.exists() else None
    if candidate is not None:
        if not candidate.exists():
            raise ConfigurationError(f"config file not found: {candidate}")
        with candidate.open("rb") as fh:
            data = tomllib.load(fh)

    base = _default_base()
    cache_dir = Path(data.get("cache_dir") or os.environ.get("KPAI_CACHE_DIR") or base / "cache")
    runs_dir = Path(data.get("runs_dir") or os.environ.get("KPAI_RUNS_DIR") or base / "runs")

    engines: dict[str, EngineConfig] = {}
    file_engines = data.get("engines") or {}
    for name, defaults in _DEFAULT_ENGINES.items():
        merged = dict(defaults)
        merged.update(file_engines.get(name) or {})
        runner_env = os.environ.get(f"KPAI_ENGINE_{name.upper()}_RUNNER")
        if runner_env:
            merged["runner"] = runner_env
        exe_env = os.environ.get(f"KPAI_ENGINE_{name.upper()}_EXE")
        if exe_env:
            merged["executable"] = exe_env
        if merged.get("runner") not in {"native", "wsl", "docker", "disabled"}:
            raise ConfigurationError(
                f"engine {name!r}: unknown runner {merged.get('runner')!r}"
            )
        merged["extra_args"] = tuple(merged.get("extra_args") or ())
        engines[name] = EngineConfig(**merged)

    offline = _as_bool(os.environ.get("KPAI_OFFLINE"), data.get("offline", False))

    cfg = Config(
        cache_dir=cache_dir,
        runs_dir=runs_dir,
        offline=offline,
        request_timeout_s=float(data.get("request_timeout_s", 30.0)),
        engines=engines,
        wsl_distro=data.get("wsl_distro") or os.environ.get("KPAI_WSL_DISTRO"),
        min_plddt=float(data.get("min_plddt", 70.0)),
    )
    cfg.cache_dir.mkdir(parents=True, exist_ok=True)
    cfg.runs_dir.mkdir(parents=True, exist_ok=True)
    return cfg


def _as_bool(raw: str | None, default: bool) -> bool:
    if raw is None:
        return bool(default)
    return raw.strip().lower() in {"1", "true", "yes", "on"}
