"""Engine adapter layer: the only place that runs external software.

Architecture decision A1 (see PROJECT_STATE.md): every external scientific
engine is invoked as a **subprocess** behind this interface.  Two independent
reasons:

1. **Platform reality.**  Most of the field's engines have no native Windows
   build, so on Windows they run inside WSL2 or a container.  Keeping that
   knowledge here means the analysis modules never contain an ``if
   sys.platform`` branch.
2. **Licensing.**  PLIP and Open Babel are GPL-2.0-only, Foldseek is GPL-3.0,
   and GNINA is effectively GPL through Open Babel.  Invoking them as separate
   processes over files and command-line arguments keeps the licence boundary at
   the process edge.

Two rules this layer enforces:

* **No engine output is ever simulated.**  If an engine is missing, the adapter
  raises :class:`EngineNotAvailableError` and the caller must omit that
  analysis.  There is no fallback that pretends to be the engine.
* **Every invocation is recorded** - resolved command line, engine version
  string, exit code, duration, and the stderr tail - so that a run can be
  replayed and audited.
"""

from __future__ import annotations

import contextlib
import dataclasses
import os
import re
import shutil
import subprocess
import tempfile
import time
from collections.abc import Iterator, Sequence
from pathlib import Path, PurePosixPath
from typing import Any

from ..core.config import Config, EngineConfig
from ..core.errors import EngineExecutionError, EngineNotAvailableError
from ..core.provenance import Method, utc_now

__all__ = [
    "EngineResult",
    "Engine",
    "EngineRegistry",
    "remove_scratch_tree",
    "scratch_directory",
    "to_posix_path",
]


# POSIX shells use 127 for "command not found" and 126 for "found but not
# executable"; cmd.exe uses 9009. A version probe that comes back with one of
# these did not reach the engine.
_COMMAND_NOT_FOUND_CODES = frozenset({126, 127, 9009})

_COMMAND_NOT_FOUND_PATTERNS = (
    "command not found",
    "no such file or directory",
    "is not recognized as an internal or external command",
    "not found in the distribution",
)


def _looks_like_command_not_found(text: str) -> bool:
    """Whether a version probe's output is a shell error rather than a version."""
    lowered = text.lower()
    return any(pattern in lowered for pattern in _COMMAND_NOT_FOUND_PATTERNS)


def remove_scratch_tree(path: Path | str, *, attempts: int = 5) -> bool:
    """Delete a scratch directory, tolerating a host that still holds it.

    A WSL engine writes its output through ``/mnt/c``, and Windows can report
    those files as locked (``WinError 32``) or undeletable (``WinError 5``) for
    a short while after the process exits. Letting that abort the call would
    throw away a *successful* analysis because its scratch copy outlived it, so
    removal is retried briefly and then given up on.

    Returns whether the directory is gone.
    """
    target = Path(path)
    for attempt in range(attempts):
        if not target.exists():
            return True
        try:
            shutil.rmtree(target)
            return True
        except OSError:
            if attempt == attempts - 1:
                break
            time.sleep(0.2 * (attempt + 1))
    shutil.rmtree(target, ignore_errors=True)
    return not target.exists()


@contextlib.contextmanager
def scratch_directory(prefix: str) -> Iterator[Path]:
    """A temporary directory whose cleanup cannot fail the work done inside it."""
    path = Path(tempfile.mkdtemp(prefix=prefix))
    try:
        yield path
    finally:
        remove_scratch_tree(path)


def to_posix_path(path: Path | str) -> str:
    """Translate a Windows path to its WSL ``/mnt/<drive>/...`` equivalent.

    Paths that are already POSIX are returned unchanged, so this is safe to call
    on any platform.
    """
    text = str(path)
    match = re.match(r"^([A-Za-z]):[\\/](.*)$", text)
    if not match:
        return text.replace("\\", "/")
    drive, rest = match.groups()
    return str(PurePosixPath("/mnt") / drive.lower() / rest.replace("\\", "/"))


@dataclasses.dataclass(slots=True)
class EngineResult:
    """The outcome of one engine invocation."""

    engine: str
    command: list[str]
    returncode: int
    stdout: str
    stderr: str
    duration_s: float
    started_at: str
    version: str | None
    work_dir: Path | None = None

    @property
    def ok(self) -> bool:
        return self.returncode == 0

    def record(self) -> dict[str, Any]:
        """Audit record for the run manifest."""
        return {
            "engine": self.engine,
            "command": self.command,
            "returncode": self.returncode,
            "duration_s": round(self.duration_s, 3),
            "started_at": self.started_at,
            "version": self.version,
            "work_dir": str(self.work_dir) if self.work_dir else None,
            "stderr_tail": self.stderr[-2000:] if self.stderr else "",
        }

    def method(self, algorithm: str, parameters: dict[str, Any] | None = None) -> Method:
        return Method(
            algorithm=algorithm,
            software_version=self.version,
            parameters=parameters or {},
            command=" ".join(self.command),
        )


class Engine:
    """Base class for one external engine."""

    name: str = "engine"
    version_args: tuple[str, ...] = ("--version",)
    version_pattern: str | None = None
    citation: str | None = None
    licence: str | None = None

    def __init__(self, config: Config) -> None:
        self.config = config
        self.engine_config: EngineConfig = config.engine(self.name)
        self._version: str | None = None
        self._version_checked = False

    # ------------------------------------------------------------- availability

    @property
    def runner(self) -> str:
        return self.engine_config.runner

    @property
    def is_disabled(self) -> bool:
        return self.runner == "disabled"

    def is_available(self) -> bool:
        """Whether the engine can actually be run right now."""
        if self.is_disabled:
            return False
        try:
            return self.version() is not None
        except EngineNotAvailableError:
            return False

    def version(self) -> str | None:
        """Version string reported by the engine itself.

        Never hard-coded: an unreported version is recorded as ``"unknown"`` so
        that the run manifest shows the engine ran but could not be identified.
        """
        if self._version_checked:
            return self._version
        self._version_checked = True
        if self.is_disabled:
            self._version = None
            return None
        try:
            result = self._run_raw(list(self.version_args), timeout=60, check=False)
        except EngineNotAvailableError:
            self._version = None
            return None
        # A launcher that exists is not the engine. `wsl.exe -- fpocket` is on
        # PATH whether or not fpocket is installed in the distro, and a missing
        # command there comes back as exit 127 with
        # "/bin/bash: line 1: fpocket: command not found" on stderr. Taking that
        # text as a version reports an absent engine as installed, and the
        # failure then surfaces much later as an execution error mid-analysis.
        if result.returncode in _COMMAND_NOT_FOUND_CODES and not result.stdout.strip():
            self._version = None
            return None
        text = f"{result.stdout}\n{result.stderr}".strip()
        if _looks_like_command_not_found(text):
            self._version = None
            return None
        if not text:
            self._version = "unknown"
            return self._version
        if self.version_pattern:
            match = re.search(self.version_pattern, text)
            if match:
                self._version = match.group(0).strip()
                return self._version
        self._version = text.splitlines()[0].strip()[:200]
        return self._version

    def require(self) -> None:
        """Raise unless the engine is usable."""
        if self.is_disabled:
            raise EngineNotAvailableError(
                f"engine {self.name!r} is disabled in configuration; enable it and "
                "install the tool to use this analysis"
            )
        if not self.is_available():
            raise EngineNotAvailableError(
                f"engine {self.name!r} is not available via runner "
                f"{self.runner!r} (executable {self.engine_config.executable!r}). "
                "Install it or adjust the configuration; this analysis cannot be "
                "performed without it."
            )

    # ----------------------------------------------------------------- running

    def run(
        self,
        args: Sequence[str],
        *,
        cwd: Path | None = None,
        timeout: int | None = None,
        check: bool = True,
        paths_to_translate: Sequence[int] = (),
    ) -> EngineResult:
        """Run the engine, returning a fully recorded result.

        ``paths_to_translate`` lists indices in ``args`` holding filesystem paths
        that must be rewritten for the runner (Windows -> WSL).
        """
        self.require()
        argv = list(args)
        if self.runner == "wsl":
            for index in paths_to_translate:
                if 0 <= index < len(argv):
                    argv[index] = to_posix_path(argv[index])
        return self._run_raw(argv, cwd=cwd, timeout=timeout, check=check)

    def _build_command(self, args: Sequence[str]) -> list[str]:
        exe = self.engine_config.executable or self.name
        extra = list(self.engine_config.extra_args)
        if self.runner == "native":
            return [exe, *extra, *args]
        if self.runner == "wsl":
            distro = self.engine_config.distro or self.config.wsl_distro
            prefix = ["wsl.exe"]
            if distro:
                prefix += ["-d", distro]
            return [*prefix, "--", exe, *extra, *args]
        if self.runner == "docker":
            image = self.engine_config.image
            if not image:
                raise EngineNotAvailableError(
                    f"engine {self.name!r} uses the docker runner but no image is configured"
                )
            return ["docker", "run", "--rm", image, *extra, *args]
        raise EngineNotAvailableError(f"unknown runner {self.runner!r} for {self.name!r}")

    def _run_raw(
        self,
        args: Sequence[str],
        *,
        cwd: Path | None = None,
        timeout: int | None = None,
        check: bool = True,
    ) -> EngineResult:
        command = self._build_command(args)
        launcher = command[0]
        if shutil.which(launcher) is None and not Path(launcher).exists():
            raise EngineNotAvailableError(
                f"{launcher!r} was not found on PATH (engine {self.name!r}, runner {self.runner!r})"
            )
        started = utc_now()
        clock = time.perf_counter()
        try:
            completed = subprocess.run(  # noqa: S603 - command is built from config, not user input
                command,
                cwd=str(cwd) if cwd else None,
                capture_output=True,
                text=True,
                timeout=timeout or self.engine_config.timeout_s,
                env={**os.environ},
                check=False,
            )
        except FileNotFoundError as exc:
            raise EngineNotAvailableError(
                f"could not launch {self.name!r}: {exc}"
            ) from exc
        except subprocess.TimeoutExpired as exc:
            raise EngineExecutionError(
                f"{self.name} timed out after {exc.timeout}s",
                command=" ".join(command),
                stderr=(exc.stderr or b"").decode("utf-8", "replace")
                if isinstance(exc.stderr, bytes)
                else (exc.stderr or ""),
            ) from exc

        result = EngineResult(
            engine=self.name,
            command=command,
            returncode=completed.returncode,
            stdout=completed.stdout or "",
            stderr=completed.stderr or "",
            duration_s=time.perf_counter() - clock,
            started_at=started,
            version=self._version if self._version_checked else None,
            work_dir=cwd,
        )
        if check and not result.ok:
            raise EngineExecutionError(
                f"{self.name} exited with code {result.returncode}",
                command=" ".join(command),
                stderr=result.stderr[-4000:],
            )
        return result

    # ---------------------------------------------------------------- manifest

    def manifest(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "runner": self.runner,
            "executable": self.engine_config.executable,
            "available": self.is_available(),
            "version": self._version,
            "licence": self.licence,
            "citation": self.citation,
        }


class EngineRegistry:
    """Holds the configured engines and reports which are usable."""

    def __init__(self, config: Config, engines: Sequence[Engine] | None = None) -> None:
        self.config = config
        if engines is None:
            engines = _default_engines(config)
        self._engines = {e.name: e for e in engines}

    def __getitem__(self, name: str) -> Engine:
        try:
            return self._engines[name]
        except KeyError:
            raise EngineNotAvailableError(f"engine {name!r} is not registered") from None

    def get(self, name: str) -> Engine | None:
        return self._engines.get(name)

    def available(self) -> list[str]:
        return sorted(name for name, engine in self._engines.items() if engine.is_available())

    def manifest(self) -> list[dict[str, Any]]:
        return [engine.manifest() for engine in self._engines.values()]


def _default_engines(config: Config) -> list[Engine]:
    """Instantiate the engines the platform knows about.

    Imported lazily to keep this module free of circular imports.
    """
    from .fpocket import FpocketEngine
    from .p2rank import P2RankEngine
    from .plip import PlipEngine
    from .vina import VinaEngine

    out: list[Engine] = []
    for cls in (P2RankEngine, FpocketEngine, VinaEngine, PlipEngine):
        try:
            out.append(cls(config))
        except Exception:  # noqa: BLE001 - a misconfigured engine must not break startup
            continue
    return out
