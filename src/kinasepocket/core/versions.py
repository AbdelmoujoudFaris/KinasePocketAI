"""Environment manifest capture.

Reproducibility requires knowing exactly what produced a result.  Every run
record embeds the manifest produced here: the interpreter, the platform, the
versions of the scientific libraries actually imported, and the version string
reported by each external engine that was available at run time.

Nothing in this module guesses.  A library that is not installed is recorded as
``None``; an engine that cannot be queried is recorded with its error.
"""

from __future__ import annotations

import importlib
import platform
import sys
from typing import Any

__all__ = ["library_versions", "python_manifest", "environment_manifest", "TRACKED_LIBRARIES"]

TRACKED_LIBRARIES: tuple[str, ...] = (
    "numpy",
    "scipy",
    "pandas",
    "Bio",  # Biopython
    "rdkit",
    "MDAnalysis",
    "prody",
    "freesasa",
    "prolif",
    "torch",
    "transformers",
    "fastapi",
)


def _version_of(module_name: str) -> str | None:
    try:
        mod = importlib.import_module(module_name)
    except Exception:
        return None
    for attr in ("__version__", "version", "VERSION"):
        value = getattr(mod, attr, None)
        if isinstance(value, str):
            return value
        if value is not None and not callable(value):
            return str(value)
    try:
        from importlib.metadata import version as _dist_version

        return _dist_version(module_name)
    except Exception:
        return "unknown"


def library_versions(names: tuple[str, ...] = TRACKED_LIBRARIES) -> dict[str, str | None]:
    """Version of each tracked library, or ``None`` when not installed."""
    return {name: _version_of(name) for name in names}


def python_manifest() -> dict[str, Any]:
    return {
        "python_version": sys.version.split()[0],
        "python_implementation": platform.python_implementation(),
        "executable": sys.executable,
        "platform": platform.platform(),
        "system": platform.system(),
        "machine": platform.machine(),
        "processor": platform.processor(),
    }


def environment_manifest(engine_registry: Any | None = None) -> dict[str, Any]:
    """Full manifest for a run record.

    ``engine_registry`` is optional so that this function stays usable in
    contexts where no engines are configured (unit tests, documentation builds).
    """
    manifest: dict[str, Any] = {
        "python": python_manifest(),
        "libraries": library_versions(),
    }
    if engine_registry is not None:
        manifest["engines"] = engine_registry.manifest()
    return manifest
