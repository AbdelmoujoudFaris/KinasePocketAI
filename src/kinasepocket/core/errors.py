"""Exception hierarchy.

Failures are loud by design.  Nothing in this project may silently substitute a
default, a mock or a guess for a value it could not compute; where a value is
genuinely unavailable the correct answer is
``Evidence.insufficient(...)``, and where the *pipeline* cannot proceed the
correct answer is one of these exceptions.
"""

from __future__ import annotations

__all__ = [
    "KinasePocketError",
    "InputError",
    "UnsupportedFormatError",
    "StructureQualityError",
    "DataSourceError",
    "SchemaDriftError",
    "EngineError",
    "EngineNotAvailableError",
    "EngineExecutionError",
    "ProvenanceError",
    "ConfigurationError",
]


class KinasePocketError(Exception):
    """Base class for every error raised by this package."""


class InputError(KinasePocketError):
    """The user-supplied input cannot be used."""


class UnsupportedFormatError(InputError):
    """The input format could not be detected or is not supported."""


class StructureQualityError(InputError):
    """The structure is too damaged for the requested analysis.

    Raised only when continuing would produce a misleading result; recoverable
    quality problems become caveats instead.
    """


class DataSourceError(KinasePocketError):
    """A remote reference database could not be reached or returned an error."""


class SchemaDriftError(DataSourceError):
    """A remote API returned a payload that does not match the expected schema.

    This is deliberately fatal rather than tolerated: silently mis-parsing an
    annotation is exactly how unlabelled wrong science enters a pipeline.
    """


class EngineError(KinasePocketError):
    """An external scientific engine failed."""


class EngineNotAvailableError(EngineError):
    """The engine is not installed or not reachable in this environment.

    Callers must surface this to the user and omit the corresponding analysis.
    They must never fall back to a built-in approximation presented as the
    engine's output.
    """


class EngineExecutionError(EngineError):
    """The engine ran but failed or produced unparseable output."""

    def __init__(self, message: str, *, command: str | None = None, stderr: str | None = None):
        super().__init__(message)
        self.command = command
        self.stderr = stderr


class ProvenanceError(KinasePocketError):
    """An operation would have violated the provenance rules."""


class ConfigurationError(KinasePocketError):
    """The platform is misconfigured."""
