# ADR 0002 — Every external engine runs as a subprocess

**Status:** accepted · **Date:** 2026-12-03

## Context

Two unrelated constraints point the same way:

1. **Platform.** AutoDock Vina ships Linux-only wheels, GNINA has no Windows
   build, fpocket and DSSP are Linux-first. The target machine is Windows 11.
   P2Rank is the exception, being JVM-based.
2. **Licensing.** PLIP and Open Babel are GPL-2.0-only, Foldseek is GPL-3.0,
   GNINA is effectively GPL through Open Babel. GPL-2.0-only and GPL-3.0 are
   mutually incompatible if linked.

## Decision

All external engines are invoked as separate processes over files and
command-line arguments, behind a single adapter interface
(`engines/base.Engine`). No GPL-licensed engine is imported into the package.
Windows→WSL path translation lives in one function. Every invocation records its
resolved command line, the engine's self-reported version, exit code, duration
and stderr tail.

## Consequences

* The licence boundary is at the process edge, so the licensing question stays
  answerable.
* Each engine can live in its own environment, which the Windows/WSL split
  requires anyway.
* A missing engine raises `EngineNotAvailableError` and the analysis is omitted.
  There is deliberately **no** fallback that imitates an engine's output.
* Cost: file IO instead of in-process calls, and output parsing instead of a
  Python API. Acceptable: these engines are seconds-to-minutes operations.
* Open question: MDAnalysis is GPL and ProLIF imports it in-process. Adopting
  ProLIF means either accepting GPL for the platform or moving it behind a
  process boundary too (see PROJECT_STATE.md Q2).
