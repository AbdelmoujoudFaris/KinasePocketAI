"""FastAPI application.

The API is a thin layer over :class:`kinasepocket.analysis.pipeline.Pipeline`.
It adds no science of its own, and it deliberately exposes the *full* evidence
record for every value rather than a flattened "answer" payload: the GUI renders
provenance next to every number, which it can only do if the API carries it.

Endpoints:

``GET  /api/health``            platform, engine and network status
``GET  /api/engines``           which engines are installed, with versions
``POST /api/analyse``           run the pipeline on one input
``GET  /api/runs``              list past runs
``GET  /api/runs/{run_id}``     one run's manifest
``GET  /api/runs/{run_id}/outputs/{name}``  one output document
``GET  /``                      the browser GUI
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..analysis.pipeline import AnalysisRequest, Pipeline
from ..core.config import load_config
from ..core.errors import InputError, KinasePocketError
from ..core.versions import environment_manifest
from ..io.prepare import PreparationMode

try:  # pydantic is a declared dependency; absence must not break `import kinasepocket`
    from .models import AnalyseBody
except ImportError:  # pragma: no cover - exercised only without pydantic
    AnalyseBody = None  # type: ignore[assignment]

__all__ = ["create_app"]


def create_app(config: Any | None = None) -> Any:
    try:
        from fastapi import FastAPI, HTTPException
        from fastapi.responses import FileResponse, JSONResponse
    except ImportError as exc:  # pragma: no cover - declared dependency
        raise RuntimeError(
            "FastAPI and pydantic are required to serve the API"
        ) from exc
    if AnalyseBody is None:  # pragma: no cover - declared dependency
        raise RuntimeError("pydantic is required to serve the API")

    cfg = config or load_config()
    pipeline = Pipeline(cfg)

    app = FastAPI(
        title="KinasePocket AI",
        description=(
            "Universal protein structural intelligence and kinase drug-discovery "
            "platform. Every scientific value returned by this API carries its "
            "provenance: experimentally observed, database annotated, "
            "computationally predicted, structurally inferred, or insufficient "
            "evidence. Docking scores are not binding affinities."
        ),
        version="0.1.0",
    )


    @app.get("/api/health")
    def health() -> dict[str, Any]:
        return {
            "status": "ok",
            "version": "0.1.0",
            "offline_mode": cfg.offline,
            "cache_dir": str(cfg.cache_dir),
            "runs_dir": str(cfg.runs_dir),
            "engines_available": pipeline.engines.available(),
            "environment": environment_manifest(pipeline.engines),
            "integrity_rules": [
                "no value is emitted that was not computed",
                "every scientific value carries provenance",
                "a prediction is never presented as experimental evidence",
                "a docking score is never presented as a binding affinity",
                "insufficient evidence is always a reachable answer",
            ],
        }

    @app.get("/api/engines")
    def engines() -> list[dict[str, Any]]:
        return pipeline.engines.manifest()

    @app.post("/api/analyse")
    def analyse(body: AnalyseBody) -> Any:
        try:
            mode = PreparationMode(body.preparation_mode)
        except ValueError:
            raise HTTPException(
                status_code=422,
                detail=f"unknown preparation mode {body.preparation_mode!r}",
            ) from None
        request = AnalysisRequest(
            input=body.input,
            chain_id=body.chain_id,
            preparation_mode=mode,
            ligand_smiles=body.ligand_smiles,
            ligand_label=body.ligand_label,
            mutations=tuple(body.mutations),
            run_pocket_detection=body.run_pocket_detection,
            run_selectivity=body.run_selectivity,
            selectivity_comparison_pdb_ids=tuple(body.selectivity_comparison_pdb_ids),
        )
        try:
            result = pipeline.analyse(request)
        except InputError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        except KinasePocketError as exc:
            # A scientific-pipeline failure is a 502-class condition, not a
            # silent empty result.
            raise HTTPException(status_code=502, detail=str(exc)) from exc
        return JSONResponse(result.to_dict())

    @app.get("/api/runs")
    def list_runs() -> list[dict[str, Any]]:
        return [
            {
                "run_id": m.get("run_id"),
                "analysis": m.get("analysis"),
                "status": m.get("status"),
                "started_at": m.get("started_at"),
                "finished_at": m.get("finished_at"),
                "request": m.get("request"),
            }
            for m in pipeline.runs.list_runs()
        ]

    @app.get("/api/runs/{run_id}")
    def get_run(run_id: str) -> dict[str, Any]:
        try:
            return pipeline.runs.load(run_id)
        except OSError:
            raise HTTPException(status_code=404, detail=f"run {run_id} not found") from None

    @app.get("/api/runs/{run_id}/outputs/{name}")
    def get_output(run_id: str, name: str) -> Any:
        for stem, payload in pipeline.runs.iter_outputs(run_id):
            if stem == name:
                return payload
        raise HTTPException(status_code=404, detail=f"output {name!r} not found in {run_id}")

    @app.get("/api/runs/{run_id}/structure")
    def get_prepared_structure(run_id: str) -> Any:
        path = pipeline.runs.runs_dir / run_id / "outputs" / "prepared.pdb"
        if not path.exists():
            raise HTTPException(status_code=404, detail="no prepared structure for this run")
        return FileResponse(path, media_type="chemical/x-pdb")

    web_dir = Path(__file__).resolve().parents[3] / "web"
    index = web_dir / "index.html"
    if index.exists():
        @app.get("/")
        def gui() -> Any:
            return FileResponse(index, media_type="text/html")

    return app


def main() -> None:  # pragma: no cover - entry point
    import uvicorn

    uvicorn.run(create_app(), host="127.0.0.1", port=8010)


if __name__ == "__main__":  # pragma: no cover
    main()
