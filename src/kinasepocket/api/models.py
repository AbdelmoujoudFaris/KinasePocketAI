"""Request models for the HTTP API.

These live at module scope, in their own module, for a reason that is easy to
get wrong: ``api.app`` uses ``from __future__ import annotations``, so every
annotation in it is a *string* at runtime.  FastAPI and pydantic resolve those
strings against the defining module's globals.  A request model defined inside
``create_app()`` is a function local, is therefore unresolvable, and FastAPI
silently demotes the body parameter to a query parameter - every POST then
fails with ``422 {"loc": ["query", "body"]}`` and ``app.openapi()`` raises.

Keeping the models here, imported at module scope by ``api.app``, makes the
forward reference resolvable.

pydantic is a declared dependency, but importing it here must not make
``import kinasepocket`` fail in an environment where it is missing, so
``api.app`` guards the import and reports a clear error instead.
"""

from __future__ import annotations

from pydantic import BaseModel, Field

from ..io.prepare import PreparationMode

__all__ = ["AnalyseBody"]


class AnalyseBody(BaseModel):
    """One analysis request."""

    input: str = Field(
        ...,
        description="PDB ID, UniProt accession, AlphaFold identifier, or a protein sequence",
        examples=["3POZ", "P00533"],
    )
    chain_id: str | None = Field(None, description="Chain to analyse; defaults to the longest")
    preparation_mode: str = Field(
        PreparationMode.PROTEIN_WITH_COFACTORS.value,
        description="One of: " + ", ".join(m.value for m in PreparationMode),
    )
    ligand_smiles: str | None = Field(
        None, description="Ligand SMILES, required for warhead analysis"
    )
    ligand_label: str | None = Field(
        None,
        description=(
            "Residue name or label of the ligand in the structure, e.g. 'MI1' or "
            "'A:MI11125'. Also retained through structure preparation so that "
            "contact and covalent analysis can see its coordinates."
        ),
    )
    mutations: list[str] = Field(
        default_factory=list, description="Substitutions such as T790M or A:T790M"
    )
    run_pocket_detection: bool = True
    run_selectivity: bool = False
    selectivity_comparison_pdb_ids: list[str] = Field(default_factory=list)
