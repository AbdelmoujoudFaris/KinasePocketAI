"""Tests for the provenance mechanism.

These are the most important tests in the project: they check that the
integrity rules are enforced by the type system rather than by convention.
"""

from __future__ import annotations

import dataclasses

import pytest

from kinasepocket.core.provenance import (
    Caveat,
    Evidence,
    Method,
    Provenance,
    Source,
    weakest,
)


def test_provenance_order_is_strongest_to_weakest():
    assert Provenance.EXPERIMENTAL < Provenance.DATABASE_ANNOTATED
    assert Provenance.DATABASE_ANNOTATED < Provenance.COMPUTATIONALLY_PREDICTED
    assert Provenance.COMPUTATIONALLY_PREDICTED < Provenance.STRUCTURALLY_INFERRED
    assert Provenance.STRUCTURALLY_INFERRED < Provenance.INSUFFICIENT_EVIDENCE


def test_predictions_are_flagged_as_predictions():
    assert Provenance.COMPUTATIONALLY_PREDICTED.is_prediction
    assert Provenance.STRUCTURALLY_INFERRED.is_prediction
    assert not Provenance.EXPERIMENTAL.is_prediction
    assert not Provenance.DATABASE_ANNOTATED.is_prediction


def test_provenance_cannot_be_upgraded():
    """A prediction must never be laundered into experimental evidence."""
    prediction = Evidence.predicted(1.23, Method("dock"))
    with pytest.raises(ValueError, match="cannot upgrade provenance"):
        prediction.degrade(Provenance.EXPERIMENTAL)


def test_provenance_can_be_degraded_with_a_reason():
    annotated = Evidence.annotated("DFG-in", Source(name="KLIFS"))
    degraded = annotated.degrade(
        Provenance.STRUCTURALLY_INFERRED, "transferred onto a predicted model"
    )
    assert degraded.provenance is Provenance.STRUCTURALLY_INFERRED
    assert any(c.code == "provenance_degraded" for c in degraded.caveats)


def test_insufficient_evidence_must_carry_no_value():
    with pytest.raises(ValueError, match="INSUFFICIENT_EVIDENCE"):
        Evidence(value="something", provenance=Provenance.INSUFFICIENT_EVIDENCE)


def test_insufficient_evidence_is_reachable_and_self_describing():
    evidence = Evidence.insufficient("KLIFS unreachable")
    assert evidence.value is None
    assert not evidence.is_known
    assert evidence.confidence is None
    assert evidence.caveats[0].message == "KLIFS unreachable"


def test_confidence_must_be_a_probability():
    with pytest.raises(ValueError, match="confidence"):
        Evidence.predicted(1.0, Method("x"), confidence=1.4)


def test_combine_takes_the_weakest_provenance():
    parts = [
        Evidence.experimental("coords", Source(name="RCSB")),
        Evidence.inferred("state", Method("geometry")),
    ]
    combined = Evidence.combine(parts, "conclusion")
    assert combined.provenance is Provenance.STRUCTURALLY_INFERRED


def test_combine_propagates_caveats_from_every_input():
    parts = [
        Evidence.experimental("a", Source(name="RCSB")).with_caveat(
            Caveat("low_resolution", "3.4 A")
        ),
        Evidence.annotated("b", Source(name="UniProt")).with_caveat(
            Caveat("unreviewed_entry", "TrEMBL")
        ),
    ]
    combined = Evidence.combine(parts, "c")
    codes = {c.code for c in combined.caveats}
    assert codes == {"low_resolution", "unreviewed_entry"}


def test_combine_with_require_all_abstains_on_missing_input():
    parts = [
        Evidence.experimental("a", Source(name="RCSB")),
        Evidence.insufficient("no KLIFS annotation"),
    ]
    combined = Evidence.combine(parts, "c", require_all=True)
    assert not combined.is_known


def test_combine_without_require_all_still_weakens():
    parts = [
        Evidence.experimental("a", Source(name="RCSB")),
        Evidence.insufficient("no KLIFS annotation"),
    ]
    combined = Evidence.combine(parts, "c")
    assert combined.provenance is Provenance.INSUFFICIENT_EVIDENCE


def test_map_does_not_call_the_function_on_insufficient_evidence():
    calls = []

    def boom(value):
        calls.append(value)
        raise AssertionError("must not be called")

    result = Evidence.insufficient("nothing").map(boom)
    assert not calls
    assert not result.is_known


def test_serialisation_always_includes_provenance():
    evidence = Evidence.predicted(
        -8.4,
        Method("vina", software_version="1.2.7", parameters={"seed": 42}),
    )
    payload = evidence.to_dict()
    assert payload["provenance"] == "COMPUTATIONALLY_PREDICTED"
    assert payload["is_prediction"] is True
    assert payload["method"]["software_version"] == "1.2.7"
    assert payload["method"]["parameters"]["seed"] == 42


def test_weakest_of_nothing_is_insufficient():
    assert weakest([]) is Provenance.INSUFFICIENT_EVIDENCE


def test_a_values_own_to_dict_is_used_when_serialising():
    """Regression: custom serialisers carry the safety notes.

    ``dataclasses.asdict`` would walk the fields and silently drop everything a
    value adds about itself - units, interpretation, and the statement that a
    docking score is not a binding affinity.  Those notes are the part the
    reader needs most, so the value's own ``to_dict`` wins.
    """

    @dataclasses.dataclass(frozen=True)
    class Measurement:
        magnitude: float

        def to_dict(self) -> dict[str, object]:
            return {
                "magnitude_a": self.magnitude,
                "interpretation": "a measured distance, not a binding affinity",
            }

    ev = Evidence.predicted(Measurement(4.2), method=Method(algorithm="demo"))
    payload = ev.to_dict()
    assert payload["value"]["magnitude_a"] == 4.2
    assert payload["value"]["interpretation"].endswith("not a binding affinity")
    assert "magnitude" not in payload["value"]


def test_a_docking_score_carries_its_interpretation_through_serialisation():
    from kinasepocket.engines.vina import DockingBox, DockingPose

    pose = DockingPose(
        mode=1,
        score_kcal_per_mol=-8.4,
        rmsd_lower_bound=0.0,
        rmsd_upper_bound=0.0,
        scoring_function="vina",
        box=DockingBox(centre=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0)),
        exhaustiveness=8,
        seed=42,
    )
    payload = Evidence.predicted(pose, method=Method(algorithm="vina")).to_dict()
    assert "not a measured binding affinity" in payload["value"]["interpretation"]
    assert not any(k == "affinity" for k in payload["value"])
