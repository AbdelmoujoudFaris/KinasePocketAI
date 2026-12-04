"""Tests for the scientific analysis modules.

The emphasis is on the behaviour the specification demands:

* a missing motif must not produce a pseudokinase call;
* classification must abstain rather than guess;
* conformational measurements must reproduce known geometry;
* pocket output must never present one pocket as "the" binding site;
* covalent analysis must not claim reactivity.
"""

from __future__ import annotations

import pytest
from synthetic import hollow_shell_pdb, kinase_like_pdb

from kinasepocket.analysis.classification import (
    KinaseVerdict,
    ProteinClass,
    classify_protein,
)
from kinasepocket.analysis.covalent import assess_covalent_potential, find_warheads
from kinasepocket.analysis.kinase import annotate_kinase_structure
from kinasepocket.analysis.motifs import MOTIF_ORDER, find_motifs
from kinasepocket.analysis.mutations import assess_mutation, parse_substitution
from kinasepocket.analysis.pockets import build_consensus, detect_pockets_grid
from kinasepocket.analysis.selectivity import compare_pockets
from kinasepocket.core.provenance import Evidence, Provenance, Source
from kinasepocket.data.klifs import POCKET_LENGTH, KlifsStructure, subregion_for_position
from kinasepocket.io.structure import parse_structure

# A real human kinase domain: EGFR, UniProt P00533 residues 695-1022 as
# deposited.  Used so that motif detection is tested against biology rather
# than against a pattern the test itself invented.
EGFR_KINASE_DOMAIN = (
    "GSHLQGTFEDHFLSLQRMFNNCEVVLGNLEITYVQRNYDLSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYE"
    "NSYALAVLSNYDANKTGLKELPMRNLQEILHGAVRFSNNPALCNVESIQWRDIVSSDFLSNMSMDFQNHLGSCQKCDP"
    "SCPNGSCWGAGEENCQKLTKIICAQQCSGRCRGKSPSDCCHNQCAAGCTGPRESDCLVCRKFRDEATCKDTCPPLMLY"
    "NPTTYQMDVNPEGKYSFGATCVKKCPRNYVVTDHGSCVRACGADSYEMEEDGVRKCKKCEGPCRKVCNGIGIGEFKDS"
    "LSINATNIKHFKNCTSISGDLHILPVAFRGDSFTHTPPLDPQELDILKTVKEITGFLLIQAWPENRTDLHAFENLEII"
    "RGRTKQHGQFSLAVVSLNITSLGLRSLKEISDGDVIISGNKNLCYANTINWKKLFGTSGQKTKIISNRGENSCKATGQ"
    "VCHALCSPEGCWGPEPRDCVSCRNVSRGRECVDKCNLLEGEPREFVENSECIQCHPECLPQAMNITCTGRGPDNCIQC"
    "AHYIDGPHCVKTCPAGVMGENNTLVWKYADAGHVCHLCHPNCTYGCTGPGLEGCPTNGPKIPSIATGMVGALLLLLVV"
    "ALGIGLFMRRRHIVRKRTLRRLLQERELVEPLTPSGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLWIPEGEKV"
    "KIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLN"
    "WCVQIAKGMNYLEDRRLVHRDLAARNVLVKTPQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQ"
    "SDVWSYGVTVWELMTFGSKPYDGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMA"
    "RDPQRYLVIQGDERMHLPSPTDSNFYRALMDEEDMDDVVDADEYLIPQQ"
)

# Albumin: a well-characterised non-kinase, used as a negative control.
ALBUMIN = (
    "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAKTCV"
    "ADESAENCDKSLHTLFGDKLCTVATLRETYGEMADCCAKQEPERNECFLQHKDDNPNLPRLVRPEVDVMCTAFHDNEE"
    "TFLKKYLYEIARRHPYFYAPELLFFAKRYKAAFTECCQAADKAACLLPKLDELRDEGKASSAKQRLKCASLQKFGERA"
    "FKAWAVARLSQRFPKAEFAEVSKLVTDLTKVHTECCHGDLLECADDRADLAKYICENQDSISSKLKECCEKPLLEKSH"
    "CIAEVENDEMPADLPSLAADFVESKDVCKNYAEAKDVFLGMFLYEYARRHPDYSVVLLLRLAKTYETTLEKCCAAADP"
    "HECYAKVFDEFKPLVEEPQNLIKQNCELFEQLGEYKFQNALLVRYTKKVPQVSTPTLVEVSRNLGKVGSKCCKHPEAK"
    "RMPCAEDYLSVVLNQLCVLHEKTPVSDRVTKCCTESLVNRRPCFSALEVDETYVPKEFNAETFTFHADICTLSEKERQ"
    "IKKQTALVELVKHKPKATKEQLKAVMDDFAAFVEKCCKADDKETCFAEEGKKLVAASQAALGL"
)


# ------------------------------------------------------------------- motifs


def test_motifs_found_in_a_real_kinase_domain():
    evidence = find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950))
    profile = evidence.value
    assert profile.order_is_canonical
    assert {"G-loop", "VAIK", "HRD", "DFG"} <= set(profile.found)
    assert all(profile.catalytic_residues_present.values())
    # The catalytic lysine must be found, and it must be a lysine.
    assert profile.hits["VAIK"].key_residue == "K"


def test_motif_evidence_is_never_stronger_than_inferred():
    evidence = find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950))
    assert evidence.provenance is Provenance.STRUCTURALLY_INFERRED
    assert evidence.provenance.is_prediction


def test_motifs_warn_when_scanning_a_long_sequence_without_a_domain_window():
    evidence = find_motifs(EGFR_KINASE_DOMAIN)
    assert any(c.code == "no_domain_window" for c in evidence.caveats)


def test_substituted_catalytic_aspartate_is_reported_as_impairment():
    mutated = EGFR_KINASE_DOMAIN.replace("KITDFGLAK", "KITNFGLAK")
    evidence = find_motifs(mutated, window=(676, 950))
    messages = [c.message for c in evidence.caveats if c.code == "catalytic_residue_substituted"]
    assert messages, "a substituted DFG aspartate must be reported"
    assert "magnesium-binding aspartate substituted" in messages[0]


def test_missing_motif_is_reported_as_a_search_result_not_as_absence():
    evidence = find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950))
    missing = [c for c in evidence.caveats if c.code == "motifs_not_found"]
    assert missing
    assert "does not by itself establish" in missing[0].message


def test_empty_sequence_is_insufficient_evidence():
    assert not find_motifs("").is_known


# ----------------------------------------------------------- classification


def test_classification_abstains_on_motif_evidence_alone():
    """Pattern matching alone must not be enough for a kinase verdict."""
    motifs = find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950))
    result = classify_protein(motifs=motifs)
    assert result.value.kinase_verdict is KinaseVerdict.ABSTAIN
    assert result.confidence is None
    assert any(c.code == "abstained" for c in result.caveats)


def test_classification_with_no_evidence_is_insufficient():
    assert not classify_protein().is_known


def test_curated_klifs_annotation_establishes_a_kinase():
    klifs = Evidence.annotated(
        (
            KlifsStructure(
                structure_id=1, pdb_id="3POZ", chain="A", alt_model=None,
                kinase_name="EGFR", kinase_family="EGFR", kinase_group="TK",
                species="Human", dfg="in", alpha_c="in", resolution_a=1.5,
                quality_score=8.0, pocket_sequence="K" * POCKET_LENGTH,
                ligand_code="03P", allosteric_ligand_code=None, missing_residues=0,
            ),
        ),
        Source(name="KLIFS"),
    )
    motifs = find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950))
    result = classify_protein(klifs=klifs, motifs=motifs)
    assert result.value.kinase_verdict is KinaseVerdict.KINASE_CATALYTICALLY_COMPETENT
    assert result.value.kinase_group == "TK"
    assert result.provenance is Provenance.STRUCTURALLY_INFERRED  # weakest input wins


def test_pseudokinase_requires_positive_impairment_evidence():
    klifs = Evidence.annotated(
        (
            KlifsStructure(
                structure_id=2, pdb_id="XXXX", chain="A", alt_model=None,
                kinase_name="PSEUDO", kinase_family=None, kinase_group="TKL",
                species="Human", dfg=None, alpha_c=None, resolution_a=2.0,
                quality_score=None, pocket_sequence=None, ligand_code=None,
                allosteric_ligand_code=None, missing_residues=None,
            ),
        ),
        Source(name="KLIFS"),
    )
    impaired = find_motifs(
        EGFR_KINASE_DOMAIN.replace("KITDFGLAK", "KITNFGLAK"), window=(676, 950)
    )
    result = classify_protein(klifs=klifs, motifs=impaired)
    assert result.value.kinase_verdict is KinaseVerdict.PSEUDOKINASE_LIKELY
    assert result.value.protein_class is ProteinClass.PSEUDOKINASE
    assert any(c.code == "pseudokinase_is_a_prediction" for c in result.caveats)


def test_intact_motifs_never_yield_a_pseudokinase_call():
    klifs = Evidence.annotated(
        (
            KlifsStructure(
                structure_id=3, pdb_id="3POZ", chain="A", alt_model=None,
                kinase_name="EGFR", kinase_family="EGFR", kinase_group="TK",
                species="Human", dfg="in", alpha_c="in", resolution_a=1.5,
                quality_score=None, pocket_sequence=None, ligand_code=None,
                allosteric_ligand_code=None, missing_residues=None,
            ),
        ),
        Source(name="KLIFS"),
    )
    result = classify_protein(klifs=klifs, motifs=find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950)))
    assert result.value.kinase_verdict is not KinaseVerdict.PSEUDOKINASE_LIKELY


def test_non_kinase_sequence_does_not_produce_a_kinase_verdict():
    result = classify_protein(motifs=find_motifs(ALBUMIN), sequence_length=len(ALBUMIN))
    assert result.value.kinase_verdict in (
        KinaseVerdict.ABSTAIN,
        KinaseVerdict.NOT_A_KINASE,
    )


def test_confidence_is_capped_below_certainty():
    klifs = Evidence.annotated(
        (
            KlifsStructure(
                structure_id=4, pdb_id="3POZ", chain="A", alt_model=None,
                kinase_name="EGFR", kinase_family="EGFR", kinase_group="TK",
                species="Human", dfg="in", alpha_c="in", resolution_a=1.5,
                quality_score=None, pocket_sequence=None, ligand_code=None,
                allosteric_ligand_code=None, missing_residues=None,
            ),
        ),
        Source(name="KLIFS"),
    )
    result = classify_protein(klifs=klifs, motifs=find_motifs(EGFR_KINASE_DOMAIN, window=(676, 950)))
    assert result.confidence is not None and result.confidence <= 0.95


# ------------------------------------------------------- kinase annotation


def test_conformational_measurements_reproduce_designed_geometry():
    structure = parse_structure(
        kinase_like_pdb(salt_bridge_a=3.2, dfg_d1_a=12.5, dfg_d2_a=9.0), identifier="kin"
    )
    annotation = annotate_kinase_structure(structure)
    assert annotation.is_known
    measurements = annotation.value.measurements
    assert measurements.salt_bridge_a == pytest.approx(3.2, abs=0.05)
    assert measurements.dfg_d1_a == pytest.approx(12.5, abs=0.05)
    assert measurements.dfg_d2_a == pytest.approx(9.0, abs=0.05)
    assert annotation.value.dfg_state == "in"
    assert annotation.value.alpha_c_state == "in"


def test_broken_salt_bridge_is_assigned_alpha_c_out():
    structure = parse_structure(kinase_like_pdb(salt_bridge_a=8.0), identifier="kin")
    annotation = annotate_kinase_structure(structure)
    assert annotation.value.alpha_c_state == "out"


def test_ambiguous_salt_bridge_is_not_forced_into_a_category():
    structure = parse_structure(kinase_like_pdb(salt_bridge_a=5.0), identifier="kin")
    annotation = annotate_kinase_structure(structure)
    assert annotation.value.alpha_c_state == "intermediate"


def test_dfg_out_geometry_is_recognised():
    structure = parse_structure(
        kinase_like_pdb(dfg_d1_a=8.0, dfg_d2_a=16.0), identifier="kin"
    )
    annotation = annotate_kinase_structure(structure)
    assert annotation.value.dfg_state == "out"


def test_conformation_labels_always_carry_the_provisional_caveat():
    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    annotation = annotate_kinase_structure(structure)
    assert any(c.code == "conformation_thresholds_provisional" for c in annotation.caveats)
    assert annotation.provenance is Provenance.COMPUTATIONALLY_PREDICTED


def test_annotation_is_insufficient_for_a_short_chain():
    from synthetic import write_atom

    lines = [
        write_atom(i, "CA", "ALA", "A", i, (float(i) * 3.8, 0.0, 0.0), element="C")
        for i in range(1, 30)
    ] + ["END"]
    short = parse_structure("\n".join(lines) + "\n", identifier="short")
    evidence = annotate_kinase_structure(short)
    assert not evidence.is_known
    assert evidence.caveats[0].code == "chain_too_short"


def test_klifs_disagreement_is_reported_not_resolved():
    structure = parse_structure(kinase_like_pdb(dfg_d1_a=12.5, dfg_d2_a=9.0), identifier="kin")
    klifs = Evidence.annotated(
        (
            KlifsStructure(
                structure_id=5, pdb_id="XXXX", chain="A", alt_model=None,
                kinase_name="K", kinase_family=None, kinase_group=None, species="Human",
                dfg="out", alpha_c="in", resolution_a=2.0, quality_score=None,
                pocket_sequence=None, ligand_code=None, allosteric_ligand_code=None,
                missing_residues=None,
            ),
        ),
        Source(name="KLIFS"),
    )
    annotation = annotate_kinase_structure(structure, klifs=klifs)
    codes = {c.code for c in annotation.caveats}
    assert "conformation_disagreement" in codes


# -------------------------------------------------------------- pockets


def test_internal_detector_finds_the_only_cavity_in_a_hollow_shell():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    pockets, method = detect_pockets_grid(structure)
    assert len(pockets) == 1
    centre = pockets[0].centre
    assert centre is not None
    assert all(abs(c) < 3.0 for c in centre), centre
    assert "LIGSITE" in method.parameters["reference"]


def test_internal_detector_is_always_labelled_as_internal():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    pockets, _ = detect_pockets_grid(structure)
    assert all(p.engine == "kpai-grid" for p in pockets)


def test_consensus_warns_loudly_when_only_the_internal_detector_ran():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    pockets, _ = detect_pockets_grid(structure)
    consensus = build_consensus(
        structure, pockets, engines_unavailable=["p2rank", "fpocket"]
    )
    codes = {c.code for c in consensus.caveats}
    assert "internal_detector_only" in codes
    critical = [c for c in consensus.caveats if c.code == "internal_detector_only"]
    assert critical[0].severity == "critical"
    assert consensus.value.pockets[0].consensus_level == "internal_triage_only"


def test_consensus_always_states_that_rank_is_not_relevance():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    pockets, _ = detect_pockets_grid(structure)
    consensus = build_consensus(structure, pockets)
    assert any(c.code == "ranking_is_not_relevance" for c in consensus.caveats)
    assert "not necessarily the functional binding site" in consensus.value.to_dict()[
        "interpretation_note"
    ]


def test_consensus_is_insufficient_when_no_detector_produced_anything():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    assert not build_consensus(structure, []).is_known


def test_pockets_from_different_engines_merge_on_shared_residues():
    from kinasepocket.analysis.pockets import PocketEngineResult

    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    labels = [r.label for r in structure.polymer_residues[:10]]
    p2rank = PocketEngineResult(
        engine="p2rank", engine_version="2.5.1", rank=1, score=12.0,
        score_name="p2rank_score",
        # P2Rank reports chain and number only; matching must still work.
        residue_labels=tuple(
            f"{x.split(':')[0]}:???{x.split(':')[1][3:]}" for x in labels
        ),
        centre=(0.0, 0.0, 0.0), descriptors={},
    )
    fpocket = PocketEngineResult(
        engine="fpocket", engine_version="4.1", rank=1, score=0.8,
        score_name="fpocket_score", residue_labels=tuple(labels[:8]),
        centre=(0.5, 0.0, 0.0), descriptors={"volume_a3": 400.0},
    )
    consensus = build_consensus(structure, [p2rank, fpocket])
    assert len(consensus.value.pockets) == 1
    pocket = consensus.value.pockets[0]
    assert pocket.consensus_level == "multi_engine"
    assert set(pocket.engines) == {"p2rank", "fpocket"}
    # The named label must win over the nameless one.
    assert any("???" not in label for label in pocket.residue_labels)


def test_descriptors_are_inspectable_and_claim_no_druggability_score():
    structure = parse_structure(hollow_shell_pdb(), identifier="shell")
    pockets, _ = detect_pockets_grid(structure)
    consensus = build_consensus(structure, pockets)
    descriptors = consensus.value.pockets[0].descriptors
    # Compositional descriptors are present and documented...
    assert "mean_kd_hydropathy" in descriptors
    assert descriptors["descriptor_notes"]["hydropathy_scale"].startswith("Kyte")
    # ...and the platform states that they are not a druggability prediction.
    assert "not a druggability prediction" in descriptors["descriptor_notes"]["caveat"]
    # No key anywhere claims to be a druggability score of our own making.
    assert not any(
        key.startswith("druggability") for key in descriptors
    ), sorted(descriptors)


# --------------------------------------------------------------- covalent


def test_warhead_detection_finds_an_acrylamide():
    evidence = find_warheads("C=CC(=O)Nc1ccccc1")
    names = {w.name for w in evidence.value}
    assert "acrylamide" in names
    assert any(c.code == "warhead_is_substructure_only" for c in evidence.caveats)


def test_no_warhead_match_is_not_proof_of_non_covalence():
    evidence = find_warheads("CCO")
    assert evidence.value == ()
    message = [c.message for c in evidence.caveats if c.code == "no_warhead_matched"][0]
    assert "not proof" in message


def test_unparseable_smiles_is_insufficient_evidence():
    assert not find_warheads("not a molecule((").is_known


def test_covalent_assessment_never_claims_reactivity():
    structure = parse_structure(kinase_like_pdb(include_ligand=True), identifier="kin")
    assessment = assess_covalent_potential(
        structure, ligand_smiles="C=CC(=O)Nc1ccccc1"
    )
    payload = assessment.value.to_dict()
    assert "does not perform covalent docking" in payload["scope_note"]
    assert any(c.code == "no_covalent_docking" for c in assessment.caveats)


# -------------------------------------------------------------- mutations


@pytest.mark.parametrize(
    ("text", "expected"),
    [("T790M", ("THR", 790, "MET")), ("Thr790Met", ("THR", 790, "MET"))],
)
def test_substitution_parsing(text, expected):
    sub = parse_substitution(text)
    assert (sub.wild_type, sub.position, sub.mutant) == expected


def test_substitution_parsing_with_chain():
    sub = parse_substitution("A:L858R")
    assert sub.chain_id == "A" and sub.position == 858


def test_unparseable_substitution_raises():
    with pytest.raises(ValueError, match="could not parse"):
        parse_substitution("not a mutation")


def test_mutation_assessment_reports_a_wild_type_mismatch():
    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    # Position 705 in the fixture is an alanine, not a threonine.
    result = assess_mutation(structure, "T705M")
    codes = {c.code for c in result.caveats}
    assert "wild_type_mismatch" in codes
    assert result.value.wild_type_matches_structure is False


def test_mutation_assessment_never_predicts_affinity():
    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    result = assess_mutation(structure, "A705M")
    assert any(c.code == "no_affinity_prediction" for c in result.caveats)
    assert result.provenance is Provenance.STRUCTURALLY_INFERRED


def test_mutation_outside_the_model_is_flagged_critically():
    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    result = assess_mutation(structure, "T9999M")
    critical = [c for c in result.caveats if c.code == "position_not_in_model"]
    assert critical and critical[0].severity == "critical"


def test_volume_change_direction_is_computed_from_the_table():
    structure = parse_structure(kinase_like_pdb(), identifier="kin")
    bigger = assess_mutation(structure, "A705W").value.property_changes
    smaller = assess_mutation(structure, "A705G").value.property_changes
    assert bigger["volume_direction"] == "larger"
    assert smaller["volume_direction"] == "smaller"


# ------------------------------------------------------------ selectivity


def test_pocket_comparison_counts_identity_and_critical_divergence():
    query = "A" * POCKET_LENGTH
    other_seq = list("A" * POCKET_LENGTH)
    other_seq[44] = "W"  # position 45: the gatekeeper
    other = KlifsStructure(
        structure_id=9, pdb_id="XXXX", chain="A", alt_model=None,
        kinase_name="OTHER", kinase_family="F", kinase_group="TK", species="Human",
        dfg="in", alpha_c="in", resolution_a=2.0, quality_score=None,
        pocket_sequence="".join(other_seq), ligand_code=None,
        allosteric_ligand_code=None, missing_residues=None,
    )
    comparison = compare_pockets(query, other)
    assert comparison is not None
    assert comparison.comparable_positions == POCKET_LENGTH
    assert comparison.identical_positions == POCKET_LENGTH - 1
    assert len(comparison.critical_divergences) == 1
    assert comparison.critical_divergences[0]["role"] == "gatekeeper"
    assert comparison.similarity_label == "differs at selectivity-critical positions"


def test_missing_pocket_positions_are_excluded_not_counted_as_differences():
    query = "A" * POCKET_LENGTH
    other = KlifsStructure(
        structure_id=10, pdb_id="XXXX", chain="A", alt_model=None,
        kinase_name="OTHER", kinase_family=None, kinase_group=None, species="Human",
        dfg=None, alpha_c=None, resolution_a=None, quality_score=None,
        pocket_sequence="-" * 10 + "A" * (POCKET_LENGTH - 10), ligand_code=None,
        allosteric_ligand_code=None, missing_residues=10,
    )
    comparison = compare_pockets(query, other)
    assert comparison.comparable_positions == POCKET_LENGTH - 10
    assert comparison.divergent_positions == 0


def test_klifs_subregion_lookup_covers_the_pocket():
    assert subregion_for_position(45) == "GK"
    assert subregion_for_position(82) == "DFG"
    assert subregion_for_position(0) is None
    assert subregion_for_position(POCKET_LENGTH + 1) is None
    assert all(subregion_for_position(p) for p in range(1, POCKET_LENGTH + 1))


def test_motif_order_constant_matches_the_biology():
    assert MOTIF_ORDER == ("G-loop", "VAIK", "HRD", "DFG", "APE")


def test_classification_with_only_zero_weight_context_is_insufficient():
    """Regression: a value must never ride on INSUFFICIENT_EVIDENCE.

    A sequence that matches no motif still produces context items ("this
    catalytic residue was not matched"), and those carry no weight.  The
    aggregate provenance is therefore INSUFFICIENT_EVIDENCE, and attaching a
    Classification object to it used to raise inside Evidence and abort the
    whole run.
    """
    motifs = find_motifs("A" * 300)
    result = classify_protein(motifs=motifs, sequence_length=300)
    assert result.provenance is Provenance.INSUFFICIENT_EVIDENCE
    assert result.value is None
    assert not result.is_known
    assert result.caveats[0].code == "no_classification_evidence"
