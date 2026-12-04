"""Tests for input detection, structure parsing and preparation."""

from __future__ import annotations

import pytest
from synthetic import kinase_like_pdb

from kinasepocket.core.errors import StructureQualityError, UnsupportedFormatError
from kinasepocket.io.formats import InputKind, detect_identifier, detect_structure_format
from kinasepocket.io.prepare import (
    PreparationMode,
    PreparationRequest,
    WaterPolicy,
    prepare_structure,
    write_pdb,
)
from kinasepocket.io.structure import parse_structure

ADVERSARIAL_PDB = """\
ATOM      1  N   MET A   1      11.104  13.207  10.000  1.00 20.00           N
ATOM      2  CA  MET A   1      12.000  14.000  10.500  1.00 20.00           C
ATOM      3  C   MET A   1      13.000  13.200  11.000  1.00 20.00           C
ATOM      4  O   MET A   1      13.500  12.200  10.500  1.00 20.00           O
ATOM      5  CB  MET A   1      11.500  15.000  11.500  1.00 20.00           C
ATOM      6  CG  MET A   1      11.000  16.000  12.500  1.00 20.00           C
ATOM      7  SD  MET A   1      10.500  17.000  13.500  1.00 20.00           S
ATOM      8  CE  MET A   1      10.000  18.000  14.500  1.00 20.00           C
ATOM      9  N  ACYS A   2      14.000  14.000  12.000  0.60 25.00           N
ATOM     10  N  BCYS A   2      14.100  14.100  12.100  0.40 25.00           N
ATOM     11  CA ACYS A   2      15.000  13.500  12.800  0.60 25.00           C
ATOM     12  CA BCYS A   2      15.100  13.600  12.900  0.40 25.00           C
ATOM     13  C   CYS A   2      16.000  14.500  13.000  1.00 25.00           C
ATOM     14  O   CYS A   2      16.500  15.000  12.000  1.00 25.00           O
ATOM     15  CB  CYS A   2      15.500  12.500  13.500  1.00 25.00           C
ATOM     16  SG  CYS A   2      16.500  11.500  14.500  1.00 25.00           S
ATOM     17  N   GLY A   2A     17.000  12.000  15.000  1.00 30.00           N
ATOM     18  CA  GLY A   2A     18.000  12.500  15.500  1.00 30.00           C
ATOM     19  C   GLY A   2A     19.000  13.000  16.000  1.00 30.00           C
ATOM     20  O   GLY A   2A     19.500  13.500  15.500  1.00 30.00           O
ATOM     21  N   CYS A  50      17.500  10.500  15.500  1.00 35.00           N
ATOM     22  CA  CYS A  50      18.000  10.000  16.000  1.00 35.00           C
ATOM     23  C   CYS A  50      19.000  10.500  16.500  1.00 35.00           C
ATOM     24  O   CYS A  50      19.500  11.000  16.000  1.00 35.00           O
ATOM     25  CB  CYS A  50      17.500   9.000  16.500  1.00 35.00           C
ATOM     26  SG  CYS A  50      16.800  11.200  15.900  1.00 35.00           S
ATOM     27  N   MSE A  51      20.000  10.000  17.000  1.00 40.00           N
ATOM     28  CA  MSE A  51      21.000  10.500  17.500  1.00 40.00           C
ATOM     29  C   MSE A  51      22.000  11.000  18.000  1.00 40.00           C
ATOM     30  O   MSE A  51      22.500  11.500  17.500  1.00 40.00           O
HETATM   31 MG    MG A 101      20.000  20.000  20.000  1.00 30.00          MG
HETATM   32  O   HOH A 201      25.000  25.000  25.000  1.00 40.00           O
HETATM   33  O   HOH A 202      21.000  20.500  20.000  1.00 40.00           O
HETATM   34  C1  STI A 301      30.000  30.000  30.000  1.00 20.00           C
HETATM   35  C2  STI A 301      30.600  30.600  30.600  1.00 20.00           C
HETATM   36  C3  STI A 301      31.200  31.200  31.200  1.00 20.00           C
HETATM   37  N1  STI A 301      31.800  31.800  31.800  1.00 20.00           N
HETATM   38  N2  STI A 301      32.400  32.400  32.400  1.00 20.00           N
HETATM   39  O1  STI A 301      33.000  33.000  33.000  1.00 20.00           O
HETATM   40  C4  STI A 301      33.600  33.600  33.600  1.00 20.00           C
HETATM   41  O   SO4 A 401      40.000  40.000  40.000  1.00 50.00           O
END
"""


# ----------------------------------------------------------- identifier detection


@pytest.mark.parametrize(
    ("text", "kind", "value"),
    [
        ("3poz", InputKind.PDB_ID, "3POZ"),
        ("1ATP", InputKind.PDB_ID, "1ATP"),
        ("P00533", InputKind.UNIPROT_ACCESSION, "P00533"),
        ("Q9Y6K9", InputKind.UNIPROT_ACCESSION, "Q9Y6K9"),
        ("AF-P00533-F1", InputKind.ALPHAFOLD_ID, "P00533"),
    ],
)
def test_identifier_detection(text, kind, value):
    assert detect_identifier(text) == (kind, value)


def test_ambiguous_input_is_refused_rather_than_guessed():
    with pytest.raises(UnsupportedFormatError):
        detect_identifier("not an identifier!")


def test_short_text_is_not_treated_as_a_sequence():
    with pytest.raises(UnsupportedFormatError):
        detect_identifier("MKWVTFISL")


def test_nucleotide_string_is_not_treated_as_protein():
    with pytest.raises(UnsupportedFormatError):
        detect_identifier("ACGTACGTACGTACGTACGTACGTACGT")


def test_structure_format_detection_prefers_content_over_filename():
    assert detect_structure_format(ADVERSARIAL_PDB, filename="wrong.cif") is InputKind.PDB_FILE
    cif = "data_TEST\nloop_\n_atom_site.group_PDB\nATOM\n"
    assert detect_structure_format(cif, filename="wrong.pdb") is InputKind.MMCIF_FILE


# ------------------------------------------------------------------- parsing


def test_parse_preserves_insertion_codes_and_author_numbering():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    labels = [r.label for r in parsed.polymer_residues]
    assert "A:GLY2A" in labels, labels
    assert "A:CYS2" in labels
    assert any(c.code == "insertion_codes" for c in parsed.caveats)


def test_parse_separates_waters_metals_cofactors_and_ligands():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    assert [r.name for r in parsed.metals] == ["MG"]
    assert len(parsed.waters) == 2
    ligands = [r.name for r in parsed.candidate_ligands]
    assert ligands == ["STI"], ligands  # SO4 is a known additive, MG a metal


def test_parse_reports_alternate_locations_and_applies_a_recorded_policy():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    assert parsed.altloc_policy == "highest_occupancy"
    assert any(c.code == "alternate_locations" for c in parsed.caveats)
    cys = parsed.chains[0].residue_by_number(2)
    # The 0.60-occupancy A conformer must win over the 0.40 B conformer.
    assert cys is not None
    assert cys.atom("CA").coord[0] == pytest.approx(15.0, abs=1e-3)


def test_parse_detects_numbering_gaps_without_filling_them():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    gaps = parsed.chains[0].numbering_gaps
    assert gaps, "a gap between residue 2A and 50 must be reported"
    assert any(c.code == "missing_residues" for c in parsed.caveats)


def test_parse_flags_modified_residues_and_keeps_their_names():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    names = [r.name for r in parsed.polymer_residues]
    assert "MSE" in names
    assert any(c.code == "modified_residues" for c in parsed.caveats)


def test_parse_detects_disulfides():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="adversarial")
    bonds = parsed.disulfides()
    assert bonds and bonds[0][2] < 2.5


def test_parse_rejects_a_structure_with_no_amino_acids():
    waters_only = (
        "HETATM    1  O   HOH A   1       1.000   1.000   1.000  1.00 20.00           O\nEND\n"
    )
    with pytest.raises(StructureQualityError):
        parse_structure(waters_only, identifier="empty")


def test_plddt_is_only_claimed_for_predicted_input():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x", source_is_predicted=False)
    assert parsed.b_factor_is_plddt is False
    assert parsed.plddt_by_residue() is None


# ---------------------------------------------------------------- preparation


def test_default_preparation_keeps_metals_and_cofactors():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    prepared, report = prepare_structure(parsed, PreparationRequest())
    assert [r.name for r in prepared.metals] == ["MG"]
    assert report.value.retained_metals == ["A:MG101"]
    assert report.value.removed_waters == 2
    # The serialised report must expose the same facts for the GUI.
    payload = report.value.to_dict()
    assert payload["metals"]["retained"] == ["A:MG101"]
    assert payload["waters"]["removed"] == 2


def test_protein_only_mode_warns_that_catalytic_components_were_removed():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    prepared, report = prepare_structure(
        parsed, PreparationRequest(mode=PreparationMode.PROTEIN_ONLY)
    )
    assert prepared.metals == []
    codes = {c.code for c in report.caveats}
    assert "catalytic_components_removed" in codes
    severities = {c.severity for c in report.caveats if c.code == "catalytic_components_removed"}
    assert severities == {"critical"}


def test_original_mode_changes_nothing_but_still_reports():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    prepared, report = prepare_structure(
        parsed, PreparationRequest(mode=PreparationMode.ORIGINAL, water_policy=WaterPolicy.KEEP_ALL)
    )
    assert len(prepared.waters) == len(parsed.waters)
    assert len(prepared.heterogroups) == len(parsed.heterogroups)
    assert report.value.protonation_method.startswith("none")


def test_docking_receptor_mode_empties_the_site_and_says_so():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    prepared, report = prepare_structure(
        parsed, PreparationRequest(mode=PreparationMode.DOCKING_RECEPTOR)
    )
    assert prepared.candidate_ligands == []
    codes = {c.code for c in report.caveats}
    assert "ligands_removed_for_docking" in codes
    assert "receptor_not_protonated" in codes


def test_keep_water_near_site_retains_only_nearby_waters():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    prepared, _report = prepare_structure(
        parsed,
        PreparationRequest(
            mode=PreparationMode.ORIGINAL,
            water_policy=WaterPolicy.KEEP_NEAR_SITE,
            reference_ligand="MG",
            water_cutoff_a=5.0,
        ),
    )
    kept = [r.label for r in prepared.waters]
    assert kept == ["A:HOH202"], kept


def test_metal_coordination_is_described_not_parameterised():
    parsed = parse_structure(ADVERSARIAL_PDB, identifier="x")
    _prepared, report = prepare_structure(parsed, PreparationRequest())
    site = report.value.metal_sites[0]
    assert site.element == "MG"
    assert site.geometry_is_assessed is False
    assert any(contact[0] == "A:HOH202" for contact in site.coordinating_atoms)


def test_written_pdb_round_trips_with_numbering_intact():
    parsed = parse_structure(kinase_like_pdb(), identifier="kin")
    text = write_pdb(parsed)
    reparsed = parse_structure(text, identifier="kin2")
    assert [r.label for r in reparsed.polymer_residues] == [
        r.label for r in parsed.polymer_residues
    ]
