"""Input format detection and identifier recognition.

The platform accepts sequences, structures and identifiers interchangeably, so
the first thing it must do is work out, without asking the user, what it has
been given - and refuse clearly when it cannot tell.  Guessing wrong here
poisons everything downstream, so detection is conservative: ambiguous input
raises :class:`UnsupportedFormatError` rather than picking the likeliest option.
"""

from __future__ import annotations

import re
from enum import Enum
from pathlib import Path

from ..core.errors import UnsupportedFormatError
from ..data.uniprot import ACCESSION_RE

__all__ = ["InputKind", "detect_identifier", "detect_structure_format", "looks_like_sequence"]

_PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_AA_LETTERS = set("ACDEFGHIKLMNPQRSTVWYBXZUO*-")


class InputKind(str, Enum):
    """What the user supplied."""

    PDB_ID = "pdb_id"
    UNIPROT_ACCESSION = "uniprot_accession"
    ALPHAFOLD_ID = "alphafold_id"
    SEQUENCE = "sequence"
    FASTA = "fasta"
    PDB_FILE = "pdb_file"
    MMCIF_FILE = "mmcif_file"
    UNKNOWN = "unknown"


def looks_like_sequence(text: str) -> bool:
    """True when ``text`` is plausibly a bare amino-acid sequence.

    Requires at least 20 residues and at least one letter that does not occur in
    nucleotide alphabets, so that DNA/RNA input is not silently treated as
    protein.
    """
    cleaned = "".join(text.split()).upper()
    if len(cleaned) < 20:
        return False
    if not set(cleaned) <= _AA_LETTERS:
        return False
    protein_only = set("EFILPQZJXBO") & set(cleaned)
    return bool(protein_only)


def detect_identifier(raw: str) -> tuple[InputKind, str]:
    """Classify a short textual identifier.

    Order matters: a 4-character PDB ID can never be a UniProt accession, and
    an AlphaFold identifier is a UniProt accession with an ``AF-`` prefix.
    """
    text = raw.strip()
    if not text:
        raise UnsupportedFormatError("empty identifier")

    upper = text.upper()

    if upper.startswith("AF-"):
        core = upper[3:].split("-")[0]
        if ACCESSION_RE.match(core):
            return InputKind.ALPHAFOLD_ID, core
        raise UnsupportedFormatError(
            f"{raw!r} looks like an AlphaFold identifier but {core!r} is not a "
            "valid UniProt accession"
        )

    if _PDB_ID_RE.match(upper):
        return InputKind.PDB_ID, upper

    if ACCESSION_RE.match(upper):
        return InputKind.UNIPROT_ACCESSION, upper

    if text.startswith(">"):
        return InputKind.FASTA, text

    if looks_like_sequence(text):
        return InputKind.SEQUENCE, "".join(text.split()).upper()

    raise UnsupportedFormatError(
        f"could not classify input {raw[:40]!r}: it is not a PDB ID, a UniProt "
        "accession, an AlphaFold identifier, a FASTA record or a protein sequence"
    )


def detect_structure_format(payload: bytes | str, *, filename: str | None = None) -> InputKind:
    """Detect whether a payload is PDB or mmCIF.

    The content is authoritative; the filename is used only to break ties,
    because mislabelled files are common in practice.
    """
    text = payload.decode("utf-8", errors="replace") if isinstance(payload, bytes) else payload
    head = "\n".join(text.splitlines()[:400])

    cif_markers = ("data_", "loop_", "_atom_site.", "_entry.id")
    pdb_markers = ("ATOM  ", "HETATM", "HEADER", "CRYST1", "MODEL ")

    cif_hits = sum(1 for m in cif_markers if m in head)
    pdb_hits = sum(1 for m in pdb_markers if m in head)

    if cif_hits and not pdb_hits:
        return InputKind.MMCIF_FILE
    if pdb_hits and not cif_hits:
        return InputKind.PDB_FILE
    if cif_hits and pdb_hits:
        # _atom_site. loops are decisive: PDB-format files never contain them.
        if "_atom_site." in head:
            return InputKind.MMCIF_FILE
        return InputKind.PDB_FILE

    if filename:
        suffix = Path(filename).suffix.lower()
        if suffix in {".cif", ".mmcif", ".bcif"}:
            return InputKind.MMCIF_FILE
        if suffix in {".pdb", ".ent", ".pdb1"}:
            return InputKind.PDB_FILE

    if text.lstrip().startswith(">") or looks_like_sequence(text.split("\n", 1)[0]):
        return InputKind.FASTA

    raise UnsupportedFormatError(
        "could not determine whether the input is PDB or mmCIF; no coordinate "
        "records or mmCIF categories were found"
    )
