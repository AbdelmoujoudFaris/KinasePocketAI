"""Synthetic structure fixtures.

The platform's unit tests must not depend on network access or on licensed
reference data, so geometry-dependent behaviour is tested against structures
built here with known, exact properties:

* :func:`hollow_shell_pdb` has one interior cavity of known radius, so a cavity
  detector either finds it or does not - there is nothing to interpret.
* :func:`kinase_like_pdb` places the catalytic elements of a kinase at chosen
  coordinates, so conformational-state assignment can be tested against
  distances that were set deliberately.

These fixtures live under ``tests/`` and are unreachable from the application
at runtime, which is the project's rule about mock data.
"""

from __future__ import annotations

import math

__all__ = ["hollow_shell_pdb", "kinase_like_pdb", "write_atom"]


def write_atom(
    serial: int,
    name: str,
    resname: str,
    chain: str,
    seq_id: int,
    xyz: tuple[float, float, float],
    *,
    element: str | None = None,
    hetero: bool = False,
    b_factor: float = 20.0,
    icode: str = " ",
) -> str:
    record = "HETATM" if hetero else "ATOM  "
    el = element or name[0]
    atom_name = f" {name:<3}" if len(name) < 4 else name
    return (
        f"{record}{serial:>5} {atom_name:<4} {resname:>3} {chain:1}{seq_id:>4}{icode}   "
        f"{xyz[0]:>8.3f}{xyz[1]:>8.3f}{xyz[2]:>8.3f}  1.00{b_factor:>6.2f}          {el:>2}"
    )


def hollow_shell_pdb(
    *, outer_radius: float = 14.0, thickness: float = 6.0, points: int = 900
) -> str:
    """A spherical shell of alanine residues enclosing a single cavity.

    The cavity's radius is ``outer_radius - thickness``, and it is the only
    enclosed void in the structure, so a PSP-style detector must find exactly
    one large buried cluster centred on the origin.
    """
    lines: list[str] = ["REMARK   1 SYNTHETIC HOLLOW SHELL FIXTURE"]
    serial = 1
    seq = 1
    inner = outer_radius - thickness
    layers = 3
    for layer in range(layers):
        radius = inner + thickness * (layer + 0.5) / layers
        count = max(60, int(points / layers))
        # Fibonacci sphere: near-uniform point distribution.
        golden = math.pi * (3.0 - math.sqrt(5.0))
        for index in range(count):
            y = 1 - (index / float(count - 1)) * 2
            r = math.sqrt(max(0.0, 1 - y * y))
            theta = golden * index
            position = (
                radius * math.cos(theta) * r,
                radius * y,
                radius * math.sin(theta) * r,
            )
            for offset, (atom, element) in enumerate(
                (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C"))
            ):
                jitter = offset * 0.35
                lines.append(
                    write_atom(
                        serial,
                        atom,
                        "ALA",
                        "A",
                        seq,
                        (position[0] + jitter, position[1], position[2]),
                        element=element,
                    )
                )
                serial += 1
            seq += 1
    lines.append(f"TER   {serial:>5}")
    lines.append("END")
    return "\n".join(lines) + "\n"


def kinase_like_pdb(
    *,
    salt_bridge_a: float = 3.2,
    dfg_d1_a: float = 12.5,
    dfg_d2_a: float = 9.0,
    include_ligand: bool = False,
) -> str:
    """A minimal chain carrying the kinase catalytic elements at set distances.

    The sequence contains, in canonical order, a glycine-rich loop, a VAIK
    motif, an alphaC glutamate, an HRD motif and a DFG motif, padded with
    alanines to a realistic domain length.  The geometry of the beta3 lysine
    NZ, the alphaC glutamate carboxylate and the DFG phenylalanine ring is set
    from the arguments, so the expected DFG and alphaC assignment is known
    exactly.
    """
    # Sequence laid out so motif indices are predictable.
    segments = [
        "A" * 10,
        "GSGAFG",          # G-loop
        "A" * 8,
        "VAIK",            # VAIK, lysine is the 4th character
        "A" * 6,
        "E",               # alphaC glutamate
        "A" * 40,
        "HRD",             # catalytic loop
        "A" * 15,
        "DFG",             # DFG motif
        "A" * 20,
        "APE",             # end of activation segment
        "A" * 45,
    ]
    sequence = "".join(segments)
    index_of = {}
    cursor = 0
    for segment in segments:
        if segment == "GSGAFG":
            index_of["gloop"] = cursor + 1
        elif segment == "VAIK":
            index_of["lys"] = cursor + 4
        elif segment == "E":
            index_of["glu"] = cursor + 1
        elif segment == "HRD":
            index_of["hrd"] = cursor + 3
        elif segment == "DFG":
            index_of["dfg"] = cursor + 1
        cursor += len(segment)

    three = {"A": "ALA", "G": "GLY", "S": "SER", "V": "VAL", "I": "ILE",
             "K": "LYS", "E": "GLU", "H": "HIS", "R": "ARG", "D": "ASP",
             "F": "PHE", "P": "PRO"}

    lines: list[str] = ["REMARK   1 SYNTHETIC KINASE-LIKE FIXTURE"]
    serial = 1
    # Lay the backbone out along a line, far from the catalytic geometry, then
    # place the catalytic side-chain atoms at the exact intended positions.
    for position, letter in enumerate(sequence, start=1):
        resname = three[letter]
        base = (position * 3.5, 0.0, 0.0)
        for atom, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            lines.append(
                write_atom(serial, atom, resname, "A", position + 700, base, element=element)
            )
            serial += 1

        if position == index_of["lys"]:
            # beta3 lysine: CA at the origin, NZ offset along +x.
            lines[-4:] = []
            serial -= 4
            for atom, element, xyz in (
                ("N", "N", (0.0, -1.2, 0.0)),
                ("CA", "C", (0.0, 0.0, 0.0)),
                ("C", "C", (0.0, 1.2, 0.0)),
                ("O", "O", (1.0, 1.8, 0.0)),
                ("CB", "C", (1.5, 0.0, 0.0)),
                ("NZ", "N", (salt_bridge_a, 0.0, 0.0)),
            ):
                lines.append(
                    write_atom(serial, atom, resname, "A", position + 700, xyz, element=element)
                )
                serial += 1
        elif position == index_of["glu"]:
            # alphaC glutamate: carboxylate placed to give the requested
            # Lys-NZ distance; its CA sits four residues before Glu+4.
            lines[-4:] = []
            serial -= 4
            for atom, element, xyz in (
                ("N", "N", (salt_bridge_a * 2, -1.2, 0.0)),
                ("CA", "C", (salt_bridge_a * 2, 0.0, 0.0)),
                ("C", "C", (salt_bridge_a * 2, 1.2, 0.0)),
                ("O", "O", (salt_bridge_a * 2 + 1.0, 1.8, 0.0)),
                ("CD", "C", (salt_bridge_a * 2 - 1.0, 0.0, 0.0)),
                ("OE1", "O", (salt_bridge_a * 2, 0.0, 0.0)),
            ):
                lines.append(
                    write_atom(serial, atom, resname, "A", position + 700, xyz, element=element)
                )
                serial += 1
        elif position == index_of["glu"] + 4:
            # The D1 reference residue: CA placed at distance dfg_d1 from the
            # DFG-Phe ring centroid, which sits on the +z axis.
            lines[-4:] = []
            serial -= 4
            for atom, element, xyz in (
                ("N", "N", (0.0, 0.0, dfg_d2_a + dfg_d1_a - 1.2)),
                ("CA", "C", (0.0, 0.0, dfg_d2_a + dfg_d1_a)),
                ("C", "C", (0.0, 0.0, dfg_d2_a + dfg_d1_a + 1.2)),
                ("O", "O", (1.0, 0.0, dfg_d2_a + dfg_d1_a + 1.8)),
            ):
                lines.append(
                    write_atom(serial, atom, resname, "A", position + 700, xyz, element=element)
                )
                serial += 1
        elif position == index_of["dfg"] + 1:
            # DFG phenylalanine: ring centroid at the origin offset so that
            # D2 (to the Lys CA at the origin) equals dfg_d2.
            lines[-4:] = []
            serial -= 4
            ring = [
                ("CG", (0.0, 0.7, dfg_d2_a - 0.7)),
                ("CD1", (0.7, 0.0, dfg_d2_a - 0.35)),
                ("CD2", (-0.7, 0.0, dfg_d2_a - 0.35)),
                ("CE1", (0.7, 0.0, dfg_d2_a + 0.35)),
                ("CE2", (-0.7, 0.0, dfg_d2_a + 0.35)),
                ("CZ", (0.0, -0.7, dfg_d2_a + 0.7)),
            ]
            for atom, element, xyz in (
                ("N", "N", (0.0, 2.0, dfg_d2_a - 1.2)),
                ("CA", "C", (0.0, 2.0, dfg_d2_a)),
                ("C", "C", (0.0, 2.0, dfg_d2_a + 1.2)),
                ("O", "O", (1.0, 2.6, dfg_d2_a + 1.8)),
            ):
                lines.append(
                    write_atom(serial, atom, resname, "A", position + 700, xyz, element=element)
                )
                serial += 1
            for atom, xyz in ring:
                lines.append(
                    write_atom(serial, atom, resname, "A", position + 700, xyz, element="C")
                )
                serial += 1

    if include_ligand:
        for offset, atom in enumerate(("C1", "C2", "N1", "O1", "C3", "C4", "N2")):
            lines.append(
                write_atom(
                    serial,
                    atom,
                    "LIG",
                    "A",
                    900,
                    (2.0 + offset * 0.6, 1.0, 2.0),
                    element=atom[0],
                    hetero=True,
                )
            )
            serial += 1
    lines.append(
        f"HETATM{serial:>5} MG    MG A 950      1.000   1.000   1.000  1.00 25.00          MG"
    )
    serial += 1
    lines.append(f"TER   {serial:>5}")
    lines.append("END")
    return "\n".join(lines) + "\n"
