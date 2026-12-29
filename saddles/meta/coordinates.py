# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Parse one XYZ geometry without evaluating any input expression."""

import math, re


def xyz(path):
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    n = int(lines[0])
    atoms = []
    for line in lines[2:]:
        if not line.strip():
            continue
        sym, x, y, z = line.split()
        coord = tuple(map(float, (x, y, z)))
        if not re.fullmatch("[A-Za-z]{1,2}", sym) or not all(map(math.isfinite, coord)):
            raise ValueError(
                "Expected an element symbol and three finite Angstrom coordinates"
            )
        atoms.append((sym.title(), coord))
    if n != len(atoms) or n < 1:
        raise ValueError(
            "Use one XYZ structure with a comment line and a matching atom count"
        )
    return atoms
