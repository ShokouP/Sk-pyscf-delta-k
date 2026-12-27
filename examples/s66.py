"""Fetch selected S66 geometries as data. No upstream Python code is executed."""

import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

REVISION = "aa0f3f839a19a84f8ddb1a5ad4937191984faa28"
URL = (
    "https://raw.githubusercontent.com/psi4/psi4/" + REVISION + "/psi4/share/psi4/databases/S66.py"
)
DIGEST = "02fdf4462db6d6aa87c4846e055a9752c6cbb2be27a89518f95be2cb6d34e2c6"
CASES = {
    17: "uracil dimer, hydrogen bonds",
    24: "benzene dimer, stacked",
    26: "uracil dimer, stacked",
}


def read_geometry(data, idx):
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("unexpected source checksum")
    marker = "GEOS['%s-%s-dimer' % (dbse, '" + str(idx) + '\')] = qcdb.Molecule("""'
    block = data.decode("utf-8").split(marker)[1].split('"""')[0].strip()
    a, b = block.split("units angstrom")[0].split("--")

    def fragment(s):
        lines = s.strip().splitlines()
        if lines[0].split() != ["0", "1"] or len(lines[1:]) != 12:
            raise ValueError("unexpected charge, multiplicity or size")
        atoms = []
        for line in lines[1:]:
            el, x, y, z = line.split()
            if el not in {"C", "H", "N", "O"} or not all(abs(float(q)) < 100 for q in (x, y, z)):
                raise ValueError("unexpected coordinate")
            atoms.append(" ".join((el, x, y, z)))
        return atoms

    return fragment(a), fragment(b)


def generate(data, directory):
    directory.mkdir(exist_ok=True, parents=True)
    for idx, name in CASES.items():
        a, b = read_geometry(data, idx)
        for part, coords in [("", a + b), (".monoA", a), (".monoB", b)]:
            dest = directory / f"s66-{idx}{part}.xyz"
            with dest.open("x", encoding="ascii", newline="\n") as fp:
                fp.write(f"{len(coords)}\nS66 {idx} {name} {part} Angstrom from Psi4 {REVISION}\n")
                fp.write("\n".join(coords) + "\n")
            print(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--local-source", type=Path, help="path to the pinned S66.py file")
    args = parser.parse_args()
    if args.local_source:
        data = args.local_source.read_bytes()
    else:
        with urlopen(URL, timeout=40) as response:
            data = response.read(2_000_000)
    generate(data, args.directory)


if __name__ == "__main__":
    main()
