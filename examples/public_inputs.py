"""Fetch fixed numerical inputs. Source data stay separate from the MIT software."""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

PC = {
    "beta-carotene": (5280489, 96, "OENHQHLEOONYIE-JLTXGRSLSA-N"),
    "estradiol": (5757, 44, "VOXZDWNPVJITMN-ZBRFXRBCSA-N"),
    "strychnine": (441071, 47, "QMGVPVSNSZLJIA-FVWCLLPLSA-N"),
    "tetrodotoxin": (11174599, 39, "CFMYXEVWODSLAX-QOZOJKKESA-N"),
}
QUEST_REV = "221f3648576670b80a547c2aafa98cfdec62d35d"
QUEST = {
    "acetone": ("MAIN", "162e3d7b3e3bb2902fed6285737c99cebf74b87e7432a65fa7817c672e324bd0"),
    "acrolein": ("MAIN", "6dff25881df842d57762b78080d032561de5ce2245fc7f0d426ae8e1f9eb2a13"),
    "uracil": ("BIO", "f042c5ba35fe5d4dcd2d4869c309a2bab48f9ae98a8acd0e27f4cea815f7dd2b"),
    "nitroaniline": ("MAIN", "dff9508c0876f15ebf456d7427fc690a58262fe03723f7ef8b820eb820d33cd4"),
    "azobenzene": ("CHROM", "12c6c1424f53e05e618c686fb83f3877030b57cdee3a173598ff65d4ba8d0b9c"),
}


def load(url, source):
    if source is not None:
        return source.read_bytes()
    with urlopen(url, timeout=45) as r:
        return r.read(4_000_000)


def pc_geometry(data, name, validate):
    cid, count, key = PC[name]
    src = data.decode("ascii").splitlines()
    if int(src[0]) != cid or int(src[3][:3]) != count or "V2000" not in src[3]:
        raise ValueError("unexpected CID or atom count")
    conf = src[src.index("> <PUBCHEM_CONFORMER_ID>") + 1]
    rows = []
    for line in src[4 : 4 + count]:
        x, y, z, symbol = line.split()[:4]
        if symbol not in {"C", "H", "N", "O"} or not all(abs(float(v)) < 100 for v in (x, y, z)):
            raise ValueError("bad coordinate")
        rows.append(f"{symbol} {x} {y} {z}")
    if validate:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors

        mol = Chem.MolFromMolBlock(data.decode("ascii"), removeHs=False)
        if mol is None or Chem.MolToInchiKey(mol) != key or Chem.GetFormalCharge(mol) != 0:
            raise ValueError("structure, stereochemistry or charge mismatch")
        charges = [a.GetFormalCharge() for a in mol.GetAtoms() if a.GetFormalCharge()]
        print(name, rdMolDescriptors.CalcMolFormula(mol), key, "nonzero formal charges", charges)
    return (
        f"{count}\n{name} PubChem CID {cid} conformer {conf} Angstrom\n" + "\n".join(rows) + "\n"
    ).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("names", nargs="+", choices=sorted(list(PC) + list(QUEST)))
    parser.add_argument(
        "--local-source", type=Path, help="read <CID>.sdf or <name>.xyz and <name>.json from disk"
    )
    parser.add_argument(
        "--validate", action="store_true", help="verify PubChem identity with RDKit"
    )
    args = parser.parse_args()
    folder, src = args.directory, args.local_source
    folder.mkdir(exist_ok=True, parents=True)
    for name in args.names:
        if name in PC:
            cid = PC[name][0]
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
            xyz = pc_geometry(load(url, src / f"{cid}.sdf" if src else None), name, args.validate)
        else:
            group, signature = QUEST[name]
            root = f"https://raw.githubusercontent.com/pfloos/QUESTDB/{QUEST_REV}"
            xyz = load(f"{root}/geometries/xyz/{name}.xyz", src / f"{name}.xyz" if src else None)
            if hashlib.sha256(xyz).hexdigest() != signature:
                raise ValueError("QUEST geometry checksum mismatch")
            states = load(
                f"{root}/data/json/{group}/{name}.json", src / f"{name}.json" if src else None
            )
            if json.loads(states)["reference_charge"] != 0:
                raise ValueError("expected neutral reference")
            with (folder / f"{name}.json").open("xb") as fp:
                fp.write(states)
            print("QUEST source data are CC BY-SA 4.0, see github.com/pfloos/QUESTDB")
        with (folder / f"{name}.xyz").open("xb") as fp:
            fp.write(xyz)
        print(name, hashlib.sha256(xyz).hexdigest())


if __name__ == "__main__":
    main()
