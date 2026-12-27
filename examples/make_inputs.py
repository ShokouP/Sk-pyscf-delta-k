"""Optional. Regenerate the fixed neutral test geometries with RDKit 2026.09.3."""

from pathlib import Path
from collections import OrderedDict
import argparse

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors

# SMILES, molecular formula. Run the benchmark on the distributed XYZ files.
CASES = OrderedDict(
    [
        ("toluene", ("Cc1ccccc1", "C7H8")),
        ("naphthalene", ("c1ccc2ccccc2c1", "C10H8")),
        ("aspirin", ("CC(=O)Oc1ccccc1C(=O)O", "C9H8O4")),
        ("caffeine", ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", "C8H10N4O2")),
        ("anthracene", ("c1ccc2cc3ccccc3cc2c1", "C14H10")),
        ("iodobenzene", ("Ic1ccccc1", "C6H5I")),
        ("p-nitroaniline", ("Nc1ccc([N+](=O)[O-])cc1", "C6H6N2O2")),
        ("trans-azobenzene", ("c1ccc(/N=N/c2ccccc2)cc1", "C12H10N2")),
        ("betaine", ("C[N+](C)(C)CC(=O)[O-]", "C5H11NO2")),
    ]
)


def generate(name, smiles, formula, dest):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert Chem.GetFormalCharge(mol) == 0
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261227
    params.numThreads = 1
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError("embedding failed for " + name)
    if AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94", maxIters=2000) != 0:
        raise RuntimeError("MMFF failed to converge for " + name)
    mol.SetProp("_Name", f"{name} {formula} RDKit {rdBase.rdkitVersion} ETKDGv3 MMFF94 Angstrom")
    with (dest / (name + ".xyz")).open("x", encoding="ascii", newline="\n") as fp:
        fp.write(Chem.MolToXYZBlock(mol, precision=10).rstrip() + "\n")
    print(name, formula, mol.GetNumAtoms())


def sodium_acetate(dest):
    """Planar bidentate contact pair with both Na-O distances fixed at 2.35 A."""
    import math

    co, cc, ch = 1.26, 1.51, 1.09
    u = math.radians(63.0)
    x, y = co * math.cos(u), co * math.sin(u)
    sodium = x + math.sqrt(2.35**2 - y**2)
    xyz = [("C", 0, 0, 0), ("C", -cc, 0, 0), ("O", x, y, 0), ("O", x, -y, 0), ("Na", sodium, 0, 0)]
    for i in range(3):
        angle = 2 * math.pi * i / 3
        r = ch * math.sqrt(8.0 / 9.0)
        xyz.append(("H", -cc - ch / 3, r * math.cos(angle), r * math.sin(angle)))
    with (dest / "sodium-acetate.xyz").open("x", encoding="ascii", newline="\n") as fp:
        fp.write("8\nSodium acetate contact pair, constructed at Na-O = 2.35 A\n")
        for a, b, c, d in xyz:
            fp.write(f"{a} {b:.10f} {c:.10f} {d:.10f}\n")


def salicylaldehyde(dest):
    """Rigid OH-flip control on a common planar backbone."""
    from rdkit.Chem import rdMolTransforms

    mol = Chem.AddHs(Chem.MolFromSmiles("O=Cc1ccccc1O"))
    params = AllChem.ETKDGv3()
    params.randomSeed, params.numThreads = 20261227, 1
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError("salicylaldehyde embedding failed")
    carbonyl_o, carbonyl_c, ring_a, ring_b, oh, h = mol.GetSubstructMatch(
        Chem.MolFromSmarts("[O]=[C]-[c]:[c]-[O]-[#1]")
    )
    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, carbonyl_o, carbonyl_c, ring_a, ring_b, 0.0)
    rdMolTransforms.SetDihedralDeg(conf, ring_a, ring_b, oh, h, 0.0)
    if AllChem.MMFFOptimizeMolecule(mol, maxIters=2000) != 0:
        raise RuntimeError("salicylaldehyde MMFF failed")
    angle = rdMolTransforms.GetDihedralDeg(conf, ring_a, ring_b, oh, h)
    for suffix, shift in [("in", 0.0), ("out", 180.0)]:
        rdMolTransforms.SetDihedralDeg(conf, ring_a, ring_b, oh, h, angle + shift)
        distance = rdMolTransforms.GetBondLength(conf, carbonyl_o, h)
        name = "salicylaldehyde-" + suffix
        print(name, "H...O (A)", distance)
        mol.SetProp("_Name", f"{name} RDKit MMFF94 OH shift {shift} deg, H...O {distance:.6f} A")
        with (dest / (name + ".xyz")).open("x", encoding="ascii", newline="\n") as fp:
            fp.write(Chem.MolToXYZBlock(mol, precision=10).rstrip() + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for case, details in CASES.items():
        generate(case, *details, args.directory)
    salicylaldehyde(args.directory)
    sodium_acetate(args.directory)
