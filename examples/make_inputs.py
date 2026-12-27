"""Optional. Regenerate the fixed neutral test geometries with RDKit 2026.09.3."""
from pathlib import Path
from collections import OrderedDict
import argparse

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors

# SMILES, molecular formula. Run the benchmark on the distributed XYZ files.
CASES = OrderedDict([
    ("toluene", ("Cc1ccccc1", "C7H8")),
    ("naphthalene", ("c1ccc2ccccc2c1", "C10H8")),
    ("aspirin", ("CC(=O)Oc1ccccc1C(=O)O", "C9H8O4")),
    ("caffeine", ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", "C8H10N4O2")),
    ("anthracene", ("c1ccc2cc3ccccc3cc2c1", "C14H10")),
])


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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for case, details in CASES.items():
        generate(case, *details, args.directory)
