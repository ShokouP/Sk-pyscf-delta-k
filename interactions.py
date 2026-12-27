"""Compute S66 frozen-fragment interaction energies after bench.py --suite s66."""

import importlib.metadata
from bench import (
    argparse,
    gc,
    json,
    Path,
    lib,
    threadpool_limits,
    solve,
    environment,
    digest,
    problem,
    system,
)
from pyscf.data import nist


def d3bj(mol):
    from dftd3.interface import DispersionModel, RationalDampingParam

    model = DispersionModel(mol.atom_charges(), mol.atom_coords())
    param = RationalDampingParam(method="pbe0", atm=False)
    return float(model.get_dispersion(param, grad=False)["energy"])


def run(record, directory, dispersion=True):
    c, s = record["case"], record["settings"]
    xyz = system(c["name"], directory)
    if c["xc"] != "PBE0" or digest(xyz) != c["xyz_sha256"] or s["suite"] not in {"s66", "stack"}:
        raise ValueError("expected the matching PBE0 S66 dimer inputs")
    base = xyz.read_text(encoding="ascii").splitlines()[2:]
    methods = ["native", "delta"]
    mol = problem(xyz, c["basis"], s["memory"])
    parts = {}
    d3 = dict(AB=d3bj(mol)) if dispersion else None
    e = {m: {"AB": next(r["energy"] for r in c["runs"] if r["method"] == m)} for m in methods}
    for k, half in (("A", base[:12]), ("B", base[12:])):
        mono = xyz.with_name(xyz.stem + f".mono{k}.xyz")
        if mono.read_text(encoding="ascii").splitlines()[2:] != half:
            raise ValueError("fragment coordinates do not match the dimer")
        mol = problem(mono, c["basis"], s["memory"])
        if dispersion:
            d3[k] = d3bj(mol)
        parts[k] = dict(xyz_sha256=digest(mono))
        for name in methods:
            gc.collect()
            info, _ = solve(
                mol,
                c["xc"],
                target=c["target"],
                method=name,
                level=s["level"],
                cheap=s["cheap"],
                grad=s["grad"],
                defect=s["defect"],
                steps=s["steps"],
                memory=s["memory"],
                tail=s["tail"],
                cap_mb=s["cap_mb"],
            )
            parts[k][name] = {
                a: info[a] for a in ("accepted", "energy", "grad", "gap", "disabled_reason")
            }
            e[name][k] = info["energy"]
    kcal = nist.HARTREE2J * nist.AVOGADRO / 4184.0

    def interaction(item):
        return (item["AB"] - item["A"] - item["B"]) * kcal

    raw = {m: interaction(e[m]) for m in methods}
    data = dict(
        name=c["name"],
        xyz_sha256=digest(xyz),
        xc=c["xc"],
        basis=c["basis"],
        level=s["level"],
        target=c["target"],
        counterpoise=False,
        relaxed=False,
        hartree_to_kcal_mol=kcal,
        energies_Eh=e,
        interaction_kcal_mol=raw,
        algorithm_delta_kcal_mol=raw["delta"] - raw["native"],
        fragments=parts,
    )
    if dispersion:
        data.update(
            dftd3=importlib.metadata.version("dftd3"),
            damping="BJ",
            atm=False,
            d3_Eh=d3,
            d3_correction_kcal_mol=interaction(d3),
            corrected_kcal_mol={m: raw[m] + interaction(d3) for m in methods},
        )
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", type=Path, nargs="+")
    p.add_argument("--data-dir", type=Path, default=Path("inputs"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--no-d3", action="store_true")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    lib.num_threads(1)
    with threadpool_limits(limits=1):
        for f in args.files:
            path = args.out / ("interaction-" + f.stem + ".json")
            if path.exists():
                raise FileExistsError(path)
            result = run(json.loads(f.read_text(encoding="utf8")), args.data_dir, not args.no_d3)
            result["environment"] = environment()
            with path.open("x", encoding="utf8") as fp:
                json.dump(result, fp, indent=2, allow_nan=False)
                fp.write("\n")
            print(
                f.stem, result["interaction_kcal_mol"], result.get("corrected_kcal_mol"), flush=True
            )


if __name__ == "__main__":
    main()
