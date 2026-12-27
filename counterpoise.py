"""Boys–Bernardi correction on matched S66 dimer and monomer records."""

from bench import (
    argparse,
    digest,
    environment,
    gc,
    gto,
    json,
    lib,
    np,
    Path,
    problem,
    solve,
    system,
    threadpool_limits,
)
from deltak.estimate import estimate


def ghost_monomer(mol, real):
    """Keep the full set of basis centers and zero the partner's nuclear charges."""
    if real not in ("A", "B") or mol.natm != 24:
        raise ValueError("expected two 12-atom fragments")
    atoms = []
    for i, x in enumerate(mol.atom_coords()):
        ghost = (i < 12) != (real == "A")
        atoms.append((("ghost-" if ghost else "") + mol.atom_symbol(i), x.tolist()))
    half = gto.M(
        atom=atoms,
        unit="Bohr",
        basis=mol.basis,
        spin=0,
        charge=0,
        verbose=0,
        max_memory=mol.max_memory,
    )
    if (
        half.nao_nr() != mol.nao_nr()
        or 2 * half.nelectron != mol.nelectron
        or estimate(half)["nominal_naux"] != estimate(mol)["nominal_naux"]
        or not np.allclose(
            half.intor_symmetric("int1e_ovlp"),
            mol.intor_symmetric("int1e_ovlp"),
            rtol=0.0,
            atol=2e-12,
        )
    ):
        raise ValueError("inconsistent ghost basis or charge")
    return half


def run(record, interaction, directory):
    c, s = record["case"], record["settings"]
    xyz = system(c["name"], directory)
    if (
        s["suite"] not in ("s66", "stack")
        or c["xc"] != "PBE0"
        or c["target"] != "df"
        or digest(xyz) != c["xyz_sha256"]
        or any(c[k] != interaction[k] for k in ("name", "basis", "target", "xc", "xyz_sha256"))
        or s["level"] != interaction["level"]
    ):
        raise ValueError("expected matching frozen PBE0 DF dimer and fragment records")
    dimer = problem(xyz, c["basis"], s["memory"])
    methods = ("native", "delta")
    entries = {m: {} for m in methods}
    ab = {}
    for m in methods:
        ab[m] = next(r["energy"] for r in c["runs"] if r["method"] == m)
        if ab[m] != interaction["energies_Eh"][m]["AB"]:
            raise ValueError("dimer energy mismatch")
    for part in ("A", "B"):
        mono = ghost_monomer(dimer, part)
        for m in methods if part == "A" else reversed(methods):
            gc.collect()
            info, _ = solve(
                mono,
                c["xc"],
                method=m,
                target=c["target"],
                **{
                    key: s[key]
                    for key in (
                        "level",
                        "cheap",
                        "grad",
                        "defect",
                        "steps",
                        "memory",
                        "tail",
                        "cap_mb",
                    )
                },
            )
            entries[m][part] = {
                key: info[key]
                for key in (
                    "energy",
                    "accepted",
                    "grad",
                    "gap",
                    "fine_points",
                    "seconds",
                    "disabled_reason",
                )
            }
            print(c["name"], c["basis"], part, m, info["accepted"], info["energy"], flush=True)
    conv = interaction["hartree_to_kcal_mol"]
    cp = {
        m: (ab[m] - entries[m]["A"]["energy"] - entries[m]["B"]["energy"]) * conv for m in methods
    }
    raw = interaction["interaction_kcal_mol"]
    out = dict(
        environment=environment(),
        name=c["name"],
        xyz_sha256=digest(xyz),
        basis=c["basis"],
        xc=c["xc"],
        target=c["target"],
        level=s["level"],
        nao=c["nao"],
        uncorrected_kcal_mol=raw,
        cp_kcal_mol=cp,
        shift_kcal_mol={m: cp[m] - raw[m] for m in methods},
        algorithm_delta_kcal_mol=cp["delta"] - cp["native"],
        dimer_Eh=ab,
        ghost_fragments=entries,
    )
    if "d3_correction_kcal_mol" in interaction:
        d3 = interaction["d3_correction_kcal_mol"]
        out.update(d3_kcal_mol=d3, cp_d3_kcal_mol={m: cp[m] + d3 for m in methods})
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+", type=Path, help="bench.py dimer JSON files")
    p.add_argument("--data-dir", type=Path, default=Path("inputs"))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    lib.num_threads(1)
    with threadpool_limits(limits=1):
        for f in args.files:
            dst = args.out / ("cp-" + f.name)
            if dst.exists():
                raise FileExistsError(dst)
            paired = f.with_name("interaction-" + f.name)
            out = run(
                json.loads(f.read_text(encoding="utf8")),
                json.loads(paired.read_text(encoding="utf8")),
                args.data_dir,
            )
            out.update(benchmark=f.name, fragments=paired.name)
            with dst.open("x", encoding="utf8") as fp:
                json.dump(out, fp, indent=2, allow_nan=False)
                fp.write("\n")
            print(f.stem, out["cp_kcal_mol"], out.get("cp_d3_kcal_mol"), flush=True)


if __name__ == "__main__":
    main()
