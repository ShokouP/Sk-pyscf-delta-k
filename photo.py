"""Singlet TDA comparison on one converged, fixed DF-RKS reference per geometry."""

from bench import (
    argparse,
    gc,
    median,
    json,
    perf_counter,
    Path,
    lib,
    np,
    digest,
    environment,
    problem,
    threadpool_limits,
)
from audit import plain
from deltak.tda import roots
from deltak.solver import FUNCTIONALS
from scipy.optimize import linear_sum_assignment


def match(ref, x, obs, y):
    """Compare both sorted and maximum-absolute-overlap root assignments."""
    ov = x.reshape(len(x), -1) @ y.reshape(len(y), -1).T
    i, j = linear_sum_assignment(-np.abs(ov))
    e0, e = np.array(ref["eV"]), np.array(obs["eV"])
    f0, f = np.array(ref["oscillator"]), np.array(obs["oscillator"])
    return dict(
        order_preserved=bool(np.array_equal(i, j)),
        map_one_based=(j + 1).tolist(),
        matched_absolute_overlap=np.abs(ov[i, j]).tolist(),
        subspace_min_cosine=float(np.linalg.svd(ov, compute_uv=False)[-1]),
        sorted_delta_eV=(e - e0).tolist(),
        matched_delta_eV=(e[j] - e0).tolist(),
        matched_delta_oscillator=(f[j] - f0).tolist(),
    )


def planar_characters(mf, x):
    """C2h parity tests for a centrosymmetric, xy-planar molecule with s,p,d AOs.

    The nuclei are assumed to be centered on the origin. Test the action on
    the AO overlap before using it, then transform both indices of each TDA
    excitation to compute the parity expectation of its transition amplitude.
    """
    mol = mf.mol
    xyz = mol.atom_coords()
    if mol.cart or np.max(np.abs(xyz[:, 2])) > 1.0e-8:
        raise ValueError("need spherical AOs and the molecular plane z=0")
    centers = np.linalg.norm(xyz[:, None, :] + xyz[None, :, :], axis=2)
    atoms = np.argmin(centers, axis=1)
    if (
        np.max(np.min(centers, axis=1)) > 1.0e-8
        or not np.array_equal(atoms[atoms], np.arange(mol.natm))
        or not np.array_equal(mol.atom_charges()[atoms], mol.atom_charges())
    ):
        raise ValueError("structure must be inversion symmetric about the origin")
    n = mol.nao_nr()
    perm = np.empty(n, dtype=int)
    inversion = np.ones(n)
    mirror = np.ones(n)
    slices = mol.aoslice_by_atom()[:, 2:]
    for i, (a, b) in enumerate(slices):
        c, d = slices[atoms[i]]
        perm[a:b] = np.arange(c, d)
    loc = mol.ao_loc_nr()
    # PySCF real spherical order is x,y,z for p, xy,yz,z^2,xz,x^2-y^2 for d.
    signs = ([1], [1, 1, -1], [1, -1, 1, -1, 1])
    for i in range(mol.nbas):
        lval = mol.bas_angular(i)
        if not 0 <= lval <= 2:
            raise ValueError("parity diagnostic supports spherical s,p,d shells only")
        block = slice(loc[i], loc[i + 1])
        inversion[block] = (-1.0) ** lval
        mirror[block] = np.tile(signs[lval], mol.bas_nctr(i))
    s = mf.get_ovlp()
    occ = mf.mo_coeff[:, mf.mo_occ == 2]
    vir = mf.mo_coeff[:, mf.mo_occ == 0]
    out = {}
    for label, idx, sign in (("inversion", perm, inversion), ("mirror_xy", np.arange(n), mirror)):
        transformed = sign[:, None] * s[np.ix_(idx, idx)] * sign[None, :]
        if not np.allclose(s, transformed, atol=1e-10, rtol=1e-10):
            raise ArithmeticError("parity failed to preserve S")
        uo = occ.T @ s @ (sign[:, None] * occ[idx])
        uv = vir.T @ s @ (sign[:, None] * vir[idx])
        image = uo @ x @ uv.T
        out[label] = np.einsum("kia,kia->k", x, image).tolist()
    irreps = []
    for inv, plane in zip(out["inversion"], out["mirror_xy"], strict=True):
        if min(abs(inv), abs(plane)) < 0.99:
            irreps.append("mixed")
        else:
            irreps.append(("A" if inv * plane > 0 else "B") + ("g" if inv > 0 else "u"))
    out["C2h"] = irreps
    return out


def compare(name, args):
    xyz = args.data_dir / f"{name}.xyz"
    mol = problem(xyz, args.basis, args.memory)
    mf = plain(mol, args.xc, args.level, "df", args.memory)
    mf.conv_tol, mf.conv_tol_grad = 1.0e-11, 1.0e-7
    t = perf_counter()
    mf.kernel()
    scf_s = perf_counter() - t
    if not mf.converged:
        raise ArithmeticError("SCF reference failed")
    methods = ["native", "fp32", "witness"]
    if args.fp64:
        methods.insert(1, "fp64")
    if args.scalar:
        methods.append("scalar")
    if args.adaptive:
        methods.append("adaptive")
    rows = []
    for run in range(-args.warmup, args.repeat):
        shift = run % len(methods)
        block = {}
        for rank, mode in enumerate(methods[shift:] + methods[:shift]):
            gc.collect()
            out, x = roots(
                mf,
                mode=mode,
                nstates=args.states,
                tol=args.tol,
                cap_mb=args.cap_mb,
                validate=True,
                table_rtol=args.table_rtol,
            )
            if args.planar_parity:
                out["parity"] = planar_characters(mf, x)
            out.update(run=run, position=rank)
            block[mode] = out, x
            print(
                name,
                run,
                mode,
                round(out["total_s"], 3),
                out["eV"],
                "max residual %.2g" % max(out["residual_Eh"]),
                flush=True,
            )
        if run < 0:
            continue
        for mode in methods:
            rec = block[mode][0]
            rec.update(match(*block["native"], *block[mode]))
            rows.append(rec)
    summary = {}
    for mode in methods:
        rr = [r for r in rows if r["mode"] == mode]
        summary[mode] = dict(
            solve_s=median(r["solve_s"] for r in rr),
            total_s=median(r["total_s"] for r in rr),
            max_abs_error_eV=max(abs(x) for r in rr for x in r["matched_delta_eV"]),
            max_abs_error_f=max(abs(x) for r in rr for x in r["matched_delta_oscillator"]),
            min_overlap=min(x for r in rr for x in r["matched_absolute_overlap"]),
            max_residual_Eh=max(max(r["residual_Eh"]) for r in rr),
            all_same_order=all(r["order_preserved"] for r in rr),
        )
        summary[mode]["vs_native_checked"] = summary["native"]["total_s"] / summary[mode]["total_s"]
        summary[mode]["vs_native_without_extra_check"] = (
            summary["native"]["solve_s"] / summary[mode]["total_s"]
        )
    return dict(
        environment=environment(),
        name=name,
        xyz_sha256=digest(xyz),
        nao=mol.nao_nr(),
        basis=args.basis,
        xc=args.xc,
        level=args.level,
        memory=args.memory,
        nstates=args.states,
        cap_mb=args.cap_mb,
        scf_E_Eh=float(mf.e_tot),
        scf_s=scf_s,
        repeat=args.repeat,
        warmup=args.warmup,
        summary=summary,
        rows=rows,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="+", help="XYZ file stems in the data directory")
    p.add_argument("--data-dir", type=Path, default=Path("inputs"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--basis", default="6-31g*")
    p.add_argument("--xc", type=str.upper, choices=FUNCTIONALS, default="CAM-B3LYP")
    p.add_argument("--level", type=int, default=2)
    p.add_argument("--states", type=int, default=3)
    p.add_argument("--tol", type=float, default=5.0e-7)
    p.add_argument("--memory", type=int, default=1600)
    p.add_argument("--cap-mb", type=float, default=384.0)
    p.add_argument("--fp64", action="store_true", help="also run projected FP64")
    p.add_argument(
        "--adaptive", action="store_true", help="also choose the table dtype by norm budget"
    )
    p.add_argument(
        "--scalar", action="store_true", help="include an unconditional identity shift control"
    )
    p.add_argument(
        "--planar-parity",
        action="store_true",
        help="test inversion and z reflection on centered xy-planar s,p,d examples",
    )
    p.add_argument("--table-rtol", type=float, default=3.0e-8)
    p.add_argument("--repeat", type=int, default=1)
    p.add_argument("--warmup", type=int, default=0)
    args = p.parse_args()
    if args.repeat < 1 or args.warmup < 0 or any(Path(n).name != n for n in args.names):
        p.error("invalid counts or input names")
    lib.num_threads(1)
    args.out.mkdir(exist_ok=True, parents=True)
    with threadpool_limits(limits=1):
        for name in args.names:
            prefix = "photo-control" if args.scalar else "photo"
            out = args.out / f"{prefix}-{name}.json"
            if out.exists():
                raise FileExistsError(out)
            result = compare(name, args)
            with out.open("x", encoding="utf8") as fp:
                json.dump(result, fp, indent=2, allow_nan=False)
                fp.write("\n")


if __name__ == "__main__":
    main()
