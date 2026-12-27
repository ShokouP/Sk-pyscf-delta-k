"""Re-evaluate a returned solution on an unmodified PySCF object, outside timing."""

from bench import (
    argparse,
    gc,
    json,
    Path,
    lib,
    np,
    dft,
    threadpool_limits,
    digest,
    environment,
    problem,
    solve,
    system,
)


def plain(mol, xc, level, target, memory, auxbasis=None):
    mf = dft.RKS(mol, xc=xc)
    if target == "df":
        mf = mf.density_fit(auxbasis=auxbasis)
        mf.with_df.max_memory = memory
    mf.max_memory = memory
    mf.chkfile, mf.verbose, mf.small_rho_cutoff = None, 0, 0.0
    mf.grids.level = level
    mf.max_cycle = 80
    return mf


def inspect_solution(mol, info, d, *, tight=True, memory=850, grad=1.0e-5):
    def fresh():
        return plain(mol, info["xc"], info["level"], info["target"], memory, info.get("auxbasis"))

    other = fresh()
    # d has no orbital tags. At DF targets this checks a different contraction.
    v = other.get_veff(mol, np.asarray(d))
    h = other.get_hcore()
    energy = float(other.energy_tot(dm=d, h1e=h, vhf=v))
    val, u = np.linalg.eigh(other.get_ovlp())
    if val.min() < 1.0e-9:
        raise ValueError("audit needs a well-defined orthonormal basis")
    s, si = (u * np.sqrt(val)) @ u.T, (u / np.sqrt(val)) @ u.T
    p = s @ d @ s / 2.0
    f = si @ (h + v) @ si
    res = float(2 * np.linalg.norm(f @ p - p @ f @ p))
    # Diagonalize a fresh F in orthonormal coordinates, keeping the density fixed.
    eig_f, uf = np.linalg.eigh(0.5 * (f + f.T))
    o = mol.nelectron // 2
    q = uf[:, :o] @ uf[:, :o].T
    moved = float(np.linalg.norm(p - q))
    frozen_gap = float(eig_f[o] - eig_f[o - 1])
    # Evaluate the trace drop as a sum of positive occupied-virtual leaks
    # instead of subtracting two large nearby electronic energies.
    pu, vu = p @ uf[:, o:], (np.eye(len(f)) - p) @ uf[:, :o]
    mid = (eig_f[o] + eig_f[o - 1]) / 2
    dropped = float(
        2
        * (
            (np.sum(pu**2, axis=0) @ (eig_f[o:] - mid))
            + (np.sum(vu**2, axis=0) @ (mid - eig_f[:o]))
        )
    )
    bounds = info["frozen_fock"]
    if (
        moved > bounds["projector_F"] + 1e-8
        or dropped > bounds["linear_drop_Eh"] + 1e-12
        or frozen_gap < info["gap"] - 1e-8
    ):
        raise ArithmeticError("fresh diagonalization inconsistent with frozen-Fock diagnostics")
    num = float(abs(np.trace(2 * p) - mol.nelectron))
    idem = float(np.linalg.norm(p @ p - p))
    points = len(other.grids.weights)
    out = dict(
        rechecked_E_Eh=energy,
        rechecked_grad=res,
        frozen_gap_Eh=frozen_gap,
        frozen_change_F=moved,
        frozen_drop_Eh=dropped,
        frozen_bounds=bounds,
        trace_error=num,
        idempotency_F=idem,
        min_overlap=float(val[0]),
        points=points,
        energy_closure_Eh=energy - info["energy"],
        grad_closure=res - info["grad"],
    )
    if (
        not np.isfinite([energy, res, num, idem]).all()
        or num > 1.0e-7
        or idem > 1.0e-7
        or points != info["fine_points"]
        or abs(energy - info["energy"]) > 1.0e-8
        or res > grad
        or abs(res - info["grad"]) > 1.0e-7
    ):
        raise ArithmeticError(f"fresh AO recheck failed {out}")
    if tight:
        del other
        gc.collect()
        ref = fresh()
        ref.conv_tol, ref.conv_tol_grad = 1.0e-12, 1.0e-7
        ref_e = float(ref.kernel())
        if not ref.converged:
            raise ArithmeticError("tight native calculation failed")
        d_ref = ref.make_rdm1()
        vv = ref.get_veff(mol, d_ref)
        ref_grad = float(np.linalg.norm(ref.get_grad(ref.mo_coeff, ref.mo_occ, h + vv)))
        dk = v.vk - vv.vk
        out.update(
            tight_E_Eh=ref_e,
            tight_grad=ref_grad,
            delta_tight_Eh=energy - ref_e,
            delta_P_F=float(np.linalg.norm(p - s @ d_ref @ s / 2)),
            delta_weighted_K_F=float(np.linalg.norm(dk)),
            relative_weighted_K_F=float(np.linalg.norm(dk) / np.linalg.norm(vv.vk)),
            delta_dipole_D=float(
                np.linalg.norm(
                    np.einsum("xij,ji->x", mol.intor_symmetric("int1e_r", comp=3), d - d_ref)
                )
                * 2.541746473
            ),
        )
        out["same_energy_window"] = bool(abs(energy - ref_e) < 1.0e-7 and ref_grad < 1.0e-6)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("files", type=Path, nargs="+")
    ap.add_argument("--s66-dir", type=Path, default=Path("inputs"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--no-tight", action="store_true")
    ap.add_argument("--method", choices=("delta", "witness"), default="delta")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    lib.num_threads(1)
    with threadpool_limits(limits=1):
        for f in args.files:
            target = args.out / f"check-{args.method}-{f.stem}.json"
            if target.exists():
                raise FileExistsError(target)
            raw = json.loads(f.read_text(encoding="utf8"))
            c, s = raw["case"], raw["settings"]
            xyz = system(c["name"], args.s66_dir)
            if digest(xyz) != c["xyz_sha256"]:
                raise ValueError("geometry mismatch")
            mol = problem(xyz, c["basis"], s["memory"])
            info, d = solve(
                mol,
                c["xc"],
                target=c["target"],
                method=args.method,
                level=s["level"],
                cheap=s["cheap"],
                grad=s["grad"],
                steps=s["steps"],
                defect=s["defect"],
                memory=s["memory"],
                tail=s["tail"],
                cap_mb=s["cap_mb"],
            )
            result = inspect_solution(
                mol, info, d, tight=not args.no_tight, grad=s["grad"], memory=s["memory"]
            )
            result.update(
                accepted=info["accepted"],
                method=args.method,
                vs_benchmark_native_Eh=info["energy"] - c["runs"][0]["energy"],
            )
            print(f.stem, result, flush=True)
            with target.open("x", encoding="utf8") as fp:
                json.dump(
                    dict(
                        benchmark=f.name,
                        xyz_sha256=digest(xyz),
                        environment=environment(),
                        checks=result,
                    ),
                    fp,
                    indent=2,
                    allow_nan=False,
                )
                fp.write("\n")


if __name__ == "__main__":
    main()
