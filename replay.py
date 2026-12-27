"""Time K alone on identical densities from an actual two-grid SCF calculation."""

from bench import (
    argparse,
    gc,
    median,
    json,
    perf_counter,
    Path,
    lib,
    np,
    dft,
    SUITES,
    digest,
    environment,
    problem,
    solve,
    system,
    threadpool_limits,
)
from deltak import DeltaK
from deltak.exchange import dot


def copy_density(d):
    out = np.array(d, copy=True)
    if getattr(d, "mo_coeff", None) is not None:
        return lib.tag_array(out, mo_coeff=d.mo_coeff.copy(), mo_occ=d.mo_occ.copy())
    return out


def apply(mf, path, which, cap_mb, screen_error, fixed_tail):
    """All strategies share immutable, precomputed FP64 packed DF integrals."""
    records, values = [], []
    tic = perf_counter()
    engine = None
    if which in ("mixed", "delta", "witness", "all_traces", "collective", "one_trace"):
        policy = {"mixed": "rebuild", "delta": "incremental"}.get(which, which)
        engine = DeltaK(
            mf.with_df._cderi,
            mf.get_ovlp(),
            cap_mb=cap_mb,
            policy=policy,
            screen_error=screen_error,
            groups=mf.mol.aoslice_by_atom()[:, 2:],
        )
        if fixed_tail and engine.protected is not None:
            engine.protected.gain = 1.0
    setup = perf_counter() - tic
    prev_d, prev_k = None, None
    for d, fine, tol in path:
        t = perf_counter()
        kind, rank, tail = "native", None, None
        if engine is not None and not fine:
            k = engine.update(d, tol)
            log = engine.log[-1]
            kind, rank, tail = log["kind"], log["rank"], log["tail_F"]
        elif which in ("cached", "difference") and prev_d is not None and np.array_equal(prev_d, d):
            k, kind = prev_k.copy(), "reuse"
        elif which == "difference" and prev_d is not None and not fine:
            delta = np.asarray(d) - np.asarray(prev_d)
            k = prev_k + mf.get_jk(dm=delta, with_j=False)[1]
            kind = "difference"
        else:
            k = mf.get_jk(dm=d, with_j=False)[1]
            if engine is not None:
                engine.anchor(d, k)
        prev_d, prev_k = d, k
        values.append(k)
        records.append(dict(kind=kind, rank=rank, tail_F=tail, t_s=perf_counter() - t))
    out = dict(setup_s=setup, seconds=perf_counter() - tic, calls=records)
    if engine is not None and engine.protected is not None:
        report = engine.protected.report
        out.update(
            selected=report["selected"],
            max_score=float(np.max(report["lower_bounds"])),
            rank=report["rank"],
            tail_multiplier=engine.protected.gain,
            proposed_multiplier=report["tail_multiplier"],
            residual_trace_fraction=report.get("residual_trace_fraction"),
        )
    return out, values


def measure_error(d, k, ref, alpha, root, inv):
    err = k - ref
    p = (root @ np.asarray(d) @ root) * 0.5
    dfo = (-0.5 * alpha) * (inv @ err @ inv)
    return dict(
        abs_K_F=float(np.linalg.norm(err)),
        rel_K_F=float(np.linalg.norm(err) / max(np.linalg.norm(ref), 1.0e-30)),
        max_element=float(np.max(np.abs(err))),
        dEx_Eh=-alpha * 0.25 * dot(d, err),
        projected_grad_error=float(2 * np.linalg.norm(dfo @ p - p @ dfo @ p)),
    )


def replay(spec, xyz, args):
    name, basis, xc, target = spec
    if target != "df":
        raise ValueError("K-only replay uses a density-fitted target")
    path, live = [], []

    def save(d, k, kind, fine, tol):
        path.append((copy_density(d), fine, tol))
        live.append((k, kind))

    mol = problem(xyz, basis, args.memory)
    info, _ = solve(
        mol,
        xc,
        method="delta",
        level=args.level,
        tail=args.tail,
        trace=save,
        cap_mb=args.cap_mb,
        memory=args.memory,
    )
    if info["disabled_reason"]:
        raise RuntimeError(info["disabled_reason"])
    gc.collect()
    mf = dft.RKS(mol, xc=xc).density_fit()
    mf.max_memory = mf.with_df.max_memory = args.memory
    mf.chkfile = None
    mf.with_df.build()
    eig, u = np.linalg.eigh(mf.get_ovlp())
    root, inv = (u * np.sqrt(eig)) @ u.T, (u / np.sqrt(eig)) @ u.T
    steps = []
    for i, (d, fine, tol) in enumerate(path):
        changing = i != 0 and not fine and not np.array_equal(path[i - 1][0], d)
        steps.append(
            dict(
                fine=fine,
                tol=tol,
                changing=changing,
                mo_tags=getattr(d, "mo_coeff", None) is not None,
                live_kind=live[i][1],
            )
        )
    methods = ["native", "cached", "mixed", "delta"]
    if args.witness:
        methods.extend(["witness", "all_traces"])
    if args.collective:
        methods.extend(["one_trace", "collective"])
    if args.difference:
        methods.append("difference")
    rows = []
    for run in range(-args.warmup, args.repeat):
        shift = run % len(methods)
        current, matrices = {}, {}
        for pos, method in enumerate(methods[shift:] + methods[:shift]):
            gc.collect()
            row, vals = apply(mf, path, method, args.cap_mb, args.screen_error, args.fixed_tail)
            row.update(
                run=run,
                position=pos,
                method=method,
                changing_s=sum(
                    rec["t_s"]
                    for rec, st in zip(row["calls"], steps, strict=True)
                    if st["changing"]
                ),
            )
            current[method], matrices[method] = row, vals
        if run < 0:
            continue
        for method in methods:
            rows.append(current[method])
        if run == 0:
            if args.fixed_tail:

                def choices(m, current=current):
                    return [(z["kind"], z["rank"], z["tail_F"]) for z in current[m]["calls"]]

                for m in ("witness", "all_traces", "one_trace", "collective"):
                    if m in current and choices(m) != choices("delta"):
                        raise AssertionError("response controls changed the density truncation")
            for i, (d, fine, _) in enumerate(path):
                ref = matrices["native"][i]
                for m in methods:
                    steps[i][m] = measure_error(d, matrices[m][i], ref, info["alpha"], root, inv)
                steps[i]["actual"] = measure_error(d, live[i][0], ref, info["alpha"], root, inv)
                if current["delta"]["calls"][i]["kind"] != live[i][1]:
                    raise AssertionError("replay changed the policy")
                if not np.allclose(live[i][0], matrices["delta"][i], rtol=1.0e-10, atol=1.0e-10):
                    raise AssertionError("K-only replay differs from the actual SCF exchange")
                if fine and steps[i]["delta"]["abs_K_F"] > 1.0e-9:
                    raise AssertionError("fine checkpoint was not refreshed")
        print(name, run, " ".join(f"{m}={current[m]['seconds']:.3f}" for m in methods), flush=True)
        del matrices, vals
    summary = {}
    for method in methods:
        rr = [r for r in rows if r["method"] == method]
        wall = median(r["seconds"] for r in rr)
        change = median(r["changing_s"] for r in rr)
        summary[method] = dict(
            median_s=wall,
            min_s=min(r["seconds"] for r in rr),
            max_s=max(r["seconds"] for r in rr),
            setup_s=median(r["setup_s"] for r in rr),
            changing_s=change,
            max_rel_K_F=max(st[method]["rel_K_F"] for st in steps),
            max_abs_K_F=max(st[method]["abs_K_F"] for st in steps),
            max_abs_dEx_Eh=max(abs(st[method]["dEx_Eh"]) for st in steps),
            max_fine_abs_K_F=max(st[method]["abs_K_F"] for st in steps if st["fine"]),
            max_grad_error_after_guess=max(
                st[method]["projected_grad_error"] for st in steps if st["mo_tags"]
            ),
        )
        summary[method]["vs_native"] = summary["native"]["median_s"] / wall
        summary[method]["changing_vs_native"] = summary["native"]["changing_s"] / change
    return dict(
        environment=environment(),
        name=name,
        basis=basis,
        xc=xc,
        target=target,
        xyz_sha256=digest(xyz),
        level=args.level,
        tail=args.tail,
        screen_error=args.screen_error,
        fixed_tail=args.fixed_tail,
        naux=info["naux"],
        nao=info["nao"],
        cache_MB=info["cache_MB"],
        cap_mb=args.cap_mb,
        memory=args.memory,
        warmup=args.warmup,
        repeat=args.repeat,
        accepted=info["accepted"],
        energy=info["energy"],
        update_counts=info["update_counts"],
        summary=summary,
        path=steps,
        runs=rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite", choices=("core", "basis", "s66", "large", "contacts"), default="core"
    )
    parser.add_argument("--index", type=int, nargs="+", required=True)
    parser.add_argument("--s66-dir", type=Path, default=Path("inputs"))
    parser.add_argument("--level", type=int, default=3)
    parser.add_argument("--screen-error", type=float, default=0.10)
    parser.add_argument(
        "--fixed-tail",
        action="store_true",
        help="disable tolerance scaling, compare responses at identical ranks",
    )
    parser.add_argument("--tail", type=float, default=8.0e-5)
    parser.add_argument("--cap-mb", type=float, default=384.0)
    parser.add_argument("--memory", type=int, default=850)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument("--repeat", type=int, default=4)
    parser.add_argument(
        "--difference",
        action="store_true",
        help="also time the dense signed density-difference kernel",
    )
    parser.add_argument(
        "--witness",
        action="store_true",
        help="also compare the screened and all-atom trace projectors",
    )
    parser.add_argument(
        "--collective",
        action="store_true",
        help="also compare a single protected trace with and without a residual fit",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if (
        args.repeat < 1
        or args.warmup < 0
        or any(not 1 <= i <= len(SUITES[args.suite]) for i in args.index)
    ):
        parser.error("bad repetition counts or case indices")
    lib.num_threads(1)
    args.out.mkdir(exist_ok=True, parents=True)
    with threadpool_limits(limits=1):
        for i in args.index:
            spec = SUITES[args.suite][i - 1]
            prefix = "k-global" if args.collective else "k"
            if args.fixed_tail:
                prefix += "-fixed"
            if args.screen_error != 0.10:
                prefix += f"-eps{args.screen_error:g}"
            dest = args.out / f"{prefix}-{args.suite}-{i}.json"
            if dest.exists():
                raise FileExistsError(dest)
            result = replay(spec, system(spec[0], args.s66_dir), args)
            with dest.open("x", encoding="utf8") as fp:
                json.dump(result, fp, indent=2, allow_nan=False)
                fp.write("\n")


if __name__ == "__main__":
    main()
