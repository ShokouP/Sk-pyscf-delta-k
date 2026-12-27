"""Closed-shell hybrid DFT with native fine-grid acceptance."""

from time import perf_counter

import numpy as np
from pyscf import dft

from .exchange import DeltaK, dot

FUNCTIONALS = ("PBE0", "B3LYP", "M06-2X", "CAM-B3LYP", "WB97X")


def frozen_bounds(grad, gap):
    """One frozen-Fock diagonalization, with grad = 2 ||F_vo||_F.

    Returns exact-arithmetic formulae evaluated on floating-point diagnostics.
    They concern the present Hermitian F and do not bound changes in F[D].
    """
    if not (np.isfinite(grad) and np.isfinite(gap) and grad >= 0 and gap > 0):
        raise ValueError("need a finite nonnegative gradient and a positive block gap")
    return dict(
        projector_F=float(grad / (np.sqrt(2.0) * gap)),
        sin_theta_max=float(min(1.0, grad / (2.0 * gap))),
        linear_drop_Eh=float(grad * (grad / (2.0 * gap))),
    )


def solve(
    mol,
    xc="PBE0",
    *,
    method="delta",
    level=3,
    cheap=0,
    grad=1.0e-5,
    defect=1.0e-7,
    steps=2,
    dm0=None,
    auxbasis=None,
    tail=8.0e-5,
    cap_mb=384,
    memory=850,
    trace=None,
    screen_error=0.10,
    target="df",
):
    """Return (JSON-compatible diagnostics, spin-summed float64 AO density).

    method='native' does full-grid RKS. 'grid' is a two-grid first-order
    correction with native J/K. 'mixed' rebuilds K in FP32 on the coarse grid.
    'delta' enables rank-adaptive updates as well. Fine checks and fallback use
    PySCF's original kernels. target='df' uses DF-JK, target='eri' conventional
    four-center J/K. trace, if supplied, receives each density and
    exchange matrix for diagnostics outside the timing runs. This is the
    unscaled K for a global hybrid and the weighted sum for range separation.
    """
    if mol.spin or mol.nelectron % 2 or not (0 < mol.nelectron // 2 < mol.nao_nr()):
        raise ValueError("need a closed-shell molecule with at least one virtual orbital")
    xc = xc.upper()
    if xc not in FUNCTIONALS:
        raise ValueError("supported hybrids: " + ", ".join(FUNCTIONALS))
    if method not in {
        "native",
        "grid",
        "mixed",
        "delta",
        "witness",
        "all_traces",
        "collective",
        "one_trace",
    }:
        raise ValueError("unknown method")
    if target not in {"df", "eri"}:
        raise ValueError("unknown target, choose df or eri")
    if not (isinstance(level, int) and isinstance(cheap, int) and 0 <= cheap < level <= 9):
        raise ValueError("require 0 <= cheap < level <= 9")
    if not (
        0 < grad < 1
        and 0 < defect < 1
        and isinstance(steps, int)
        and 1 <= steps <= 6
        and 0 <= tail < 0.2
        and 0 <= screen_error < 1
        and cap_mb >= 0
        and memory > 0
    ):
        raise ValueError("invalid precision, budget or number of corrections")
    start = perf_counter()
    fitted = dft.RKS(mol, xc=xc).density_fit(auxbasis=auxbasis)
    mf = fitted if target == "df" else dft.RKS(mol, xc=xc)
    mf.verbose, mf.chkfile, mf.max_memory = 0, None, memory
    fitted.max_memory = fitted.with_df.max_memory = memory
    fitted.chkfile = None
    mf.max_cycle, mf.conv_check, mf.small_rho_cutoff = 60, False, 0.0
    mf.direct_scf = target == "eri"
    fine, coarse = mf.grids, dft.gen_grid.Grids(mol)
    fine.level, coarse.level = level, cheap
    h = mf.get_hcore(mol)
    original, native_jk = mf.get_veff, mf.get_jk
    df_jk = fitted.get_jk
    omega_lr, long_fraction, alpha = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
    if alpha <= 0 or (omega_lr and (long_fraction <= 0 or omega_lr <= 0)):
        raise ValueError("unsupported exchange coefficients")
    history, last = [], {}
    cache, failed = None, None
    lr_cache, lr_failed = None, None
    tol = tail
    accelerated = method in ("delta", "mixed", "witness", "all_traces", "collective", "one_trace")
    work = dict(
        fine_calls=0,
        coarse_calls=0,
        fine_s=0.0,
        coarse_s=0.0,
        jk_s=0.0,
        native_jk_calls=0,
        ri_anchor_calls=0,
        factor_s=0.0,
        correction_round_F=0.0,
    )

    def get_jk(mol=None, dm=None, hermi=1, with_j=True, with_k=True, omega=None):
        nonlocal cache, accelerated, failed, lr_cache, lr_failed
        t0 = perf_counter()
        is_lr = omega is not None and omega_lr > 0 and omega == omega_lr
        if not (
            with_k
            and hermi == 1
            and dm.ndim == 2
            and ((omega is None and with_j) or (is_lr and not with_j))
        ):
            raise ValueError("unexpected J/K contraction in molecular RKS")
        on_fine = mf.grids is fine
        if is_lr:
            if accelerated and not on_fine and lr_cache is None and lr_failed is None:
                try:
                    with fitted.with_df.range_coulomb(omega_lr) as lr_df:
                        if lr_df._cderi is None:
                            lr_df.build()
                        groups = (
                            mol.aoslice_by_atom()[:, 2:] if cache.protected is not None else None
                        )
                        lr_cache = DeltaK(
                            lr_df._cderi,
                            mf.get_ovlp(),
                            cap_mb=cap_mb - cache.mb,
                            policy=cache.policy,
                            screen_error=screen_error,
                            groups=groups,
                        )
                except (MemoryError, ValueError) as exc:
                    lr_failed = str(exc)
            if lr_cache is not None and not on_fine:
                k = lr_cache.update(dm, tol)
            else:
                k = (native_jk if on_fine else df_jk)(mol, dm, 1, False, True, omega)[1]
                if lr_cache is not None and target == "df" and on_fine:
                    lr_cache.anchor(dm, k)
            work["jk_s"] += perf_counter() - t0
            return None, k
        if accelerated and not on_fine and cache is None:
            if fitted.with_df._cderi is None:
                fitted.with_df.build()
                work["factor_s"] = perf_counter() - t0
            try:
                policy = {"delta": "incremental", "mixed": "rebuild"}.get(method, method)
                groups = (
                    mol.aoslice_by_atom()[:, 2:] if method in ("witness", "all_traces") else None
                )
                cache = DeltaK(
                    fitted.with_df._cderi,
                    mf.get_ovlp(),
                    cap_mb=cap_mb,
                    policy=policy,
                    screen_error=screen_error,
                    groups=groups,
                )
            except (MemoryError, ValueError) as exc:
                failed = str(exc)
                accelerated = False
        if accelerated and not on_fine:
            j = df_jk(mol, dm, hermi, True, False)[0]
            k = cache.update(dm, tol)
            kind = cache.log[-1]["kind"]
        else:
            j, k = (native_jk if on_fine else df_jk)(mol, dm, hermi, True, True)
            work["native_jk_calls"] += 1
            kind = "native"
            if cache is not None and on_fine and target == "df":
                cache.anchor(dm, k)
        work["jk_s"] += perf_counter() - t0
        last["kind"] = kind
        return j, k  # PySCF scales K in place; cache never aliases it.

    def potential(*args, **kwargs):
        t0 = perf_counter()
        v = original(*args, **kwargs)
        dm = args[1] if len(args) >= 2 else kwargs["dm"]
        typ = "fine" if mf.grids is fine else "coarse"
        work[typ + "_calls"] += 1
        if trace is not None:
            trace(
                dm, v.vk.copy() if omega_lr else v.vk / alpha, last["kind"], mf.grids is fine, tol
            )
        # Extract the semilocal energy before any trial-only energy correction.
        v.semilocal = float(v.exc + 0.25 * dot(dm, v.vk))
        if accelerated and mf.grids is coarse:
            # Trapezoidal exchange work is exact for the linear map K.
            # Use it for trial convergence to avoid O(||D||*roundoff) jitter.
            raw_ex = -0.25 * dot(dm, v.vk)
            if "prev_d" in last:
                raw_ex = last["prev_ex"] - 0.25 * dot(dm - last["prev_d"], v.vk + last["prev_vk"])
                v.exc = v.semilocal + raw_ex
            last.update(prev_d=np.asarray(dm).copy(), prev_vk=v.vk, prev_ex=raw_ex)
        last["v"] = v
        work[typ + "_s"] += perf_counter() - t0
        return v

    def run(grid, seed, correction=None, loose=False):
        nonlocal tol
        mf.grids = grid
        mf.direct_scf = grid is fine and target == "eri"
        mf.get_hcore = lambda mol=None: h if correction is None else h + correction
        mf.conv_tol = 1.0e-8 if loose else min(1.0e-9, 10 * grad**2)
        mf.conv_tol_grad = 3.0e-5 if loose else grad
        tol = 5 * tail if loose else tail
        if correction is not None:
            mf.conv_tol_grad *= 0.15
            mf.conv_tol *= 0.01
        last.clear()
        mf.kernel(dm0=seed)
        history.append(
            dict(
                stage="native" if grid is fine else "start" if correction is None else "match",
                cycles=int(mf.cycles),
                converged=bool(mf.converged),
            )
        )
        return mf.make_rdm1(), last["v"]

    def check(d, v):
        c, occ = mf.mo_coeff, mf.mo_occ
        f = h + v
        m = c.T @ f @ c
        ix, ax = occ > 0, occ == 0
        gap = float(
            np.linalg.eigvalsh(m[np.ix_(ax, ax)])[0] - np.linalg.eigvalsh(m[np.ix_(ix, ix)])[-1]
        )
        res = float(np.linalg.norm(mf.get_grad(c, occ, f)))
        return float(mf.energy_tot(dm=d, h1e=h, vhf=v)), res, gap

    def finish(d, values, accepted):
        en, res, gap = values
        if not np.isfinite(values).all() or res > grad or gap <= 0 or not mf.converged:
            raise ArithmeticError(f"fine-grid solution rejected E={en}, ||g||={res}, gap={gap}")
        info = dict(
            method=method,
            target=target,
            accepted=accepted,
            xc=xc,
            alpha=float(alpha),
            energy=en,
            grad=res,
            gap=gap,
            frozen_fock=frozen_bounds(res, gap),
            nao=mol.nao_nr(),
            level=level,
            cheap=cheap,
            auxbasis=fitted.with_df.auxbasis if target == "df" or method != "native" else None,
            fine_backend=(
                "df" if target == "df" else "incore" if mf._eri is not None else "direct"
            ),
            fine_points=len(fine.weights),
            stages=history,
            coarse_points=0 if coarse.weights is None else len(coarse.weights),
            disabled_reason=failed,
            **work,
        )
        if cache is not None:
            info.update(
                update_counts=dict(cache.counts),
                setup_s=cache.setup_s,
                cache_MB=cache.mb,
                naux=cache.p,
                steps=cache.log,
                overlap_condition=getattr(cache, "condition", None),
            )
            if cache.protected is not None:
                info["witness"] = cache.protected.report
        if omega_lr:
            info.update(
                omega=float(omega_lr),
                long_fraction=float(long_fraction),
                lr_disabled_reason=lr_failed,
            )
            if lr_cache is not None:
                info.update(
                    lr_update_counts=dict(lr_cache.counts),
                    lr_cache_MB=lr_cache.mb,
                    lr_setup_s=lr_cache.setup_s,
                    lr_steps=lr_cache.log,
                )
        info["seconds"] = perf_counter() - start
        return info, np.asarray(d)

    mf.get_jk, mf.get_veff = get_jk, potential
    try:
        seed = dm0
        if method != "native":
            d, vc = run(coarse, seed, loose=True)
            if mf.converged:
                seed = d
                q, offset = None, 0.0
                for i in range(steps + 1):
                    mf.grids = fine
                    mf.direct_scf = target == "eri"
                    vf = potential(mol, d)
                    vals = check(d, vf)
                    rec = history[-1]
                    rec.update(fine_energy=vals[0], fine_grad=vals[1], fine_gap=vals[2])
                    # Strip all approximate trial JK errors from the grid
                    # difference. For four-center targets add the exact minus
                    # DF operator, matching its quadratic energy at this anchor.
                    diff = vf.semilocal - vc.semilocal
                    djk = 0.0
                    if target == "eri":
                        tic = perf_counter()
                        if accelerated:
                            jri, kri = df_jk(mol, d, 1, True, True)
                            cache.anchor(d, kri)
                            vkri = alpha * kri
                            if omega_lr:
                                klr = df_jk(mol, d, 1, False, True, omega_lr)[1]
                                if lr_cache is not None:
                                    lr_cache.anchor(d, klr)
                                vkri += (long_fraction - alpha) * klr
                            work["ri_anchor_calls"] += 1
                        else:
                            jri, vkri = vc.vj, vc.vk
                        djk = (vf.vj - jri) - 0.5 * (vf.vk - vkri)
                        diff += 0.5 * dot(d, djk)
                        work["jk_s"] += perf_counter() - tic
                    if q is not None:
                        err = abs(diff - offset - dot(q, d))
                        rec["defect"] = err
                        if err <= defect and vals[1] <= grad and vals[2] > 0:
                            return finish(d, vals, "matched")
                    if i == steps:
                        break
                    delta = (
                        np.asarray(vf)
                        - np.asarray(vc)
                        + 0.5 * (vf.vk - vc.vk)
                        - (vf.vj - vc.vj)
                        + djk
                    )
                    delta = 0.5 * (delta + delta.T)
                    q = delta.astype(np.float32).astype(np.float64)
                    if not np.isfinite(q).all():
                        break
                    work["correction_round_F"] = float(np.linalg.norm(delta - q))
                    offset = diff - dot(q, d)
                    d, vc = run(coarse, d, q)
                    if not mf.converged:
                        break
                    seed = d
        d, v = run(fine, seed)
        return finish(d, check(d, v), "native" if method == "native" else "fallback")
    finally:
        del mf.get_veff, mf.get_jk
        if "get_hcore" in mf.__dict__:
            del mf.get_hcore
