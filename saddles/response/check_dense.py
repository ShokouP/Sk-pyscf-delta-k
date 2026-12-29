# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Numerical checks of the MO response and its variational correction."""

import argparse
from pathlib import Path
import numpy as np
import scipy.linalg as la
from full import molecule, prepare, molecular, write, norm, configuration
from dense import dense, native_action, propose, rhs, residual
from many import solve
from engine import variational, reference_partial, native_response


def toy():
    rng = np.random.default_rng(819)
    records = {}
    n, o = 8, 3
    A = rng.standard_normal((n * o, n * o))
    A = A.T @ A / (n * o) + np.eye(n * o)
    B = rng.standard_normal((9, n, o))
    B[0] = 0.0
    B[2] *= 1e-4
    for typ, tol in [(np.float32, 1e-6), (np.float64, 1e-11)]:

        def apply(x):
            assert x.dtype == typ
            return (x.reshape(len(x), -1) @ A.astype(typ)).reshape(x.shape)

        X, stats = solve(apply, B, A.diagonal().reshape(n, o), tol, 50, typ)
        err = norm(X.reshape(len(X), -1) @ A - B.reshape(len(X), -1))
        assert not stats["fallback"] and stats["iterations"][0] == 0
        assert all(
            i >= j for i, j in zip(stats["batch_sizes"], stats["batch_sizes"][1:])
        )
        assert err <= max(5 * tol, 1e-10)
        records[np.dtype(typ).name] = dict(error=err, info=stats)
    a = np.array([[1], [-1]], dtype=np.float32)
    b = np.eye(2, dtype=np.float32).reshape(2, 2, 1)
    x, f = solve(lambda u: a * u, b, abs(a), 1e-6)
    assert (
        f["fallback"]
        and f["failed"] == [1]
        and f["status"][1] == "nonpositive_curvature"
    )
    assert np.array_equal(x[0], b[0]) and norm(x[1]) == 0
    _, g = solve(lambda z: np.full_like(z, np.nan), b, abs(a), 1e-6)
    assert g["status"] == ["nonfinite_action"] * 2
    records.update(curvature=f, nan=g)
    return records


def run(key, xc, level):
    m = molecule(key)
    mf, info = molecular(m, xc, level)
    C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ
    no = int(sum(occ > 0))
    H, F, S, stats = reference_partial(mf)
    dims = F.shape

    def op(A, U):
        return (U.reshape(len(U), -1) @ A.T).reshape(U.shape)

    A, details = dense(mf, C, no, None, np.float64)
    U32, single = dense(mf, C, no, None, np.float32)
    k = len(A)
    if k > 750:
        raise ValueError("Select a small molecule")
    Y = native_action(mf, C, occ)
    rng = np.random.default_rng(1709)
    R = rng.normal(size=(5, *dims[1:]))
    R /= np.linalg.norm(R.reshape(len(R), -1), axis=1)[:, None, None]
    R[1, no:] = 0
    R[2, :no] = 0
    R[3, no:] = 0
    R[3, :no] -= R[3, :no].T.copy()
    nat = Y(R)
    err64 = norm(op(A, R) - nat)
    err32 = norm(op(U32, R) - nat)
    print(key, xc, level, dims, err64, err32, flush=True)
    diag, b = rhs(e, F, S)
    trueX, T, _ = propose(A, e, F, S)
    trueY = op(A, trueX)
    H0 = variational(e, occ, F, S, trueX, trueY)[0]
    q = no * no
    B = A[q:, q:] + np.diag(diag.ravel())
    spectrum = np.linalg.eigvalsh(B)
    trial = {}
    targets = [0.01, 0.001, 0.0001]
    for name in [
        "fp32",
        "full",
        *["cg" + str(t) for t in targets],
        "native-1e-3",
        "native-1e-10",
    ]:
        if name.startswith("native"):
            tmp, y, solver = native_response(
                mf, C, e, occ, F, S, float(name.split("-", 1)[1])
            )
        else:
            a = A if name == "full" else U32
            tol = float(name[2:]) if name.startswith("cg") else None
            tmp, _, solver = propose(a, e, F, S, tol, np.float32)
            y = Y(tmp)
        # Use the *same* action in the reference and the tested identity.
        model = op(A, tmp)
        X = tmp[:, no:]
        corr, check, raw = variational(e, occ, F, S, tmp, model)
        rr = residual(tmp, model, diag, b).reshape(len(X), -1)
        theory = 4 * rr @ la.cho_solve(T, rr.T)
        observed = norm(corr - H0 - theory)
        checked, policy, projected = variational(e, occ, F, S, tmp, y)
        result = dict(
            verified=norm(checked - H0),
            uncorrected=norm(projected - H0),
            linear=norm(raw - H0),
            quadratic=norm(corr - H0),
            solver=solver,
            matched=policy,
            check=check,
            theorem_difference=observed,
            predicted=norm(theory),
            action=norm(model - y),
        )
        if name == "fp32":
            result["unverified_fp32"] = norm(
                variational(e, occ, F, S, tmp, op(U32, tmp))[0] - H0
            )
        trial[name] = result
        print(
            name,
            "R",
            round(policy["residual"], 9),
            "raw",
            result["uncorrected"],
            "corrected",
            result["verified"],
            "identity",
            observed,
            flush=True,
        )
    success = (
        err64 < 1e-8
        and err32 < 5e-5
        and spectrum[0] > 0
        and max(x["theorem_difference"] for x in trial.values()) < 1e-10
        and trial["fp32"]["verified"] < 1e-6
        and trial["native-1e-10"]["verified"] < 1e-6
    )
    return dict(
        case=configuration(m, key, xc, level, None, 3e-10),
        orbitals=info,
        stats=stats,
        partial_norm=norm(H),
        details=details,
        single=single,
        minimum=spectrum[0],
        maximum=spectrum[-1],
        difference64=err64,
        difference32=err32,
        trial=trial,
        passed=bool(success),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", default="formaldehyde")
    p.add_argument("--xc", nargs="*", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    s = toy()
    print("CG tests", s["float32"]["error"], s["float64"]["error"], flush=True)
    rows = [run(a.case, x, a.level) for x in a.xc]
    if a.save:
        write(a.save, dict(synthetic=s, cases=rows))
    if not all(r["passed"] for r in rows):
        raise ArithmeticError("Validation targets missed")
