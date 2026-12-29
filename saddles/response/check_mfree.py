# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Numerical comparisons of matrix-free and native induced potentials at the same grid."""

import argparse
import numpy as np
from pathlib import Path
from full import molecular, molecule, prepare, write, norm
from dense import native_action
from mfree import Approx


def test(key, f, level, seed):
    mol = molecule(key)
    mf, info = molecular(mol, f, level)
    C, occ = mf.mo_coeff, mf.mo_occ
    n = C.shape[1]
    no = int(sum(occ > 0))
    U = np.random.default_rng(seed).normal(size=(8, n, no))
    U /= np.linalg.norm(U.reshape(len(U), -1), axis=1)[:, None, None]
    U[0, no:] = 0
    U[1, :no] = 0
    U[2, no:] = 0
    U[2, :no] -= U[2, :no].T.copy()
    U[3] = 0
    expected = native_action(mf, C, occ)(U)
    checks = []
    for dt in (np.float64, np.float32):
        P = mf.with_df.get_naoaux()
        packed_MB = P * n * (n + 1) * np.dtype(dt).itemsize / 2e6
        for cap in [120.0, 1.05 * packed_MB, 0.0]:
            q = Approx(mf, C, no, level=level, dtype=dt, cap_mb=cap)
            probe = U.astype(dt)
            actual = q.apply(probe)
            assert (
                actual.dtype == dt
                and actual.shape == U.shape
                and norm(probe - U.astype(dt)) == 0
            )
            assert q.stats["cache_MB"] <= cap + 1.0e-10
            delta = norm(actual - expected)
            part = norm(q.apply(probe[:3]) - actual[:3])
            passed = bool(max(delta, part) < (1e-8 if dt == np.float64 else 5e-5))
            checks.append(
                dict(
                    maximum=delta,
                    repeated=part,
                    settings=q.stats,
                    cap=cap,
                    passed=passed,
                )
            )
            print(
                key,
                f,
                level,
                q.stats["precision"],
                q.stats["df_cache"],
                delta,
                part,
                passed,
                flush=True,
            )
    return dict(
        key=key,
        xc=f,
        level=level,
        info=info,
        tests=checks,
        passed=all(t["passed"] for t in checks),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", default="formaldehyde")
    p.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--save", type=Path)
    p.add_argument("--seed", type=int, default=61562)
    a = p.parse_args()
    prepare()
    data = [test(a.case, x, a.level, a.seed) for x in a.xc]
    if a.save:
        write(a.save, dict(seed=a.seed, results=data))
    if not all(x["passed"] for x in data):
        raise ArithmeticError("Action mismatch")
