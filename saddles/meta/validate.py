# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Small tests against an independent native Fock matrix and nuclear gradient."""

import argparse
from pathlib import Path
import sys
import json
import numpy as np
from fifth import (
    TauGrid,
    Start,
    Response,
    ROOT,
    xc,
    joint,
    features,
    variation,
    pull,
)
from common import rks, exact, converged, check, setup
from terminal import stationary
from linear import rotate, semicanonical
import os
import psutil
from pyscf import scf, gto, lib


def prepare():
    if not __debug__ or lib.num_threads() != 1:
        raise RuntimeError("Use one worker with assertions enabled")
    proc = psutil.Process()
    if hasattr(psutil, "BELOW_NORMAL_PRIORITY_CLASS"):
        proc.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    core = int(os.environ.get("SK_CORE", "-1"))
    if core >= 0:
        proc.cpu_affinity([core])
        assert proc.cpu_affinity() == [core]
    room()


def room():
    if psutil.virtual_memory().available < 4000 * 1024**2:
        raise MemoryError("Insufficient shared memory")


def system(key, directory, level=3):
    if key != "phno2":
        return setup(key)[0]
    if directory is None:
        raise ValueError("Supply the pinned oxygen data directory")
    sys.path.insert(0, str(ROOT.parent / "local"))
    import oxygen

    _, x, _, _, _, _ = oxygen.read(directory, "phno2")
    raw = (
        (directory / "phno2.hess")
        .read_text(encoding="ascii")
        .split("$atoms")[-1]
        .strip()
        .splitlines()
    )
    sym = [t.split()[0] for t in raw[1 : len(x) + 1]]
    return gto.M(
        atom=list(zip(sym, x, strict=True)),
        unit="Bohr",
        basis="6-31g**",
        verbose=0,
        max_memory=1100,
    )


def synthetic():
    rng = np.random.default_rng(29551)
    P = rng.normal(size=(4, 35, 13))
    U = rng.normal(size=P.shape)
    w = rng.normal(size=(5, 35))
    v = variation(P, U)
    assert abs((v * w).sum() - 4 * (U * pull(w, P)).sum()) < 1e-11
    assert np.max(abs(0.5 * (features(P + U) - features(P - U)) - v)) < 1e-12


def test(mol, fun, level):
    mf = rks(mol, fun, level)
    C, V = converged(mf, scf.hf.init_guess_by_minao(mol))
    h = mf.get_hcore()
    e, f = exact(mf, C, h)
    r, g = check(f, C, V)
    assert r <= 3e-9 and g > 0
    G = stationary(mf, C, V, f)
    e2, f2, g2, stats = joint(mf, C, h)
    ex, a, b, n = xc(mf, C, "occupied")
    ed, c, d, k = xc(mf, C, "dense")
    assert n == k

    def norm(X):
        return float(np.max(abs(X)))

    out = dict(
        xc=fun,
        level=level,
        residual=r,
        gap=g,
        energy_error=abs(e2 - e),
        fock_max=norm(f2 - f),
        grad_max=norm(g2 - G),
        xc_occ=norm(a - c @ C),
        xc_grad=norm(b - d),
        xc_energy=abs(ex - ed),
        sum_grad=norm(g2.sum(axis=0)),
    )
    grid = TauGrid(mf)
    init = Start(mf, grid)
    U, V, den, rhs = semicanonical(C, V, f)
    y = np.random.default_rng(416).normal(size=den.shape)
    y /= np.linalg.norm(y)
    act = Response(grid, init.cache.b, U, V, den)
    # With the denominator removed, compare the complete electron response
    # at fixed outer orbitals to a native finite difference on the same grid.
    z = act.apply(y) - den * y
    w = mf.grids
    mf.grids = grid.native

    def at(t):
        u, _ = rotate(U, V, y * t)
        return V.T @ exact(mf, u, h)[1] @ U

    try:
        l = 1e-5
        val = (at(l) - at(-l)) / (2 * l)
    finally:
        mf.grids = w
    out["response_rms_relative"] = float(np.linalg.norm(z - val) / np.linalg.norm(val))
    out["response_max"] = norm(z - val)
    out["passed"] = bool(
        out["energy_error"] < 1e-8
        and out["fock_max"] < 1e-8
        and out["grad_max"] < 1e-7
        and out["xc_occ"] < 1e-9
        and out["response_rms_relative"] < 1e-4
    )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xc", nargs="+", default=["M06-2X", "TPSSh"])
    p.add_argument("--system", default="formaldehyde")
    p.add_argument("--inputs", type=Path)
    p.add_argument("--level", type=int, default=3)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    synthetic()
    cases = []
    for fun in a.xc:
        out = test(system(a.system, a.inputs), fun, a.level)
        print(json.dumps(out, allow_nan=False), flush=True)
        cases.append(out)
    if a.save:
        a.save.parent.mkdir(exist_ok=True, parents=True)
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(
                json.dumps(dict(system=a.system, cases=cases), allow_nan=False) + "\n"
            )
    if not all(d["passed"] for d in cases):
        raise ArithmeticError("Validation threshold missed")
