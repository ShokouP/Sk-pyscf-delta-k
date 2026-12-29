# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Explicit CPHF residual check for canonical, restricted MP2 analytic gradients.
This process runs serially. Temporary PySCF module bindings are restored on exit.
"""

from types import SimpleNamespace
from pathlib import Path
from time import perf_counter
import argparse
import json
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres
from pyscf import lib
from pyscf.grad import mp2 as grad_mp2
import mp_control as driver
from system_d3 import prepare, ROOT, OUT, read, save, meta as version


def solve_with_check(fvind, mo_energy, mo_occ, h1, s1=None, *, record, **kw):
    # One static, real perturbation with no overlap response. The AO response
    # and the inhomogeneous term come from the host analytic-gradient driver.
    assert s1 is None and not kw.get("hermi", False) and kw.get("level_shift", 0) == 0
    gap = mo_energy[mo_occ == 0, None] - mo_energy[None, mo_occ > 0]
    assert h1.shape == gap.shape and np.isrealobj(h1) and gap.min() > 0
    b = -h1 / gap
    record["calls"] = 0

    def action(v):
        record["calls"] += 1
        x = v.reshape(gap.shape)
        return (x + np.asarray(fvind(x)).reshape(x.shape) / gap).ravel()

    op = LinearOperator((h1.size, h1.size), matvec=action, dtype=float)
    x, info = gmres(op, b.ravel(), restart=32, maxiter=6, rtol=0.0, atol=3e-12)
    res = (action(x) - b.ravel()).reshape(gap.shape)
    scaled = float(np.linalg.norm(res))
    record.update(
        preconditioned=scaled,
        unscaled=float(np.linalg.norm(gap * res)),
        rhs=float(np.linalg.norm(b)),
        status=int(info),
    )
    if info or not scaled < 1e-10:
        raise ArithmeticError(("response check", record))
    return x.reshape(h1.shape), None


def evaluate(d, x):
    rec = {}

    def checked(*args, **kw):
        return solve_with_check(*args, record=rec, **kw)

    with lib.temporary_env(grad_mp2, cphf=SimpleNamespace(solve=checked)):
        pt = standard(d, x)
    assert rec.get("status") == 0
    pt["response"] = rec
    return pt


standard = driver.gradient


def meta(*names):
    return version(*names, "mp_response.py")


def repeat(source, name, method):
    # A fixed geometry re-evaluation changes only the orbital response solve.
    tag = name + "-mp2-" + method
    path = f"centres/{tag}.json"
    seed = json.loads((source / path).read_bytes())
    if (OUT / path).exists():
        ans = read(path)
        assert ans["xyz"] == seed["xyz"] and ans["meta"] == meta("mp_control.py")
        return ans
    tic = perf_counter()
    model = seed["model"]
    obs = evaluate(model, np.array(seed["xyz"]))
    val = dict(
        **obs,
        x=seed["solution"]["x"],
        proj=np.einsum("ijk,jk->i", model["coords"], obs["G"]),
    )
    ans = dict(
        meta=meta("mp_control.py"),
        model=model,
        xyz=seed["xyz"],
        solution=val,
        stationary=bool(val["maxG"] <= 1e-5),
        seconds=perf_counter() - tic,
        reoptimized=False,
    )
    save(path, ans)
    return read(path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("method", choices=driver.BASIS)
    p.add_argument("names", nargs="+", choices=driver.NAMES)
    p.add_argument("--inputs", type=Path, default=ROOT / "transfer")
    p.add_argument("--fixed", type=Path)
    p.add_argument("--stencil", choices=["centres", "packed", "cart"], default="packed")
    a = p.parse_args()
    prepare()
    with lib.temporary_env(driver, gradient=evaluate, meta=meta):
        for name in a.names:
            c = (
                repeat(a.fixed, name, a.method)
                if a.fixed
                else driver.center(a.inputs, a.method, name)
            )
            if not c["stationary"]:
                raise ArithmeticError("Stationarity screen failed")
            if a.stencil != "centres":
                driver.sample(c, a.stencil)
