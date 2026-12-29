# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Directional comparisons with native moving-grid analytic gradients."""

from pathlib import Path
import argparse, json
import numpy as np
from engine import matrix
from grid2 import xc2
from validate import prepare, room
from common import setup, rks, check, exact
from pyscf import scf


def norm(a):
    return float(np.max(abs(a)))


def geometry(key):
    return setup(key)[0]


def molecular(m, xc, level, seed=None, tol=3e-10):
    room()
    mf = rks(m, xc, level)
    if seed is None:
        seed = scf.hf.init_guess_by_minao(m)
    mf.conv_tol_grad = tol
    mf.conv_tol = 2e-12
    mf.conv_tol_cpscf = 1.0e-10
    mf.kernel(dm0=seed)
    n = m.nelectron // 2
    C, V = mf.mo_coeff[:, :n], mf.mo_coeff[:, n:]
    E, F = exact(mf, C, mf.get_hcore())
    r, g = check(F, C, V)
    if not mf.converged or not r < tol * 1.1 or g <= 0:
        raise ArithmeticError(("SCF", r, g, mf.converged))
    return mf, dict(residual=r, gap=g, E=float(E))


def grad(mf):
    method = mf.nuc_grad_method()
    method.grid_response = True
    method.auxbasis_response = True
    return method.kernel().ravel()


def displaced(m, d):
    return m.set_geom_(m.atom_coords() + d.reshape(-1, 3), unit="Bohr", inplace=False)


def fixed(mf, C, d, h):
    center = xc2(mf, C)
    plus, minus = (
        xc2(rks(displaced(mf.mol, i * h * d), mf.xc, mf.grids.level), C, second=False)
        for i in (+1, -1)
    )

    def deriv(k):
        return (plus[k] - minus[k]) / (2 * h)

    return dict(
        energy=abs(deriv("energy") - d @ center["gradient"]),
        gradient=norm(deriv("gradient") - center["hessian"] @ d),
        action=norm(deriv("vc") - np.einsum("a,aij->ij", d, center["dvc"])),
    )


def test(key, fun, level, step):
    m = geometry(key)
    mf, info = molecular(m, fun, level)
    rng = np.random.default_rng(3107)
    d = rng.normal(size=m.natm * 3)
    d /= np.linalg.norm(d)
    n = m.nelectron // 2
    fx = fixed(mf, mf.mo_coeff[:, :n], d, step)
    print(key, fun, level, "fixed", fx, flush=True)
    H, stats = matrix(mf)
    seed = mf.make_rdm1()

    def deriv(t):
        obj, _ = molecular(displaced(m, d * t), fun, level, seed)
        return grad(obj)

    y = (deriv(step) - deriv(-step)) / (2 * step)
    z = H @ d
    rec = dict(
        case=key,
        xc=fun,
        level=level,
        h=step,
        fixed=fx,
        info=info,
        stats=stats,
        gradient_diff=norm(y - z),
        direction=d.tolist(),
        reference=y.tolist(),
        image=z.tolist(),
        passed=bool(max(fx.values()) <= 1.0e-5 and norm(y - z) <= 1.0e-5),
    )
    print(
        "action",
        rec["gradient_diff"],
        "translation",
        stats["translation"],
        "residual",
        stats["residual"],
        "seconds",
        stats["wall"],
        "pass",
        rec["passed"],
        flush=True,
    )
    return rec


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", default="formaldehyde")
    p.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--step", type=float, default=3e-4)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    rows = [test(a.case, f, a.level, a.step) for f in a.xc]
    if a.save:
        a.save.parent.mkdir(exist_ok=True, parents=True)
        with a.save.open("x", encoding="utf8", newline="\n") as f:
            f.write(
                json.dumps(rows, default=lambda x: x.item(), allow_nan=False, indent=2)
                + "\n"
            )
    if not all(z["passed"] for z in rows):
        raise ArithmeticError("Numerical target missed")
