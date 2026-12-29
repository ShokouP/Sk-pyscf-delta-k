# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Frozen-core canonical MP2 controls at newly optimized stationary points.
Input centers give initial coordinates only. No RI, DFT integration grid, or GPU.
"""

import argparse
import gc
import json
from time import perf_counter
from pathlib import Path
import numpy as np
from scipy.optimize import root
from pyscf import gto, scf, mp
from system_d3 import OUT, ROOT, BOHR, available, prepare, meta, read, save
from transfer_ops import design, reconstruct

BASIS = {
    "6d": ("6-31++g**", True),
    "5d": ("6-31++g**", False),
    "svpd": ("def2-svpd", False),
}
FROZEN = {"H": 0, "C": 1, "F": 1, "Cl": 5, "Br": 14}
NAMES = ["ch3cl", "fch3cl", "ch3br", "fch3br", "clch3br"]


def gradient(d, x):
    gc.collect()
    available()
    t = perf_counter()
    mol = gto.M(
        atom=list(zip(d["symbols"], x, strict=True)),
        unit="Bohr",
        charge=d["charge"],
        spin=0,
        basis=d["basis"],
        cart=d["cartesian_d"],
        symmetry=False,
        max_memory=1000,
        verbose=0,
    )
    assert not mol.has_ecp()
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.conv_tol_grad = 3e-10
    mf.direct_scf_tol = 1.0e-14
    mf.max_cycle = 100
    mf.chkfile = None
    mf.kernel()

    def residual(m):
        v = m.mo_coeff
        f = m.get_hcore() + m.get_veff(dm=m.make_rdm1())
        z = v.T @ f @ v
        n = mol.nelectron // 2
        return np.linalg.norm(z[n:, :n]), np.min(
            np.linalg.eigvalsh(z[n:, n:])
        ) - np.max(np.linalg.eigvalsh(z[:n, :n]))

    r, g = residual(mf)
    fallback = False
    if r > 3e-9 or not mf.converged:
        dm = mf.make_rdm1()
        mf.kernel(dm0=dm)
        r, g = residual(mf)
        fallback = True
    if not (mf.converged and r <= 3e-9 and g > 0):
        raise ArithmeticError(("RHF residual or gap", r, g))
    nf = d["frozen"]
    assert 0 < nf < mol.nelectron // 2
    obj = mp.MP2(mf, frozen=nf)
    obj.kernel()
    G = obj.nuc_grad_method().kernel()
    if not np.isfinite(G).all() or not np.isfinite(obj.e_tot) or obj.e_corr >= 0:
        raise ArithmeticError("MP2 energy or derivative")
    return dict(
        energy=obj.e_tot,
        hf=mf.e_tot,
        corr=obj.e_corr,
        residual=r,
        gap=g,
        restarted=fallback,
        G=G,
        maxG=np.max(abs(G)),
        nao=mol.nao,
        electrons=mol.nelectron,
        seconds=perf_counter() - t,
    )


def center(inputs, method, name):
    if method != "svpd" and "br" in name:
        raise ValueError("Only def2-SVPD was planned for bromides")
    tag = name + "-mp2-" + method
    src = inputs / "centres" / (name + "-vert-svpd.json")
    seed = json.loads(src.read_bytes())
    a = seed["model"]
    d = {
        k: a[k] for k in ["symbols", "charge", "mass", "coords", "axes", "orientation"]
    }
    d.update(
        tag=tag,
        method="MP2",
        basis=BASIS[method][0],
        cartesian_d=BASIS[method][1],
        frozen=sum(FROZEN[s] for s in a["symbols"]),
        start=seed["solution"]["x"],
    )
    path = f"centres/{tag}.json"
    if (OUT / path).exists():
        ans = read(path)
        assert ans["model"] == d and ans["meta"] == meta("mp_control.py")
        return ans
    calls = {}
    tic = perf_counter()
    mat = np.asarray(d["coords"])

    def xyz(t):
        return np.einsum("ijk,i->jk", mat, t)

    def visit(t):
        k = t.tobytes()
        if k not in calls:
            val = gradient(d, xyz(t))
            calls[k] = dict(
                **val, x=t.copy(), proj=np.einsum("ijk,jk->i", mat, val["G"])
            )
            print(
                tag,
                len(calls),
                np.round(t * BOHR, 7),
                round(val["maxG"], 10),
                round(val["seconds"], 2),
                flush=True,
            )
        return calls[k]["proj"]

    sol = root(
        visit,
        np.array(d["start"]),
        method="hybr",
        options={"xtol": 2e-7, "eps": 1e-8, "maxfev": 30},
    )
    visit(sol.x)
    last = calls[sol.x.tobytes()]
    ans = dict(
        meta=meta("mp_control.py"),
        model=d,
        solution=last,
        trace=list(calls.values()),
        xyz=xyz(sol.x),
        stationary=bool(last["maxG"] <= 1e-5),
        solver_success=bool(sol.success),
        seconds=perf_counter() - tic,
        message=sol.message,
    )
    save(path, ans)
    return read(path)


def sample(c, kind, h=0.003):
    d = c["model"]
    tag = d["tag"]
    assert c["stationary"] and c["solution"]["maxG"] <= 1e-5
    x = np.array(c["xyz"])
    version = meta("mp_control.py", "transfer_ops.py", "frame_ops.py")
    dest = f"{kind}/{tag}.json"
    if (OUT / dest).exists():
        prior = read(dest)
        assert prior["meta"] == version and np.array_equal(prior["xyz"], x)
        return
    tic = perf_counter()
    ans = dict(
        meta=version,
        tag=tag,
        xyz=x,
        symbols=d["symbols"],
        mass=d["mass"],
        step=h,
        gradient=c["solution"]["G"],
        plus=[],
        minus=[],
        log=[],
    )
    if kind == "packed":
        L = design(c)
        ans.update({k: L[k] for k in ["name", "q", "rho", "counts", "weights", "X"]})
        X = L["X"]
    elif kind == "cart":
        X = np.eye(x.size)
    else:
        raise ValueError(kind)
    for j, w in enumerate(X.T):
        for side, sign in (("plus", 1), ("minus", -1)):
            path = f"columns/{tag}/{kind}-{j}-{side}.json"
            if not (OUT / path).exists():
                delta = sign * h * w.reshape(x.shape)
                obs = gradient(d, x + delta)
                save(path, dict(meta=version, xyz=x, dx=delta, raw=obs))
            data = read(path)
            assert data["meta"] == version and np.array_equal(data["xyz"], x)
            assert np.max(abs(np.asarray(data["dx"]).ravel() - sign * h * w)) < 1e-14
            val = data["raw"]
            ans[side].append(val.pop("G"))
            ans["log"].append(dict(j=j, side=side, **val))
        print(tag, kind, j + 1, X.shape[1], round(perf_counter() - tic, 2), flush=True)
    if kind == "packed":
        Y = (np.asarray(ans["plus"]) - ans["minus"]).reshape(L["q"], -1).T / (2 * h)
        ans["K"] = reconstruct(L, Y)
    ans["time_including_resume"] = perf_counter() - tic
    save(dest, ans)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("method", choices=BASIS)
    p.add_argument("names", nargs="+", choices=NAMES)
    p.add_argument("--stencil", choices=["centres", "packed", "cart"], default="packed")
    p.add_argument("--inputs", type=Path, default=ROOT / "transfer")
    a = p.parse_args()
    prepare()
    for key in a.names:
        c = center(a.inputs, a.method, key)
        if not c["stationary"]:
            raise ArithmeticError("Stationarity screen failed: " + key)
        if a.stencil != "centres":
            sample(c, a.stencil)
