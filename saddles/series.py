"""Stationary radii for diffuse anions and the competing C3v alignment."""

import sys, time
import numpy as np
from scipy.optimize import root
from system_d3 import (
    BOHR,
    MASS,
    prepare,
    available,
    save,
    read,
    meta,
    define,
    OUT,
    execute,
    geometry,
    molecule,
)


def model(tag):
    name, orient, choice = tag.split("-")
    assert name in ("fch3f", "fch3cl", "clch3cl")
    d = define(("clch3cl" if name == "clch3cl" else "fch3f") + "-diag-3")
    assert choice in ("svp", "svpd", "b3d")
    xc = "B3LYP" if choice == "b3d" else "PBE0"
    basis = "def2-svp" if choice == "svp" else "def2-svpd"
    a, b, n = d["axes"].T
    if orient == "vert":
        a = np.array([2.0, -1.0, -1.0]) / np.sqrt(6.0)
        b = np.cross(n, a)
    elif orient != "diag" or name == "fch3cl":
        raise ValueError(tag)
    xyz = np.zeros((4 if name == "fch3cl" else 2, 6, 3))
    xyz[0, 1:4] = [a, -a / 2 + b * np.sqrt(3) / 2, -a / 2 - b * np.sqrt(3) / 2]
    xyz[1, 4] = n
    if name == "fch3cl":
        d["symbols"][5] = "Cl"
        xyz[2, 5] = -n
        xyz[3, 1:4] = n
        initial = [1.063, 2.08, 2.105, 0.135]
    else:
        xyz[1, 5] = -n
        initial = [1.082, 2.31 if name == "clch3cl" else 1.81]
    d.update(
        tag=tag,
        orientation=orient,
        coords=xyz,
        axes=np.column_stack([a, b, n]),
        start=np.array(initial) / BOHR,
        mass=[MASS[e] for e in d["symbols"]],
        xc=xc,
        basis=basis,
    )
    return d


def centre(tag):
    fname = f"centres/{tag}.json"
    ver = meta("series.py")
    if (OUT / fname).exists():
        stored = read(fname)
        assert stored["builder"] == ver
        return stored
    d = model(tag)
    t = time.perf_counter()
    calls = {}

    def visit(x):
        key = x.tobytes()
        if key not in calls:
            available()
            pt = geometry(d, x)
            then = time.perf_counter()
            mol = molecule(d, pt)
            obs = execute(mol, d["xc"], d["level"], "ref")
            p = np.einsum("ijk,jk->i", d["coords"], obs["G"])
            z = dict(
                x=x.copy(),
                energy=obs["E"],
                G=obs["G"],
                maxG=np.max(abs(obs["G"])),
                residual=obs["grad"],
                proj=p,
                gap=obs["gap"],
                nao=mol.nao,
                seconds=time.perf_counter() - then,
            )
            calls[key] = z
            print(
                tag,
                len(calls),
                np.round(x * BOHR, 7),
                round(z["energy"], 8),
                round(z["maxG"], 10),
                flush=True,
            )
        return calls[key]["proj"]

    sol = root(
        visit, d["start"], method="hybr", options=dict(xtol=2e-7, eps=1e-8, maxfev=26)
    )
    visit(sol.x)
    val = calls[sol.x.tobytes()]
    out = dict(
        meta=meta(),
        builder=ver,
        model=d,
        xyz=geometry(d, sol.x),
        solution=val,
        trace=list(calls.values()),
        seconds=time.perf_counter() - t,
        solver_success=bool(sol.success),
        message=sol.message,
        stationary=val["maxG"] <= 1e-5,
    )
    save(fname, out)
    return out


if __name__ == "__main__":
    prepare()
    for tag in sys.argv[1:]:
        c = centre(tag)
        print(
            tag,
            "stationarity",
            c["stationary"],
            c["solution"]["maxG"],
            "s",
            round(c["seconds"], 2),
            flush=True,
        )
        if not c["stationary"]:
            sys.exit(2)
