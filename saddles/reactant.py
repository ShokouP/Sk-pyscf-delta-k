"""Free chloromethane in the same frame and electronic model as its substitution saddle."""

from time import perf_counter
import sys
import numpy as np
from scipy.optimize import root
from system_d3 import (
    BOHR,
    OUT,
    prepare,
    meta,
    read,
    save,
    geometry,
    molecule,
    execute,
    available,
)
from series import model


def chloromethane(choice="svpd"):
    d = model("fch3cl-vert-" + choice)
    q = np.zeros((3, 5, 3))
    old = d["coords"]
    q[0, :4] = old[0, :4]
    q[1, 4] = old[2, 5]
    q[2, 1:4] = old[3, 1:4]
    d.update(
        charge=0,
        tag="ch3cl-vert-" + choice,
        coords=q,
        start=np.array([1.029, 1.78, 0.36]) / BOHR,
    )
    for key in ["symbols", "mass"]:
        del d[key][4]
    return d


def centre(choice):
    d = chloromethane(choice)
    tag = d["tag"]
    filename = f"centres/{tag}.json"
    provenance = meta("series.py", "reactant.py")
    if (OUT / filename).exists():
        ans = read(filename)
        assert ans["builder"] == provenance
        return ans
    start = perf_counter()
    calls = {}

    def proj(x):
        sig = x.tobytes()
        if sig not in calls:
            available()
            now = perf_counter()
            mol = molecule(d, geometry(d, x))
            v = execute(mol, d["xc"], d["level"], "ref")
            p = np.einsum("ijk,jk->i", d["coords"], v["G"])
            calls[sig] = dict(
                x=x.copy(),
                energy=v["E"],
                G=v["G"],
                maxG=np.max(abs(v["G"])),
                residual=v["grad"],
                proj=p,
                gap=v["gap"],
                nao=mol.nao,
                seconds=perf_counter() - now,
            )
            print(
                tag,
                len(calls),
                np.round(x * BOHR, 7),
                v["E"],
                calls[sig]["maxG"],
                flush=True,
            )
        return calls[sig]["proj"]

    opt = root(
        proj,
        d["start"],
        method="hybr",
        options={"xtol": 2e-7, "eps": 1e-8, "maxfev": 24},
    )
    proj(opt.x)
    v = calls[opt.x.tobytes()]
    a = dict(
        meta=meta(),
        builder=provenance,
        model=d,
        xyz=geometry(d, opt.x),
        solution=v,
        trace=list(calls.values()),
        seconds=perf_counter() - start,
        solver_success=bool(opt.success),
        message=opt.message,
        stationary=v["maxG"] <= 1e-5,
    )
    save(filename, a)
    return a


if __name__ == "__main__":
    prepare()
    for key in sys.argv[1:] or ["svpd"]:
        item = centre(key)
        if not item["stationary"]:
            raise ArithmeticError("Failed full gradient screen")
