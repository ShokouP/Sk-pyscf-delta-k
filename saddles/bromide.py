# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Build the three frozen-model structures used in BROMIDE-PLAN.md."""

from time import perf_counter
import sys
import numpy as np
from scipy.optimize import root
from system_d3 import (
    MASS,
    BOHR,
    OUT,
    prepare,
    available,
    meta,
    read,
    save,
    geometry,
    molecule,
    execute,
)
from reactant import chloromethane
from series import model

MASSES = {**MASS, "Br": 78.9183376}
STARTS = {
    "ch3br": [1.029, 1.95, 0.36],
    "fch3br": [1.063, 2.16, 2.23, 0.17],
    "clch3br": [1.074, 2.38, 2.46, 0.06],
}


def define(name):
    if name not in STARTS:
        raise KeyError(name)
    d = chloromethane() if name == "ch3br" else model("fch3cl-vert-svpd")
    d["symbols"][-1] = "Br"
    if name == "clch3br":
        d["symbols"][4] = "Cl"
    d["mass"] = [MASSES[t] for t in d["symbols"]]
    d["start"] = np.array(STARTS[name]) / BOHR
    d["tag"] = name + "-vert-svpd"
    assert d["level"] == 3 and d["basis"] == "def2-svpd" and d["xc"] == "PBE0"
    return d


def stationary(name):
    d = define(name)
    tag = d["tag"]
    filename = f"centres/{tag}.json"
    provenance = meta("series.py", "reactant.py", "bromide.py")
    if (OUT / filename).exists():
        ans = read(filename)
        assert ans["builder"] == provenance
        return ans
    start = perf_counter()
    trace = {}

    def visit(x):
        key = x.tobytes()
        if key not in trace:
            available()
            t = perf_counter()
            mol = molecule(d, geometry(d, x))
            assert not mol.has_ecp()
            obs = execute(mol, d["xc"], d["level"], "ref")
            G = obs["G"]
            proj = np.einsum("ijk,jk->i", d["coords"], G)
            trace[key] = dict(
                x=x.copy(),
                energy=obs["E"],
                G=G,
                maxG=np.max(abs(G)),
                residual=obs["grad"],
                proj=proj,
                gap=obs["gap"],
                nao=mol.nao,
                electrons=mol.nelectron,
                seconds=perf_counter() - t,
            )
            print(
                tag,
                len(trace),
                np.round(x * BOHR, 7),
                round(obs["E"], 8),
                round(np.max(abs(G)), 11),
                flush=True,
            )
        return trace[key]["proj"]

    sol = root(
        visit,
        d["start"],
        method="hybr",
        options={"xtol": 2e-7, "eps": 1e-8, "maxfev": 27},
    )
    visit(sol.x)
    v = trace[sol.x.tobytes()]
    ans = dict(
        meta=meta(),
        builder=provenance,
        model=d,
        xyz=geometry(d, sol.x),
        solution=v,
        trace=list(trace.values()),
        seconds=perf_counter() - start,
        solver_success=bool(sol.success),
        message=sol.message,
        stationary=bool(v["maxG"] <= 1e-5 and v["residual"] <= 3e-9 and v["gap"] > 0),
    )
    save(filename, ans)
    return ans


if __name__ == "__main__":
    prepare()
    for name in sys.argv[1:] or STARTS:
        a = stationary(name)
        if not a["stationary"]:
            raise ArithmeticError("Stationarity or electronic check failed for " + name)
