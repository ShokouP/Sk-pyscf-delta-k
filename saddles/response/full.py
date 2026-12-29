# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Compare full DF-RKS nuclear curvature with independent displaced gradients.

Run successive, fresh displaced SCFs on one core. The central density is the
common guess for every displacement. Report all columns, even for a failed goal.
"""

import argparse, hashlib, json, os, sys
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
import psutil
import pyscf
from pyscf import gto
from probe import norm, molecular, displaced, grad
from validate import prepare, room, system
from partition import ROOT
from engine import matrix

sys.path.insert(0, str(ROOT.parent / "local"))
from oxygen import frames


def molecule(key, inputs=None):
    if key in ("nh3-ax-3", "nh3-diag-3"):
        data = json.loads(
            (ROOT.parent / "data" / "centres" / f"{key}.json").read_text(
                encoding="utf8"
            )
        )
        c = data["model"]
        return gto.M(
            atom=list(zip(c["symbols"], data["xyz"], strict=True)),
            basis=c["basis"],
            charge=c["charge"],
            unit="Bohr",
            verbose=0,
            max_memory=1200,
        )
    return system(key, inputs)


def frequencies(K, m):
    # A consistent diagnostic, with a fixed geometry and principal isotope
    # masses supplied by PySCF. Project rigid motions in the mass metric.
    mass = m.atom_mass_list(isotope_avg=False)
    _, B = frames(m.atom_coords(), mass)
    W = B.T @ ((K + K.T) / 2) @ B
    ev = np.linalg.eigvalsh(W)
    from scipy.constants import physical_constants, c

    E = physical_constants["Hartree energy"][0]
    a = physical_constants["Bohr radius"][0]
    u = physical_constants["atomic mass constant"][0]
    factor = np.sqrt(E / (a * a * u)) / (2 * np.pi * c * 100)
    return np.sign(ev) * np.sqrt(abs(ev)) * factor


def size():
    info = psutil.Process().memory_info()
    return dict(
        rss_mib=info.rss / 2**20, peak_mib=getattr(info, "peak_wset", 0) / 2**20 or None
    )


def timed(operation, *args, **kw):
    room()
    w = perf_counter()
    c = process_time()
    out = operation(*args, **kw)
    return out, dict(wall_s=perf_counter() - w, cpu_s=process_time() - c, **size())


def fixed_grid(mf):
    h = mf.Hessian()
    h.grid_response = False
    h.auxbasis_response = 2
    n = 3 * mf.mol.natm
    return h.kernel().transpose(0, 2, 1, 3).reshape(n, n)


def read(f):
    return json.loads(f.read_text(encoding="utf8"))


def write(f, data):
    def convert(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        return x.item()

    s = json.dumps(data, default=convert, sort_keys=True, allow_nan=False, indent=1)
    f.parent.mkdir(exist_ok=True, parents=True)
    with f.open("x", encoding="utf8", newline="\n") as h:
        h.write(s + "\n")


def hashes(files):
    return {
        k: hashlib.sha256((ROOT / k).read_text(encoding="utf8").encode()).hexdigest()
        for k in files
    }


def configuration(m, key, xc, level, step, tol):
    return dict(
        key=key,
        xc=xc,
        level=level,
        h=step,
        conv_tol_grad=tol,
        basis=m.basis,
        symbols=[m.atom_symbol(i) for i in range(m.natm)],
        xyz_bohr=m.atom_coords().tolist(),
        mass=m.atom_mass_list(isotope_avg=False).tolist(),
        nao=m.nao,
        pyscf=pyscf.__version__,
        libxc=pyscf.dft.libxc.__version__,
        numpy=np.__version__,
        python=sys.version.split()[0],
        threads=pyscf.lib.num_threads(),
        cpu=os.getenv("SK_CORE"),
        sources=hashes(
            [
                "full.py",
                "probe.py",
                "engine.py",
                "grid2.py",
                "partition.py",
                "partition.c",
                "../meta/fifth.py",
                "../meta/validate.py",
            ]
        ),
    )


def compare(H, other, m):
    x = frequencies(H, m)
    y = frequencies(other, m)
    return dict(
        max_abs=norm(H - other),
        rms=float(np.sqrt(np.mean((H - other) ** 2))),
        cm_max=norm(x - y),
        negative=int(sum(x < 0)),
        reference_negative=int(sum(y < 0)),
    )


def one(key, fun, level, args):
    m = molecule(key, args.inputs)
    p = 3 * m.natm
    h = args.step
    tol = args.tol
    folder = args.output / key / fun / f"L{level}"
    result = folder / "report.json"
    config = configuration(m, key, fun, level, h, tol)
    if result.exists():
        old = read(result)
        if old["config"] != config:
            raise ValueError("use a new output directory after a change")
        return old["passed"]
    cent = folder / "centre.json"
    if cent.exists() and read(cent)["config"] != config:
        raise ValueError("changed setup")
    (mf, ref), scfclock = timed(molecular, m, fun, level, tol=tol)
    seed = mf.make_rdm1()
    if not cent.exists():
        g = grad(mf)
        (H, stats), tm = timed(matrix, mf)
        fixed, td = timed(fixed_grid, mf)
        write(
            cent,
            dict(
                config=config,
                scf=ref,
                scf_time=scfclock,
                gradient=g,
                seed=seed,
                original=fixed,
                analytic=H,
                original_clock=td,
                analytic_clock=tm,
                response=stats,
            ),
        )
    c = read(cent)
    if norm(seed - np.array(c["seed"])) > 1e-8:
        raise ArithmeticError("Electronic state changed on resume")
    seed = np.asarray(c["seed"])
    H = np.asarray(c["analytic"])
    fixed = np.asarray(c["original"])
    print(
        key,
        fun,
        level,
        "start",
        round(c["analytic_clock"]["wall_s"], 3),
        "original",
        round(c["original_clock"]["wall_s"], 3),
        flush=True,
    )

    def move(d):
        other, rec = molecular(displaced(m, d), fun, level, seed, tol)
        return grad(other), rec

    times = []
    refs = []
    states = []
    for multiplier in (1, 2):
        columns = []
        wall = cpu = 0.0
        for i, d in enumerate(np.eye(p)):
            name = folder / f"d{multiplier}-{i:03d}.json"
            if not name.exists():
                rows = []
                for sign in (1, -1):
                    (G, rec), timer = timed(move, d * (sign * multiplier * h))
                    rows.append(dict(sign=sign, info=rec, gradient=G, clock=timer))
                write(name, dict(i=i, h=multiplier * h, rows=rows))
            rr = read(name)
            a, b = rr["rows"]
            assert (
                rr["h"] == h * multiplier
                and rr["i"] == i
                and (a["sign"], b["sign"]) == (1, -1)
            )
            for row in (a, b):
                wall += row["clock"]["wall_s"]
                cpu += row["clock"]["cpu_s"]
                states.append(row["info"])
            columns.append(
                (np.asarray(a["gradient"]) - b["gradient"]) / (2 * multiplier * h)
            )
        refs.append(np.column_stack(columns))
        times.append(dict(step=multiplier * h, wall_s=wall, cpu_s=cpu))
        print(
            key,
            fun,
            level,
            "h",
            h * multiplier,
            "max",
            norm(H - refs[-1]),
            "s",
            round(wall, 2),
            flush=True,
        )
    small, big = refs
    rich = (4 * small - big) / 3
    matrices = dict(analytic=H, original=fixed, small=small, large=big, five=rich)
    log = dict(
        config=config,
        clocks=dict(
            analytic=c["analytic_clock"],
            original=c["original_clock"],
            reference=times,
            centre=c["scf_time"],
        ),
        analytic_small=compare(H, small, m),
        analytic_large=compare(H, big, m),
        analytic_five=compare(H, rich, m),
        original_five=compare(fixed, rich, m),
        small_five=compare(small, rich, m),
        max_gradient=norm(np.asarray(c["gradient"])),
        max_residual=max(t["residual"] for t in states),
        min_gap=min(t["gap"] for t in states),
        displacements=len(states),
        matrices={
            k: dict(
                skew=norm(X - X.T),
                translation=norm(X.reshape(p, m.natm, 3).sum(axis=1)),
                frequencies=frequencies(X, m),
            )
            for k, X in matrices.items()
        },
        passed=bool(
            norm(H - small) <= 1e-5
            and norm(H - rich) <= 1e-5
            and sum(frequencies(H, m) < 0) == sum(frequencies(rich, m) < 0)
        ),
    )
    write(result, log)
    print(
        key,
        fun,
        level,
        "5point",
        log["analytic_five"],
        "fixed",
        log["original_five"],
        "pass",
        log["passed"],
        flush=True,
    )
    return log["passed"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs="+", default=["formaldehyde"])
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--xc", nargs="+", default=["PBE0", "M06-2X", "TPSSh"])
    parser.add_argument("--levels", nargs="+", type=int, default=[0])
    parser.add_argument("--step", type=float, default=0.001)
    parser.add_argument("--tol", type=float, default=3e-10)
    args = parser.parse_args()
    if not 0 < args.step < 0.1 or args.tol <= 0:
        raise ValueError("Invalid step or tolerance")
    prepare()
    ok = [
        one(k, f, lev, args) for k in args.case for f in args.xc for lev in args.levels
    ]
    if not all(ok):
        raise ArithmeticError("Reference or comparison target missed. See reports.")
