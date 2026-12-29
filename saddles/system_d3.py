"""Models and coordinate conventions for orientation-dependent molecular Hessians.
Numerical values in atomic units unless specified otherwise. One CPU worker.
"""

from pathlib import Path
import json, os, sys, hashlib, platform, time

ROOT = Path(__file__).resolve().parent
OUT = Path(os.environ.get("SK_SADDLE_OUT", ROOT / "data")).resolve()
if (ROOT.parent / "gradients").is_dir():
    sys.path.insert(0, str(ROOT.parent / "gradients"))

import numpy as np
import scipy, psutil
from scipy.optimize import root
import pyscf
from pyscf import lib, gto, dft
from common import THREADS
from routes import execute

BOHR = 0.52917721092
WAVENUMBER = 5140.48714371583
MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "F": 18.99840316273,
    "Cl": 34.968852682,
}
BASIS = "def2-svp"
XC = "PBE0"


def prepare():
    if not __debug__ or THREADS != 1 or lib.num_threads() != 1:
        raise RuntimeError("Enable assertions, one CPU thread")
    p = psutil.Process()
    if hasattr(psutil, "BELOW_NORMAL_PRIORITY_CLASS"):
        p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    cpu = int(os.environ.get("SK_CORE", "-1"))
    if cpu >= 0:
        p.cpu_affinity([cpu])
        if p.cpu_affinity() != [cpu]:
            raise ValueError(cpu)
    available()


def available():
    if psutil.virtual_memory().available < 4000 * 1024**2:
        raise MemoryError("Less than 4000 MiB available. Resume when free.")


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def meta(*extras):
    base = ["system_d3.py", *extras]
    libroot = Path(sys.modules["routes"].__file__).parent
    return dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pyscf=pyscf.__version__,
        libxc=dft.libxc.__version__,
        threads=THREADS,
        cpu=int(os.environ.get("SK_CORE", "-1")),
        sources={x: sha(ROOT / x) for x in base},
        gradients={
            name: sha(libroot / name)
            for name in ["linear.py", "terminal.py", "grid.c", "routes.py"]
        },
    )


def save(name, obj):
    f = OUT / name
    f.parent.mkdir(parents=True, exist_ok=True)

    def encode(a):
        if isinstance(a, np.ndarray):
            return a.tolist()
        if isinstance(a, np.generic):
            return a.item()
        raise TypeError(type(a))

    text = json.dumps(obj, default=encode, allow_nan=False, separators=(",", ":"))
    with f.open("x", encoding="utf8", newline="\n") as stream:
        stream.write(text + "\n")


def read(name):
    return json.loads((OUT / name).read_bytes())


def frame(orientation):
    if orientation == "diag":
        x = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)
        z = np.ones(3) / np.sqrt(3.0)
    elif orientation == "ax":
        x = np.eye(3)[0]
        z = np.eye(3)[2]
    else:
        raise ValueError(orientation)
    return np.column_stack([x, np.cross(z, x), z])


def define(tag):
    name, orient, level = tag.split("-")
    if name not in ("nh3", "fch3f", "clch3cl"):
        raise ValueError(tag)
    axes = frame(orient)
    x, y, z = axes.T
    atoms = ["N" if name == "nh3" else "C", "H", "H", "H"]
    r = np.zeros((4, 3))
    r[1:] = [x, -x / 2 + np.sqrt(3) / 2 * y, -x / 2 - np.sqrt(3) / 2 * y]
    if name == "nh3":
        coords = r[None]
        start = [0.995]
    else:
        atoms += ["F" if name == "fch3f" else "Cl"] * 2
        coords = np.zeros((2, 6, 3))
        coords[0, :4] = r
        coords[1, 4] = z
        coords[1, 5] = -z
        start = [1.075, 1.82 if name == "fch3f" else 2.32]
    return dict(
        tag=tag,
        symbols=atoms,
        orientation=orient,
        level=int(level),
        basis=BASIS,
        charge=0 if name == "nh3" else -1,
        xc=XC,
        mass=[MASS[a] for a in atoms],
        axes=axes,
        coords=coords,
        start=np.array(start) / BOHR,
    )


def molecule(d, xyz):
    return gto.M(
        atom=list(zip(d["symbols"], np.asarray(xyz), strict=True)),
        unit="Bohr",
        charge=d["charge"],
        spin=0,
        basis=d["basis"],
        symmetry=False,
        verbose=0,
        max_memory=1100,
    )


def geometry(d, s):
    return np.einsum("i,ijk->jk", s, d["coords"])


def centre(tag):
    name = f"centres/{tag}.json"
    provenance = meta()
    if (OUT / name).exists():
        old = read(name)
        assert old["meta"] == provenance
        return old
    d = define(tag)
    calls = {}

    def grad(x):
        sig = x.tobytes()
        if sig not in calls:
            available()
            xy = geometry(d, x)
            t = time.perf_counter()
            v = execute(molecule(d, xy), d["xc"], d["level"], "ref")
            p = np.einsum("ijk,jk->i", d["coords"], v["G"])
            calls[sig] = dict(
                x=x.copy(),
                energy=v["E"],
                G=v["G"],
                maxG=abs(v["G"]).max(),
                residual=v["grad"],
                gap=v["gap"],
                proj=p,
                seconds=time.perf_counter() - t,
            )
            print(
                tag,
                len(calls),
                np.round(x * BOHR, 7),
                round(v["E"], 9),
                np.round(p, 9),
                flush=True,
            )
        return calls[sig]["proj"]

    t = time.perf_counter()
    res = root(
        grad,
        d["start"],
        method="hybr",
        options=dict(xtol=2.0e-7, eps=1.0e-8, maxfev=22),
    )
    grad(res.x)
    v = calls[res.x.tobytes()]
    out = dict(
        meta=provenance,
        model=d,
        xyz=geometry(d, res.x),
        solution=v,
        trace=list(calls.values()),
        seconds=time.perf_counter() - t,
        solver_success=res.success,
        message=res.message,
        stationary=v["maxG"] <= 1.0e-5,
    )
    print(tag, "centre maxG", v["maxG"], "s", out["seconds"], flush=True)
    save(name, out)
    return out


if __name__ == "__main__":
    prepare()
    for tag in sys.argv[1:]:
        centre(tag)
