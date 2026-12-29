"""Fixed molecular inputs, one-thread environment, reproducibility."""

from __future__ import annotations
import hashlib, json, os, platform, sys
from pathlib import Path
import numpy as np
import scipy
import scipy.linalg as la
import psutil, pyscf
from pyscf import dft, gto, lib
from threadpoolctl import threadpool_limits, threadpool_info
from build import ROOT
import deltak.exchange as exchange
import deltak.solver as solver

REPO = Path(os.environ.get("SK_REPO", ROOT.parent))
OUT = Path(os.environ.get("SK_FORCE_OUT", ROOT / "runs"))
S66 = Path(os.environ.get("SK_S66", ROOT / "inputs"))
EXAMPLES = Path(os.environ.get("SK_GEOMETRIES", ROOT / "geometries"))
THREADS = int(os.environ.get("SK_FORCE_THREADS", "1"))
lib.num_threads(THREADS)
THREAD_LIMITER = threadpool_limits(THREADS)
META = {
    "n2": ("6-31g", "PBE0", 1),
    "water": ("def2-svp", "PBE0", 3),
    "formaldehyde": ("def2-svp", "PBE0", 3),
    "form-b3": ("def2-svp", "B3LYP", 3),
    "form-big": ("def2-tzvp", "PBE0", 3),
    "uracil": ("6-31g", "PBE0", 3),
    "toluene": ("def2-svp", "PBE0", 3),
    "salt": ("def2-svp", "PBE0", 3),
    "pushpull": ("6-31g*", "B3LYP", 3),
    "salicyl-in": ("6-31g*", "PBE0", 3),
    "salicyl-out": ("6-31g*", "PBE0", 3),
    "pi": ("6-31g", "PBE0", 3),
    "caffeine": ("6-31g", "PBE0", 3),
}
MAP = {
    "form-b3": "formaldehyde",
    "form-big": "formaldehyde",
    "salt": "sodium-acetate",
    "pushpull": "p-nitroaniline",
    "salicyl-in": "salicylaldehyde-in",
    "salicyl-out": "salicylaldehyde-out",
}


def geometry(key):
    if key == "n2":
        return "N 0 0 0\nN 1.10 0 0"
    if key in ("uracil", "pi"):
        name = "s66-17.monoA.xyz" if key == "uracil" else "s66-24.xyz"
        src = S66 / name
    else:
        name = MAP.get(key, key) + ".xyz"
        src = REPO / "examples" / name
    if (EXAMPLES / name).is_file():
        src = EXAMPLES / name
    return "\n".join(src.read_text(encoding="utf-8-sig").splitlines()[2:]).strip()


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def text_hash(s):
    return hashlib.sha256(s.encode()).hexdigest()


def meta(key):
    basis, xc, level = META[key]
    geo = geometry(key)
    return dict(
        system=key,
        basis=basis,
        xc=xc,
        level=level,
        geometry_angstrom=geo,
        xyz_hash=text_hash(geo),
    )


def setup(key):
    basis, xc, level = META[key]
    return (
        gto.M(
            atom=geometry(key), basis=basis, unit="Angstrom", verbose=0, max_memory=1200
        ),
        xc,
        level,
    )


def rks(mol, xc, level, target="df"):
    mf = dft.RKS(mol, xc=xc)
    if target == "df":
        mf = mf.density_fit()
        mf.with_df.max_memory = 1200
    elif target != "eri":
        raise ValueError("Unknown target")
    mf.verbose, mf.max_memory, mf.chkfile = 0, 1200, None
    mf.max_cycle, mf.conv_check, mf.small_rho_cutoff = 80, False, 0.0
    mf.direct_scf = target == "eri"
    mf.grids.level = level
    return mf


def environment(*files):
    scripts = {
        n: sha(ROOT / n)
        for n in ("common.py", "build.py", "grid.c", "terminal.py", *files)
    }
    return dict(
        python=sys.version.split()[0],
        numpy=np.__version__,
        pyscf=pyscf.__version__,
        scipy=scipy.__version__,
        libxc=dft.libxc.__version__,
        threads=THREADS,
        pools=[
            (v["prefix"], v["num_threads"], v.get("threading_layer"))
            for v in threadpool_info()
        ],
        processor=platform.processor(),
        v1_solver=sha(solver.__file__),
        v1_exchange=sha(exchange.__file__),
        source=scripts,
    )


def usage():
    proc = psutil.Process()
    return dict(
        free_MiB=round(psutil.virtual_memory().available / 2**20),
        used_MiB=round(proc.memory_info().rss / 2**20),
        cpu_load=list(os.getloadavg()) if hasattr(os, "getloadavg") else None,
    )


def write(name, v):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name

    def convert(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, np.generic):
            return x.item()
        raise ValueError(type(x))

    text = json.dumps(v, indent=2, ensure_ascii=False, allow_nan=False, default=convert)
    with path.open("x", encoding="utf8", newline="\n") as f:
        f.write(text + "\n")
    return path


def split(C, occ):
    return np.ascontiguousarray(C[:, occ > 0]), np.ascontiguousarray(C[:, occ == 0])


def check(F, C, V):
    res = 2.0 * la.norm(V.T @ F @ C)
    gap = la.eigvalsh(V.T @ F @ V)[0] - la.eigvalsh(C.T @ F @ C)[-1]
    return float(res), float(gap)


def exact(mf, C, h):
    d = lib.tag_array(2.0 * C @ C.T, mo_coeff=C, mo_occ=np.full(C.shape[1], 2.0))
    v = mf.get_veff(mf.mol, d)
    return mf.energy_tot(dm=d, h1e=h, vhf=v), h + np.asarray(v)


def errors(a, b):
    x = np.asarray(a) - np.asarray(b)
    return dict(max=np.max(np.abs(x)), rms=np.sqrt(np.mean(x * x)))


def converged(mf, dm, tol=3.0e-9):
    mf.conv_tol = max(2.0e-12, min(1.0e-10, tol * tol * 20))
    mf.conv_tol_grad = tol
    mf.kernel(dm0=dm)
    C, V = split(mf.mo_coeff, mf.mo_occ)
    if not mf.converged:
        # Under tight convergence energy oscillates at the precision of a total
        # energy. Check the physical residual before accepting any such run.
        e, f = exact(mf, C, mf.get_hcore())
        r, g = check(f, C, V)
        if r >= tol or g <= 0:
            raise ArithmeticError((r, g, e))
    return C, V
