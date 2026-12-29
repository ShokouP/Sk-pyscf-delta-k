# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Compile and load the moving-grid weight derivatives without installing binaries."""

import os, sys
from functools import lru_cache
from pathlib import Path
import hashlib, subprocess, ctypes
import numpy as np

ROOT = Path(__file__).resolve().parent
BUILD = Path(os.getenv("SK_PARTITION_BUILD", ROOT / "build")).resolve()
SRC = ROOT / "partition.c"


def binary():
    return BUILD / (
        "part-"
        + hashlib.sha256(SRC.read_bytes()).hexdigest()[:14]
        + (".dll" if os.name == "nt" else ".so")
    )


@lru_cache(maxsize=1)
def implementation():
    h = ctypes.CDLL(str(binary()))
    q = h.sk_partition
    a = np.ctypeslib.ndpointer(dtype=np.float64, flags=["C_CONTIGUOUS", "ALIGNED"])
    q.argtypes = [ctypes.c_int] * 3 + [a] * 9
    q.restype = ctypes.c_int
    return q


def partition(owner, atoms, pos, vol, inv, adj, eps):
    n = len(atoms)
    g = len(vol)
    sizes = [(n, 3), (g, 3), (g,), (n, n), (n, n), (g,)]
    arrays = [
        np.ascontiguousarray(z, dtype=float) for z in (atoms, pos, vol, inv, adj, eps)
    ]
    if not (
        0 <= owner < n <= 512
        and 0 < g <= 100000
        and all(a.shape == s for a, s in zip(arrays, sizes, strict=True))
    ):
        raise ValueError("invalid quadrature block")
    w = np.empty(g)
    dw = np.empty((n * 3, g))
    H = np.empty((n * 3, n * 3))
    code = implementation()(n, g, owner, *arrays, w, dw, H)
    if code or any(not np.isfinite(a).all() for a in (w, dw, H)):
        raise ArithmeticError(("weight kernel", code))
    return w, dw, H


if __name__ == "__main__":
    cc = sys.argv[1:] or ["cc"]
    BUILD.mkdir(parents=True, exist_ok=True)
    dest = binary()
    if not dest.exists():
        flags = ["-std=c11", "-O3", "-fno-math-errno", "-ffp-contract=off", "-shared"]
        if os.name != "nt":
            flags += ["-fPIC"]
        env = dict(
            os.environ,
            ZIG_GLOBAL_CACHE_DIR=str(BUILD / "global"),
            ZIG_LOCAL_CACHE_DIR=str(BUILD / "local"),
        )
        subprocess.run(
            [*cc, *flags, str(SRC), "-o", str(dest), "-lm"],
            cwd=BUILD,
            env=env,
            check=True,
        )
    implementation()
    print(dest.name, "loaded")
