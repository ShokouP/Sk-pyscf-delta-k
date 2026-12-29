"""Compile the optional CPU grid kernels for this project only, outside git."""

from pathlib import Path
import os, sys, subprocess, shutil, hashlib

ROOT = Path(__file__).resolve().parent
BUILD = Path(os.environ.get("SK_GRAD_BUILD", ROOT / "build"))
SRC = ROOT / "grid.c"


def binary():
    return BUILD / (
        "cell-"
        + hashlib.sha256(SRC.read_bytes()).hexdigest()[:14]
        + (".dll" if os.name == "nt" else ".so")
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        cc = sys.argv[1:]
    else:
        cc = ["cc"]
    if not shutil.which(cc[0]):
        raise FileNotFoundError(cc[0])
    BUILD.mkdir(parents=True, exist_ok=True)
    env = dict(
        os.environ,
        ZIG_GLOBAL_CACHE_DIR=str(BUILD / "zigcache"),
        ZIG_LOCAL_CACHE_DIR=str(BUILD / "ziglocal"),
    )
    flags = [
        "-std=c11",
        "-O3",
        "-march=native",
        "-ffp-contract=off",
        "-fno-math-errno",
        "-shared",
    ]
    if os.name != "nt":
        flags += ["-fPIC"]
    out = binary()
    if not out.exists():
        print("compiler:", cc, flags, flush=True)
        subprocess.run(
            cc + flags + [str(SRC), "-o", str(out)], cwd=BUILD, env=env, check=True
        )
    print("Local CPU library", out)
