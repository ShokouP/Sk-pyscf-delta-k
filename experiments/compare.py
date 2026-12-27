"""Paired, single-thread fixed-input exchange benchmark, 2026-12-27.

    python -B compare.py --out fixed.json
    python -B compare.py --cases formaldehyde caffeine --rss --out rss.json
    python -B compare.py --src SOURCE --input TABLE.npz --out custom.json
    python -B compare.py --shape 50 200

Use TABLE.npz from get_table.py with h (weighted FP64 OO by VV), o and v.
Each probe is the same normalized real OV amplitude for both algorithms.
The timer covers K only, including FP32 input and FP64 output conversion.
It excludes orbital integrals, J, grids, SCF, eigensolves, setup and checks.
These tests do not measure molecular excitation energies or end-to-end speed.
Use --rss for fresh, sequential process memory samples for each representation.
"""

import argparse
import gc
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
from time import perf_counter_ns
from types import SimpleNamespace
from unittest.mock import patch

if __name__ == "__main__":
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["OMP_DYNAMIC"] = os.environ["MKL_DYNAMIC"] = "FALSE"

import numpy as np
import scipy
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from deltak.packed import PackedK, capacity, tri

ROOT = Path(__file__).resolve().parents[1]
CASES = ("formaldehyde", "acrolein", "acetone", "toluene", "uracil",
         "nitroaniline", "azobenzene", "caffeine")
SEED = 20261227


def args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--src", type=Path, default=ROOT)
    p.add_argument("--factors", type=Path, default=ROOT / "runs" / "factors")
    choice = p.add_mutually_exclusive_group()
    choice.add_argument("--cases", nargs="+", choices=CASES)
    choice.add_argument("--input", type=Path)
    choice.add_argument("--shape", nargs=2, type=int, metavar=("O", "V"))
    p.add_argument("--cap-mb", type=int, default=384)
    p.add_argument("--batch", type=int, nargs="+", default=[1, 7])
    p.add_argument("--repeat", type=int, default=6)
    p.add_argument("--warmup", type=int, default=2)
    p.add_argument("--rss", action="store_true", help="serial fresh-process working-set measurements")
    p.add_argument("--rss-worker", choices=("dense", "packed"), help=argparse.SUPPRESS)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if min(a.cap_mb, a.repeat, *a.batch) <= 0 or a.warmup < 0 or len(set(a.batch)) != len(a.batch):
        p.error("invalid sizes or repetitions")
    if a.shape:
        print(json.dumps(capacity(*a.shape, a.cap_mb), indent=2))
        raise SystemExit(0)
    if not a.rss_worker and (a.out is None or a.out.exists()):
        p.error("specify a new --out file")
    if not (a.src / "deltak" / "tda.py").is_file():
        p.error("missing deltak/tda.py under --src")
    return a


def digest(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def data(path, cap_mb, *, shape_only=False):
    with np.load(path, allow_pickle=False) as table:
        o, v = int(table["o"].item()), int(table["v"].item())
        limits = capacity(o, v, cap_mb)
        if shape_only:
            return limits
        if not limits["packed_fits"]:
            raise MemoryError("packed coefficients exceed cap")
        h = np.ascontiguousarray(table["h"])
    if h.dtype != np.float64 or h.shape != (tri(o), tri(v)) or not np.isfinite(h).all():
        raise ValueError("expected a finite packed OO by VV FP64 table")
    h.flags.writeable = False
    return h, o, v


def build_dense(h, o, v, cap_mb):
    """Released FP32 layout. Preweighted inputs bypass integral formation."""
    ni = SimpleNamespace(rsh_and_hybrid_coeff=lambda xc, spin: (0.0, 1.0, 1.0))
    mf = SimpleNamespace(mol=SimpleNamespace(spin=0, symmetry=False),
                         converged=True, with_df=object(), _numint=ni,
                         mo_coeff=np.eye(o + v), mo_occ=np.repeat([2, 0], [o, v]),
                         xc="preweighted")

    def inject(df, co, cv, weight, need_j):
        if weight != 1 or not need_j or (co.shape[1], cv.shape[1]) != (o, v):
            raise RuntimeError("unexpected input path")
        return h, np.zeros((1, o * v))

    with patch.object(tda, "_tensor", inject):
        dense = tda.PairResponse(mf, mode="fp32", cap_mb=cap_mb)
    if dense.protect or dense.shift or dense.k.dtype != np.float32:
        raise RuntimeError("expected the plain FP32 baseline")
    return dense


def dense_action(dense, x):
    # Same two casts and multiplication as deltak.tda.PairResponse.__call__.
    # The omitted term is zero and the sign is checked outside the timer.
    return (x.astype(np.float32) @ dense.k.T).astype(np.float64)


def probes(batch, d):
    x = np.random.default_rng(SEED).standard_normal((batch, d))
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    return x


def worker(a):
    """Optional resident-memory observations, one fresh process per layout."""
    import psutil
    proc = psutil.Process()
    gc.collect()
    before = proc.memory_info().rss
    h, o, v = data(a.input, a.cap_mb)
    loaded = proc.memory_info().rss
    x = probes(max(a.batch), o * v)
    if a.rss_worker == "dense":
        obj = build_dense(h, o, v, a.cap_mb)
    else:
        obj = PackedK(h, o, v, cap_mb=a.cap_mb)
    del h
    gc.collect()
    y = dense_action(obj, x) if a.rss_worker == "dense" else obj(x)
    if not np.isfinite(y).all():
        raise ArithmeticError("nonfinite worker output")
    info = proc.memory_info()
    print(json.dumps(dict(before_load_bytes=before, with_input_bytes=loaded,
                          after_action_bytes=info.rss, peak_working_set_bytes=getattr(info, "peak_wset", None))))


def resident_memory(a, path, method):
    cmd = [sys.executable, "-B", str(Path(__file__).resolve()), "--src", str(a.src),
           "--input", str(path), "--cap-mb", str(a.cap_mb), "--batch", str(max(a.batch)),
           "--rss-worker", method]
    run = subprocess.run(cmd, capture_output=True, text=True,
                         creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if run.returncode:
        return dict(status="worker_failed", exit_code=run.returncode)
    return json.loads(run.stdout.strip().splitlines()[-1])


def pair_index(r, c):
    hi = np.maximum(r, c)
    return hi * (hi + 1) // 2 + np.minimum(r, c)


def reference(h, pack, dense, x):
    """Independent streamed FP64 contraction and exhaustive coefficient check.

    The first reference uses source h and original probes. The second uses
    the rounded coefficients and rounded probes, accumulated in FP64. This
    separates representation/input rounding from FP32 accumulation error.
    Only the released comparison object owns a dense d by d coefficient array.
    """
    o, v = pack.o, pack.v
    d = o * v
    xt = x.astype(np.float32).astype(np.float64)
    exact, rounded = np.empty_like(x), np.empty_like(x)
    norm2 = error2 = 0.0
    step = max(1, min(v, d - 1, 256_000 // d))
    for i in range(o):
        oi = pair_index(i, np.arange(o))[None, :, None]
        for a in range(0, v, step):
            b = min(a + step, v)
            target = slice(i * v + a, i * v + b)
            vi = pair_index(np.arange(a, b)[:, None], np.arange(v))[:, None, :]
            orig = h[oi, vi].reshape(b - a, d)
            coefficients = pack.h[oi, vi].reshape(b - a, d)
            if dense is not None and not np.array_equal(
                    dense.k[target].view(np.uint32), coefficients.view(np.uint32)):
                raise ArithmeticError("packed and released FP32 coefficients disagree")
            exact[:, target] = x @ orig.T
            rounded[:, target] = xt @ coefficients.astype(np.float64).T
            norm2 += float(np.einsum("ij,ij->", orig, orig))
            diff = orig - coefficients
            error2 += float(np.einsum("ij,ij->", diff, diff))
    record = dict(ordered_entries=d * d, reference_tile_rows=step,
                  all_coefficient_bits_match=True if dense is not None else None,
                  original_K_F=norm2**0.5, storage_error_F=error2**0.5,
                  storage_relative_F=(error2 / norm2)**0.5 if norm2 else None)
    return exact, rounded, record


def errors(y, target):
    err = y - target
    if not np.isfinite(err).all():
        raise ArithmeticError("nonfinite action error")
    norm = float(np.linalg.norm(target))
    return dict(max_abs=float(np.max(np.abs(err))),
                relative_F=float(np.linalg.norm(err)) / norm if norm else None,
                per_vector_l2=np.linalg.norm(err, axis=1).tolist())


def timed(ops, x, a):
    # Use equal loop counts and alternate first method across paired trials.
    inner = max(1, min(32, 1_000_000 // (len(x) * x.shape[1]**2)))
    rows = []
    for trial in range(-a.warmup, a.repeat):
        order = list(ops)
        if trial % 2:
            order.reverse()
        row = dict(trial=trial, warmup=trial < 0, order=order, seconds={})
        for method in order:
            op = ops[method]
            t = perf_counter_ns()
            for _ in range(inner):
                y = op(x)
            duration = (perf_counter_ns() - t) / (1e9 * inner)
            if not np.isfinite(y).all() or duration <= 0:
                raise ArithmeticError("invalid action or elapsed time")
            row["seconds"][method] = duration
        rows.append(row)
    times = {k: [r["seconds"][k] for r in rows if not r["warmup"]] for k in ops}
    med = {k: median(ts) for k, ts in times.items()}
    result = dict(inner=inner, rounds=rows, median_seconds_per_batch=med)
    if "dense" in ops:
        ratios = [d / p for d, p in zip(times["dense"], times["packed"], strict=True)]
        result.update(dense_over_packed_paired=ratios, median_paired_ratio=median(ratios),
                      ratio_of_medians=med["dense"] / med["packed"])
    return result


def compare(a, name, path):
    limits = data(path, a.cap_mb, shape_only=True)
    result = dict(name=name, capacity=limits)
    if not limits["packed_fits"]:
        result["status"] = "both_exceed_cap"
        return result
    if a.rss:
        result["memory_processes"] = {
            method: resident_memory(a, path, method)
            for method in ("dense", "packed") if limits[method + "_fits"]
        }
    h, o, v = data(path, a.cap_mb)
    result.update(packed_h_sha256=sha256(memoryview(h).cast("B")).hexdigest(),
                  input_FP64_bytes=h.nbytes)
    packed = PackedK(h, o, v, cap_mb=a.cap_mb)
    dense = build_dense(h, o, v, a.cap_mb) if limits["dense_fits"] else None
    result["owned_K_bytes"] = dict(packed=packed.h.nbytes,
                                   dense=dense.k.nbytes if dense is not None else None)
    for m, size in result["owned_K_bytes"].items():
        if size is not None and size != limits[m + "_K_bytes"]:
            raise ArithmeticError("unexpected coefficient array size")
    x = probes(max(a.batch), o * v)
    exact, rounded, result["coefficients"] = reference(h, packed, dense, x)
    del h
    ops = {}
    if dense is not None:
        ops["dense"] = lambda z: dense_action(dense, z)
    ops["packed"] = packed
    result["batches"] = []
    for count in a.batch:
        z = x[:count]
        y = {method: op(z) for method, op in ops.items()}
        row = dict(batch=count, calls_to_spmv=count * o * o,
                   probes_sha256=sha256(memoryview(z).cast("B")).hexdigest(),
                   input_and_output_FP32_bytes=8 * count * o * v,
                   output_FP64_bytes=8 * count * o * v,
                   vs_original_FP64={k: errors(r, exact[:count]) for k, r in y.items()},
                   vs_rounded_inputs_FP64_sum={k: errors(r, rounded[:count]) for k, r in y.items()})
        if dense is not None:
            if not np.array_equal(y["dense"], -dense(z)):
                raise ArithmeticError("timed reference differs from released zero-J response")
            row["packed_vs_dense"] = errors(y["packed"], y["dense"])
        gc.collect()
        row["timing"] = timed(ops, z, a)
        result["batches"].append(row)
        print(name, count, row["timing"]["median_seconds_per_batch"], flush=True)
    result["status"] = "paired" if dense is not None else "dense_exceeds_cap"
    return result


def main():
    a = args()
    sys.path.insert(0, str(a.src.resolve()))
    global tda
    import deltak
    from deltak import tda
    import pyscf
    from pyscf import lib
    from threadpoolctl import threadpool_info, threadpool_limits
    if Path(tda.__file__).resolve() != (a.src / "deltak" / "tda.py").resolve():
        raise ImportError("unexpected deltak module")
    lib.num_threads(1)
    with threadpool_limits(limits=1):
        if a.rss_worker:
            return worker(a)
        inputs = ([("custom", a.input)] if a.input else
                  [(s, a.factors / (s + ".npz")) for s in (a.cases or CASES)])
        if not all(path.is_file() for _, path in inputs):
            raise SystemExit("missing selected input table")
        report = dict(
            complete=False, numpy=np.__version__, scipy=scipy.__version__,
            pyscf=pyscf.__version__, deltak=deltak.__version__, threads=lib.num_threads(),
            pools=[{k: p.get(k) for k in ("user_api", "internal_api", "version", "num_threads")}
                   for p in threadpool_info()],
            source_sha256=dict(control=digest(Path(__file__)),
                               packed=digest(a.src / "deltak" / "packed.py"),
                               released_tda=digest(Path(tda.__file__))),
            seed=SEED, repeat=a.repeat, warmup=a.warmup, batches=a.batch, cap_MB=a.cap_mb,
            rss_requested=a.rss, cases=[],
            scope="Positive weighted exchange on fixed normalized OV probes. No J or SCF.",
            memory_scope="The cap and owned bytes cover K alone. Optional process samples include "
                         "libraries and allocator effects. Peaks also include setup and FP64 input.",
            timing_scope="One batch K action with casts. Both coefficient arrays coexist for "
                         "paired trials. No setup or validation. Ratio above one favors packed.")
        a.out.parent.mkdir(parents=True, exist_ok=True)
        with a.out.open("x", encoding="utf8") as fp:
            for name, path in inputs:
                gc.collect()
                report["cases"].append(compare(a, name, path))
                report["complete"] = len(report["cases"]) == len(inputs)
                text = json.dumps(report, allow_nan=False, indent=2) + "\n"
                fp.seek(0)
                fp.write(text)
                fp.truncate()
                fp.flush()


if __name__ == "__main__":
    main()
