"""Compress the measured neutral correction and quantify off-subspace error.

Inputs are data files made by carbon.py. No new integral calculation.
The saved direct-comparison errors bound the unknowable extra digits
of the reloaded FP32 corrections. The output contains no raw orbitals.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from centered_storage import sha
from deltak.local import center, compress, lift


def read(path, meta):
    data = json.loads(meta.read_text(encoding="utf-8"))
    if sha(path) != data["correction_sha256"]:
        raise ValueError("wrong correction for report")
    with np.load(path, allow_pickle=False) as f:
        return data, f["frame"], f["delta"].astype(float)


def run(args):
    for p in (args.out,args.save):
        if p.exists():
            raise FileExistsError("use fresh output paths")
        p.parent.mkdir(exist_ok=True, parents=True)
    big, w, y = read(args.large, args.large_report)
    small, v, x = read(args.small, args.small_report)
    if small["pair_sha256"] != big["pair_sha256"] or small["atoms_one_based"] != big["atoms_one_based"]:
        raise ValueError("mismatched product or atoms")
    m = v.T @ w
    np.testing.assert_allclose(m @ m.T, np.eye(len(m)), atol=1.e-9, rtol=0.)
    t = lift(m)
    narrow = t.T @ x @ t
    scale = big["active_centered_F_Eh"]
    allowance = big["final_loss_F_Eh"]
    err = float(np.linalg.norm(y-narrow))
    # Restoring the smaller trace convention matters. Restriction and
    # subtracting each subspace's own trace do not generally commute.
    restricted = float(np.linalg.norm(center(t @ y @ t.T, len(m)) - x))
    if restricted > allowance + small["final_loss_F_Eh"] + 1.e-12:
        raise ArithmeticError("local reference mismatch")
    del narrow, t
    goal = args.rtol*scale-allowance
    if goal <= 0.:
        raise ValueError("requested tolerance below saved comparison precision")
    factors,path = compress(y, goal, max_rank=args.max_rank)
    with args.save.open("xb") as fp:
        np.savez(fp, frame=w, delta=factors)
    with np.load(args.save, allow_pickle=False) as f:
        if not np.array_equal(f["frame"], w):
            raise ArithmeticError("changed frame")
        stored = f["delta"]
    delta_norm = float(np.linalg.norm(y-stored[0].T@stored[1]))
    high = (delta_norm+allowance)/scale
    if high > args.rtol or high > big["active_original_relative_F"]:
        raise ArithmeticError("stored correction failed the local error requirement")
    info = dict(
        large_sha256=sha(args.large_report), small_sha256=sha(args.small_report),
        pair_sha256=big["pair_sha256"], frame_shape=list(w.shape),
        embedded_small_initial_Eh=small["initial_loss_F_Eh"],
        crosscheck_difference_Eh=restricted,
        product_transition_abs_upper_Eh=0.5*(delta_norm+allowance),
        narrow_in_large_relative_range=[max(0.,err-allowance)/scale,(err+allowance)/scale],
        tolerance=args.rtol, max_rank=args.max_rank, rank=stored.shape[1],
        error_path_Eh=path, saved_delta_error_Eh=delta_norm,
        initial_local_relative=big["active_original_relative_F"],
        final_local_relative_range=[max(0.,delta_norm-allowance)/scale,high],
        stored_dtype=str(stored.dtype), file_sha256=sha(args.save),
        total_bytes=big["product_bytes"]+w.nbytes+stored.nbytes,
        local_bytes=w.nbytes+stored.nbytes, local_file_bytes=args.save.stat().st_size,
        scope="Full residual on the local table. FP32 reference loss included via "
              "triangle inequality. The smaller subspace is included in the larger.",
    )
    print(info["rank"], info["total_bytes"], info["narrow_in_large_relative_range"],
          info["final_local_relative_range"], flush=True)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(info, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("large", "small", "large-report", "small-report", "out", "save"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--rtol", type=float, default=1.e-7)
    p.add_argument("--max-rank", type=int, default=64)
    p.add_argument("--threads", type=int, choices=range(1,9), default=4)
    opt = p.parse_args()
    with threadpool_limits(limits=opt.threads):
        run(opt)
