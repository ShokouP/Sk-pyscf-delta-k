"""Remove the network score from two distinct calculation paths, 2026-12-27.

    python -B no_floor.py --out no-floor.json --native-tda
    python -B no_floor.py --src SOURCE --factors FACTORS --cases formaldehyde toluene --out two.json

SOURCE contains deltak/ and examples/. FACTORS holds the NPZ files produced
by get_table.py. Each h is the ALREADY WEIGHTED packed OO by VV exchange
table. The fixed-table comparison excludes J by supplying a zero OV factor.
The optional molecular TDA test uses real OV factors and native AO residuals.

If the released witness selects protection, its stored representation is
the unconditional projection below. For H[i,j,a,b] = h[(ij),(ab)], set
A[i,j] = sum_a H[i,j,a,a]/v and B[a,b] = sum_i H[i,i,a,b]/o
minus delta[a,b] tr(H)/(o*v). The action on an OV matrix X restores A X + X B
after subtracting those terms from H and rounding its residual to FP32.
The right factor is symmetric. This algebraic equivalence is conditional on
the branch. The array and vector tests record floating-point agreement for
the supplied tables. They provide no timing or universal selection claim.
"""

import argparse
from contextlib import contextmanager, ExitStack
import gc
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pyscf
from pyscf import dft, gto, lib
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parents[1]
CASES = ("formaldehyde", "acrolein", "acetone", "toluene", "uracil",
         "nitroaniline", "azobenzene", "caffeine")
SEED = 20261227
CAP_MB = 384.0


def digest(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


@contextmanager
def forbid_score():
    """Patch the definition and all loaded deltak aliases, then restore them."""
    original = witness.network_floor
    guard = dict(aliases=[], calls=0)

    def forbidden(*args, **kwargs):
        guard["calls"] += 1
        raise RuntimeError("network_floor called inside a no-score calculation")

    with ExitStack() as stack:
        for name, mod in tuple(sys.modules.items()):
            if mod is None or not (name == "deltak" or name.startswith("deltak.")):
                continue
            for attr, value in tuple(vars(mod).items()):
                if value is original:
                    stack.enter_context(patch.object(mod, attr, forbidden))
                    guard["aliases"].append(name + "." + attr)
        if tda.network_floor is not forbidden or witness.network_floor is not forbidden:
            raise RuntimeError("missing score guard")
        yield guard
        if guard["calls"]:
            raise RuntimeError("a forbidden call was caught by the solver")


def triangle(n):
    """Lower-packed symmetric table reconstructed by enumerating the triangle."""
    i, j = np.tril_indices(n)
    index = np.empty((n, n), dtype=np.intp)
    index[i, j] = index[j, i] = np.arange(len(i))
    return index


class AlwaysTrace:
    """Unconditional partial traces, with no score, norm gate or budget test.

    Takes ownership of h and overwrites it with the residual.
    """

    def __init__(self, h, o, v, ov):
        self.o, self.v, self.ov = o, v, ov
        d = o * v
        if d * d * 4 > CAP_MB * 1e6:
            raise MemoryError("FP32 table above the agreed cap")
        oo, vv = triangle(o), triangle(v)
        rows, cols = oo.diagonal(), vv.diagonal()
        # Both sums in packed coordinates use one copy of each diagonal.
        a = np.zeros(h.shape[0])
        b = np.zeros(h.shape[1])
        for col in cols:
            a += h[:, col]
        for row in rows:
            b += h[row, :]
        a /= v
        b /= o
        b[cols] -= np.sum(h[rows[:, None], cols]) / d
        self.left, self.right = a[oo], b[vv]
        for col in cols:
            h[:, col] -= a
        for row in rows:
            h[row, :] -= b
        # Write rows (i,a) against columns (j,b) directly from the packed map.
        self.k = np.empty((d, d), dtype=np.float32)
        for i in range(o):
            slab = h[oo[i][None, :, None], vv[:, None, :]]
            self.k[i * v:(i + 1) * v] = slab.reshape(v, d)
        self.stats = dict(occ=o, virtual=v, dimension=d, storage_dtype="float32",
                          dense_K_MB=self.k.nbytes / 1e6, selection="unconditional")

    def __call__(self, z):
        x = np.asarray(z, dtype=np.float64).reshape(-1, self.o * self.v)
        xx = x.reshape(-1, self.o, self.v)
        k = (x.astype(np.float32) @ self.k.T).astype(np.float64)
        k += (self.left @ xx + xx @ self.right).reshape(x.shape)
        return 2 * ((x @ self.ov.T) @ self.ov) - k


def released(h, o, v):
    """Use the released witness as written, bypassing only integral formation."""
    d = o * v
    numint = SimpleNamespace(rsh_and_hybrid_coeff=lambda xc, spin: (0.0, 1.0, 1.0))
    mf = SimpleNamespace(converged=True, mol=SimpleNamespace(spin=0, symmetry=False),
                         with_df=object(), mo_coeff=np.eye(o + v),
                         mo_occ=np.repeat([2, 0], [o, v]), xc="preweighted", _numint=numint)

    def fixed(df, co, cv, weight, need_j):
        if weight != 1 or not need_j or (co.shape[1], cv.shape[1]) != (o, v):
            raise RuntimeError("unexpected request for preweighted factors")
        return h.copy(), np.zeros((1, d))

    with patch.object(tda, "_tensor", fixed), patch.object(
        tda, "network_floor", wraps=tda.network_floor
    ) as score:
        response = tda.PairResponse(mf, mode="witness", cap_mb=CAP_MB, budget=16.0)
        return response, score.call_count


def difference(x, y):
    if x.shape != y.shape or x.dtype != y.dtype:
        raise ValueError("incompatible array layouts")
    worst, same_bits = 0.0, True
    for i in range(0, x.shape[0], 96):
        a, b = x[i:i + 96], y[i:i + 96]
        err = np.subtract(a, b, dtype=np.float64)
        maximum = float(np.abs(err, out=err).max())
        if not np.isfinite(maximum):
            raise FloatingPointError("nonfinite array comparison")
        worst = max(worst, maximum)
        same_bits = same_bits and np.array_equal(a.view(np.uint8), b.view(np.uint8))
    return dict(max_abs=worst, same_bits=bool(same_bits))


def fixed_test(folder, name):
    with np.load(folder / (name + ".npz"), allow_pickle=False) as data:
        o, v = int(data["o"].item()), int(data["v"].item())
        if min(o, v) < 1 or (o * v) ** 2 * 4 > CAP_MB * 1e6:
            raise ValueError("invalid or oversize input")
        h = np.ascontiguousarray(data["h"])
    if h.shape != (o * (o + 1) // 2, v * (v + 1) // 2) or h.dtype != np.float64:
        raise ValueError("expected a packed FP64 table")
    if not np.isfinite(h).all():
        raise ValueError("nonfinite packed table")
    checksum = sha256(memoryview(h).cast("B")).hexdigest()
    ref, calls = released(h, o, v)
    d = o * v
    x = np.random.default_rng(SEED).standard_normal((7, d))
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    y, y_batch = ref(x[:1]), ref(x)
    with forbid_score() as guard:
        alt = AlwaysTrace(h, o, v, np.zeros((1, d)))
        del h
        # If the witness is off there are no protected factors in that path.
        # The effective factors in its correction term are then both zero.
        left = ref.left if ref.protect else np.zeros_like(alt.left)
        right = ref.right if ref.protect else np.zeros_like(alt.right)
        diffs = dict(left=difference(left, alt.left), right=difference(right, alt.right),
                     k=difference(ref.k, alt.k), matvec=difference(y, alt(x[:1])),
                     batch=difference(y_batch, alt(x)))
    return dict(name=name, o=o, v=v, dimension=d, packed_h_sha256=checksum,
                release_score_calls=calls, released=ref.stats, guard=guard,
                differences=diffs, all_same_bits=all(z["same_bits"] for z in diffs.values()))


def ground_test(src):
    xyz = src / "examples" / "toluene.xyz"
    with forbid_score() as guard:
        mol = gto.M(atom=str(xyz), unit="Angstrom", basis="def2-svp", spin=0,
                    charge=0, max_memory=850, verbose=0)
        info, _ = deltak.solve(mol, method="delta", xc="PBE0", auxbasis="def2-svp-jkfit",
                               target="df", level=3, cheap=0, memory=850, cap_mb=CAP_MB)
    counts = info.get("update_counts", {})
    active = (info["disabled_reason"] is None
              and counts.get("tail", 0) + counts.get("low_rank", 0) > 0)
    return dict(name="toluene", xyz_sha256=digest(xyz), basis="def2-svp", guard=guard,
                used_incremental_response=active, update_counts=counts,
                **{k: info[k] for k in ("method", "xc", "target", "accepted", "energy",
                                         "grad", "gap", "fine_points", "auxbasis")})


def molecular_response(mf, *, mode, cap_mb, table_rtol):
    """Obtain actual DF factors and weight each exchange range exactly once."""
    if mode != "always_trace" or cap_mb != CAP_MB:
        raise ValueError("unexpected molecular response mode")
    co = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 2])
    cv = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 0])
    omega, long, short = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
    h, ov = tda._tensor(mf.with_df, co, cv, short, True)
    if omega:
        with mf.with_df.range_coulomb(omega) as lr:
            h += tda._tensor(lr, co, cv, long - short, False)[0]
    return AlwaysTrace(h, co.shape[1], cv.shape[1], ov)


def native_test(src):
    from scipy.optimize import linear_sum_assignment
    xyz = src / "examples" / "formaldehyde.xyz"
    opts = dict(nstates=3, tol=5e-7, cap_mb=CAP_MB, validate=True, residual_limit=4e-6)
    with forbid_score() as guard:
        mol = gto.M(atom=str(xyz), unit="Angstrom", basis="def2-svp", spin=0,
                    charge=0, max_memory=1600, verbose=0)
        mf = dft.RKS(mol, xc="CAM-B3LYP").density_fit()
        mf.max_memory = mf.with_df.max_memory = 1600
        mf.chkfile, mf.small_rho_cutoff, mf.grids.level = None, 0.0, 2
        mf.max_cycle, mf.conv_tol, mf.conv_tol_grad = 80, 1e-11, 1e-7
        mf.kernel()
        if not mf.converged:
            raise ArithmeticError("formaldehyde reference did not converge")
        native, x = tda.roots(mf, mode="native", **opts)
        # Change only the projected two-electron response in this process.
        # roots() still obtains each validation action from an unmodified TDA.
        with patch.object(tda, "PairResponse", molecular_response):
            always, y = tda.roots(mf, mode="always_trace", **opts)
    overlaps = np.abs(x.reshape(3, -1) @ y.reshape(3, -1).T)
    i, j = linear_sum_assignment(-overlaps)

    def clean(result):
        return {k: result[k] for k in ("mode", "eV", "oscillator", "residual_Eh")}

    return dict(name="formaldehyde", xyz_sha256=digest(xyz), basis="def2-svp", level=2,
                xc=mf.xc, scf_E_Eh=float(mf.e_tot), options=opts, guard=guard,
                native=clean(native), always_trace=clean(always), map_one_based=(j + 1).tolist(),
                matched_abs_overlap=overlaps[i, j].tolist(),
                matched_delta_eV=(np.array(always["eV"])[j] - native["eV"]).tolist(),
                matched_delta_oscillator=(np.array(always["oscillator"])[j]
                                          - native["oscillator"]).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--src", type=Path, default=ROOT)
    parser.add_argument("--factors", type=Path, default=ROOT / "runs" / "factors")
    parser.add_argument("--cases", choices=CASES, nargs="+", default=CASES)
    parser.add_argument("--skip-ground", action="store_true")
    parser.add_argument("--native-tda", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    if a.out.exists():
        parser.error("output already exists")
    if not all((a.factors / (name + ".npz")).is_file() for name in a.cases):
        parser.error("missing selected input, check --cases and --factors")
    sys.path.insert(0, str(a.src.resolve()))
    global deltak, tda, witness
    import deltak
    from deltak import tda, witness
    if Path(deltak.__file__).resolve().parent != (a.src / "deltak").resolve():
        raise ImportError("unexpected deltak package")
    lib.num_threads(1)
    report = dict(complete=False, numpy=np.__version__, pyscf=pyscf.__version__,
                  deltak=deltak.__version__, threads=lib.num_threads(), seed=SEED,
                  cases=a.cases, native_tda_requested=a.native_tda, ground_requested=not a.skip_ground,
                  fixed_scope="Preweighted exchange only. Zero J. One vector and a batch of seven.",
                  fixed=[], source_sha256=dict(control=digest(Path(__file__)), **{
                      key: digest(a.src / "deltak" / (key + ".py"))
                      for key in ("solver", "exchange", "tda", "witness")}))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1), a.out.open("x", encoding="utf8") as fp:
        def save():
            text = json.dumps(report, indent=2, allow_nan=False) + "\n"
            fp.seek(0)
            fp.write(text)
            fp.truncate()
            fp.flush()

        for name in a.cases:
            gc.collect()
            row = fixed_test(a.factors, name)
            report["fixed"].append(row)
            save()
            print(name, "selected", row["released"]["protected"],
                  "all_same_bits", row["all_same_bits"], flush=True)
        if not a.skip_ground:
            gc.collect()
            report["ground"] = ground_test(a.src)
            save()
            print("delta", report["ground"]["accepted"], report["ground"]["update_counts"], flush=True)
        if a.native_tda:
            gc.collect()
            report["native_tda"] = native_test(a.src)
            print("matched_delta_eV", report["native_tda"]["matched_delta_eV"], flush=True)
        report["complete"] = True
        save()


if __name__ == "__main__":
    main()
