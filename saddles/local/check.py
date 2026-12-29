# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Independent full-space readout, controlled degeneracies and random tests."""

import argparse
import json
import math
from pathlib import Path
import numpy as np
from oxygen import B, CM, HASHES, SITES, masssets, read, sym, direct, combine
from paired import Family, bound, ritz, schur


def dense(A, x, m):
    # Independent construction via a mass-weighted constraint nullspace.
    root = np.sqrt(np.repeat(m, 3))
    other = np.vstack([np.eye(3)] * len(x))
    offset = x - np.average(x, axis=0, weights=m)
    turns = np.stack([np.cross(offset, u).ravel() for u in np.eye(3)], axis=1)
    rigid = np.column_stack([other, turns]) * root[:, None]
    Q, s, V = np.linalg.svd(rigid.T, full_matrices=True)
    assert min(s) > 1e-5
    W = V[6:].T / root[:, None]
    return np.linalg.eigvalsh(sym(W.T @ A @ W))


def value(e, saddle, bell):
    # Independent factorization into zero-point, thermally excited and
    # frequency-product terms. Only ratios between equal-size spectra are used.
    n = int(saddle)
    assert (e < 0).sum() == n
    z = B * np.sqrt(e[n:]) / 2
    val = math.fsum(np.log(2 * z) - z - np.log(-np.expm1(-2 * z)))
    if n:
        x = B * math.sqrt(-e[0]) / 2
        val += 0.5 * math.log(-e[0])
        if bell:
            val += math.log(x / math.sin(x))
    return val


def close_to_interval(x, interval, tol=2e-10):
    a, b = interval
    if not a <= b or not a - tol <= x <= b + tol:
        raise ArithmeticError((a, x, b))


def recheck(data, path):
    report = json.loads(path.read_bytes())
    assert report["sources"] == HASHES
    reads = {}
    for key in HASHES:
        A, x, m, ids, avg, original = read(data, key)
        saddle = key != "phno2"
        r = report["systems"][key]
        assert r["queries"] == sum(r["query_blocks"]) == r["trace"][-1]["p"] + 6
        assert r["trace"][-1]["width"] <= report["limit"]
        assert all(
            "width" not in t or t["width"] > report["limit"] for t in r["trace"][:-1]
        )
        e = dense(A, x, avg)
        err = max(
            abs(
                np.sort(original)
                - np.sort(np.r_[np.zeros(6), np.sign(e) * np.sqrt(abs(e)) * CM])
            )
        )
        assert err < 0.001
        es = {label: dense(A, x, d) for label, d in masssets(m, ids)}
        if saddle:
            for label, z in es.items():
                close_to_interval(-z[0], r["roots"][label], 2e-12)
        for correction in [False, True]:
            val = {label: value(z, saddle, correction) for label, z in es.items()}
            rho = {label: val[label] - val["light"] for label in SITES}
            for label, s in rho.items():
                close_to_interval(
                    s, r["bell_log_rho" if correction else "log_rho"][label]
                )
            reads[key, correction] = {k: [v, v] for k, v in rho.items()}
    error = 0.0
    for key in ("ts2", "ts1b"):
        for flag in (False, True):
            z = combine(reads["phno2", flag], reads[key, flag])
            print(
                key,
                "Bell" if flag else "direct",
                *[round(vals[0], 10) for vals in z.values()],
            )
            for tag, (x, _) in z.items():
                cmp = report["comparison"][key]
                result = cmp["kie"][tag]
                interval = cmp["bell"][tag] if flag else result["interval"]
                close_to_interval(x, interval)
                if not flag:
                    assert abs(result["reference"] - x) < 2e-10
                    assert max(abs(t - x) for t in interval) < 1e-4
                    error = max(error, abs(math.fsum(interval) / 2 - x))
    print("Maximum uncorrected midpoint error", error)


def synthetic():
    rng = np.random.default_rng(72561)
    count = 0
    for d in (8, 17, 27):
        for p in (3, 6):
            for saddle in (0, 1):
                for rep in range(12):
                    Q = np.linalg.qr(rng.normal(size=(d, d)))[0]
                    V = Q[:, :p]
                    C = np.diag(rng.uniform(0.08, 0.8, d - p))
                    env = []
                    for i in range(2):
                        T = np.eye(p) * 0.06
                        T[0, 0] = -0.11 + 0.02 * i if saddle else 0.04
                        Z = rng.normal(size=(d - p, p)) * 0.002
                        if rep == 0:
                            Z.fill(0.0)
                        A = Q @ np.block([[T, Z.T], [Z, C]]) @ Q.T
                        e = np.linalg.eigvalsh(A)
                        k = ritz(V, A @ V, saddle)
                        assert (e < 0).sum() == saddle
                        if saddle:
                            close_to_interval(-e[0], k["root"], 1e-12)
                        env.append((k, e))
                    (a, e), (h, f) = env
                    for b in (0.7, 4.0, 11.0):
                        calc = bound(a, h, b)
                        close_to_interval(direct(e, f, b), calc["log_rho"])
                        count += 1
    try:
        schur({}, {}, 1, 1)
    except ValueError:
        pass
    else:
        raise AssertionError("Unresolved first shift did not fail closed")
    # A negative mode invisible to every seed must not produce a saddle estimate.
    X = np.eye(5)
    assert ritz(X[:, :2], np.diag([1, 2, 3, 4, -1]) @ X[:, :2], True)["root"] is None
    # Independent check of the moving internal space on a nonphysical,
    # translation- and rotation-violating positive definite matrix.
    for n in [5, 10, 19]:
        x = rng.normal(size=(n, 3))
        m = rng.uniform(1, 30, n)
        m2 = m.copy()
        m2[0] *= 2
        m2[-1] *= 0.8
        R = rng.normal(size=(3 * n, 3 * n))
        A = R.T @ R + np.eye(3 * n)
        f = Family(lambda v: A @ v, x, m, dict(light=m, changed=m2), [0, n - 1])
        if f.seed.shape[1] != f.dim:
            f.add(np.eye(f.dim))
        for tag, s in [("light", m), ("changed", m2)]:
            w = np.linalg.eigvalsh(sym(f.V.T @ f.image(tag)))
            np.testing.assert_allclose(w, dense(A, x, s), atol=5e-12, rtol=1e-11)
    print("Synthetic thermal intervals checked", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, nargs="?")
    p.add_argument(
        "--result", type=Path, default=Path(__file__).parent / "results" / "paired.json"
    )
    a = p.parse_args()
    synthetic()
    if a.directory:
        recheck(a.directory, a.result)
