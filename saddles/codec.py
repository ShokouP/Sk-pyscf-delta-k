# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Serialize the joint H3 and D3 internal quadratic forms of two C3v molecules.
The coefficient payload assumes shared Cartesian geometry, atom order and masses.
"""

from pathlib import Path
import argparse
import itertools
import json
import math
import struct
import numpy as np
from isotopes import operators, variants, proj, row, encode
from review import basis
from rates import sym
from rounding import derivative, load, ROOT
from sensitivity import assess, CASES


def complete(projector, n):
    """Ordered columns of a projector. Two-pass deterministic Gram-Schmidt."""
    cols = []
    for v in projector.T:
        w = v.copy()
        for _ in range(2):
            for u in cols:
                w -= u * (u @ w)
        if np.linalg.norm(w) > 1.0e-9:
            cols.append(w / np.linalg.norm(w))
        if len(cols) == n:
            break
    if len(cols) != n:
        raise ValueError("Insufficient independent axes")
    X = np.column_stack(cols)
    assert np.linalg.norm(X @ X.T - projector) < 1.0e-8
    return X


def factors(c):
    d = c["model"]
    x = np.asarray(c["xyz"])
    n = len(x)
    if n not in [5, 6] or d["orientation"] != "vert":
        raise ValueError("Geometry")
    assert d["symbols"][1:4] == ["H"] * 3 and d["mass"][1:4] == [d["mass"][1]] * 3
    G = list(operators(c))
    I, r, _, f, _, _ = G
    P = proj(n)
    three = (I + r + r.T) / 3
    a = complete(sym(P @ three @ (I + f) @ P / 2), n - 2)
    e = complete(sym(P @ (I - three) @ (I + f) @ P / 2), n - 1)
    axis = np.array([0.0, 1.0, -1.0]) / np.sqrt(2.0)

    def normal(m):
        center = np.average(x, axis=0, weights=m)
        w = (m[:, None] * np.cross(axis, x - center)).ravel()
        v = e.T @ w
        assert np.linalg.norm(e @ v - w) < 1.0e-9 and np.linalg.norm(v) > 1.0e-10
        return v / np.linalg.norm(v)

    mm = dict(variants(c))
    u, v = normal(mm["d0"]), normal(mm["d3"])
    if u @ v < 0:
        v = -v
    if 1 - u @ v < 1.0e-10:
        raise ValueError("Coincident normals need another dimension count")
    z = (u + v) / np.linalg.norm(u + v)
    Q = np.column_stack([z, complete(np.eye(n - 1) - np.outer(z, z), n - 2)])
    B = sym(np.outer(Q.T @ u, Q.T @ v))
    assert B[0, 0] > 0.499999
    Y = e @ Q
    Z = (2 * r + I) @ Y / np.sqrt(3.0)
    for m in [mm["d0"], mm["d3"]]:
        W = basis(x, m)[1]
        assert np.linalg.norm(W.T @ (Y @ B @ Y.T + Z @ B @ Z.T) @ W) < 1.0e-10
    return a, Y, Z, B / B[0, 0], float(u @ v)


def frame(c):
    a, Y, Z, null, cosine = factors(c)

    def unit(U, i, j):
        W = np.outer(U[:, i], U[:, j])
        return W if i == j else W + W.T

    def columns(U):
        return list(itertools.combinations_with_replacement(range(U.shape[1]), 2))

    upper = columns(a)
    lower = columns(Y)[1:]
    atoms = np.array(
        [unit(a, i, j) for i, j in upper]
        + [unit(Y, i, j) + unit(Z, i, j) for i, j in lower]
    )
    assert len(atoms) == {5: 15, 6: 24}[len(c["xyz"])]

    def extract(K):
        P = sym(a.T @ K @ a)
        D = sym((Y.T @ K @ Y + Z.T @ K @ Z) / 2)
        D = D - D[0, 0] * null
        return np.array([P[i, j] for i, j in upper] + [D[i, j] for i, j in lower])

    return atoms, extract, cosine


def decode(A, coeff):
    if len(coeff) != len(A) or not np.isfinite(coeff).all():
        raise ValueError("Coefficients")
    return sym(np.tensordot(coeff, A, axes=1))


def unpack(centers, blob, code="e"):
    if code not in ("e", "f", "d") or len(centers) != 2:
        raise ValueError("Type")
    values = struct.unpack("<39" + code, blob)
    assert [len(c["xyz"]) for c in centers] == [5, 6]
    return [
        decode(frame(c)[0], v)
        for c, v in zip(centers, (values[:15], values[15:]), strict=True)
    ]


def adjacent(v, g, limit=2):
    nearest = v.astype(np.float16).astype(float)
    assert np.isfinite(nearest).all()
    alternatives = []
    for j, (x, y) in enumerate(zip(v, nearest, strict=True)):
        if x == y:
            continue
        direction = np.float16(np.inf if x > y else -np.inf)
        other = float(np.nextafter(np.float16(y), direction))
        assert np.isfinite(other) and (other - x) * (y - x) <= 0
        alternatives.append(
            (j, other, g[j] * (other - y), (other - x) ** 2 - (y - x) ** 2)
        )
    target = float(g @ (nearest - v))
    best = (abs(target), 0.0, ())
    for k in range(1, limit + 1):
        for cand in itertools.combinations(alternatives, k):
            loss = abs(target + math.fsum(p[2] for p in cand))
            tie = math.fsum(p[3] for p in cand)
            best = min(best, (loss, tie, cand))
    out = nearest.copy()
    for j, z, _, _ in best[2]:
        out[j] = z
    return out


def prepare(c, H, T):
    A, extract, cos = frame(c)
    v = extract(H)
    K = decode(A, v)
    g = np.einsum("ijk,jk->i", A, derivative(c, K, T))
    choices = {
        "double": v,
        "single": v.astype(np.float32),
        "half": v.astype(np.float16),
        "half2": adjacent(v, g),
    }
    missing = {}
    mm = dict(variants(c))
    for key, m in mm.items():
        W = basis(np.array(c["xyz"]), m)[1]
        d = np.linalg.norm(W.T @ (K - H) @ W)
        diff = max(abs(row(c, K, m)["cm1"] - row(c, H, m)["cm1"]))
        if key in ("d0", "d3"):
            assert d < 1.0e-10 and diff < 1.0e-6
        missing[key] = {"form_frobenius": d, "max_cm1": diff}
    return (
        K,
        choices,
        dict(
            normal_cos=cos,
            variants=missing,
            flipped=[
                i
                for i, (a, b) in enumerate(
                    zip(choices["half"], choices["half2"], strict=True)
                )
                if a != b
            ],
        ),
    )


def analyze(inputs, T):
    centers = [c for c, H in inputs]
    entries = [prepare(c, H, T) for c, H in inputs]
    for key, typ in (("double", "d"), ("single", "f"), ("half", "e"), ("half2", "e")):
        blob = struct.pack("<39" + typ, *np.concatenate([e[1][key] for e in entries]))
        decoded = unpack(centers, blob, typ)
        comparisons = [
            (c, e[0], H) for c, e, H in zip(centers, entries, decoded, strict=True)
        ]
        result = assess(comparisons, T)
        if result["valid"]:
            t = result["base"]
            result["sign_preserved"] = bool((t - 1) * (t + result["delta"] - 1) > 0)
        yield dict(
            storage=key,
            code=typ,
            payload=blob.hex(),
            bytes=len(blob),
            reference_checks=[e[2] for e in entries],
            **result,
        )


def context(inputs):
    result = []
    for c, _ in inputs:
        result.append(
            dict(
                xyz=c["xyz"],
                model={
                    k: c["model"][k]
                    for k in ("mass", "symbols", "orientation", "charge")
                },
            )
        )
    return result


def parse_record(rec, T=None):
    from rates import partial, ratio

    if rec["format"] != "halide-39-v1":
        raise ValueError("Archive type")
    temp = T if T is not None else rec["T"]
    if not np.isfinite(temp) or temp <= 0:
        raise ValueError("Temperature")
    centers = rec["centers"]
    decoded = unpack(centers, bytes.fromhex(rec["payload"]), rec["code"])
    values = [
        partial(c, H, temp, False, j)
        for j, (c, H) in enumerate(zip(centers, decoded, strict=True))
    ]
    direct = ratio(*values)
    return dict(
        T=temp,
        k_H_over_k_D=direct["k_H_over_k_D"],
        factors=direct["factors"],
        spectra_cm1=[dict(H=a["H"], D=a["D"]) for a in values],
    )


def archive(inputs, T, measurement):
    return dict(
        format="halide-39-v1",
        T=T,
        centers=context(inputs),
        code=measurement["code"],
        payload=measurement["payload"],
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path)
    p.add_argument("--method", choices=["pbe0", "6d", "5d", "svpd"], default="pbe0")
    p.add_argument("--read", type=Path)
    p.add_argument("--save", type=Path)
    p.add_argument("--temperature", type=float)
    p.add_argument("--json", action="store_true")
    p.add_argument("cases", nargs="*")
    a = p.parse_args()
    if a.read is not None:
        y = parse_record(json.loads(a.read.read_bytes()), a.temperature)
        print(json.dumps(y, default=encode, allow_nan=False, indent=2))
        return
    root = a.data or (ROOT if a.method == "pbe0" else ROOT.parent / "controls")
    cases = a.cases or (list(CASES) if a.method == "pbe0" else ["fcl"])
    if a.save:
        a.save.mkdir(parents=True, exist_ok=True)
    for case in cases:
        inputs, T = load(root, case, a.method)
        if a.temperature is not None:
            T = a.temperature
        for obs in analyze(inputs, T):
            rec = archive(inputs, T, obs)
            if obs["valid"]:
                check = parse_record(rec)
                assert abs(check["k_H_over_k_D"] - obs["base"] - obs["delta"]) < 1e-10
            if a.save:
                f = a.save / f"{case}-{a.method}-{obs['storage']}.json"
                with f.open("x", encoding="utf8", newline="\n") as fp:
                    fp.write(json.dumps(rec, default=encode, allow_nan=False) + "\n")
            if a.json:
                print(
                    json.dumps(
                        dict(case=case, T=T, method=a.method, **obs),
                        default=encode,
                        allow_nan=False,
                    )
                )
            else:
                print(
                    case,
                    a.method,
                    obs["storage"],
                    obs["bytes"],
                    *[
                        f"{obs[n]:.6g}" if obs.get(n) is not None else "-"
                        for n in ("max_cm1", "delta", "limit")
                    ],
                    obs["passed"],
                    obs.get("sign_preserved"),
                    obs["certified"],
                )


if __name__ == "__main__":
    main()
