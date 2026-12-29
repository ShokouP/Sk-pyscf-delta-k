# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Compare layout lower bounds with actual binary16 product payloads.

Generate the cache locally with transfer.py --cache. The cache is optional
for a fresh solve. All reported residuals refer to the whole restricted sector.
"""

import argparse, hashlib
from pathlib import Path
import numpy as np
import scipy.linalg as la
from transfer import screen, paired, right_scaling, norm, write, prepare, room
from profile_bound import cap as profile
from side import cap as removal

NAMES = ("atg", "elementary", "linear", "joint", "side")
TESTS = (0.001, 0.005, 0.01, 0.02, 0.03, 0.05)


def orientation_results(W):
    n = 18
    v = 36
    s, x, y = 6, 3, 3
    fixed = np.eye(v)[:, :n]
    last = np.eye(v)[:, n:]
    Q = la.eigh(np.einsum("aibi->ab", W.reshape(v, n, v, n)))[1]
    lo, hi = Q[:, :n], Q[:, ::-1][:, :n]

    def add(z, den):
        d = screen(z, den, n, n)
        c = d["cosine"]
        for label, u in (
            ("linear", profile("real", n, n, s, x, y)),
            ("joint", profile("complex", n, n, s, x, y)),
            ("side", removal(n, n, s, x, y)),
        ):
            q = float(u)
            d[label] = (
                max(0.0, c * np.sqrt(1 - q) - np.sqrt(q * (1 - c * c)))
                * d["target"]
                / den
            )
            d[label + "_q"] = q
        d.pop("targets")
        return d

    data = {}
    for name, U, V in [
        ("fixed", fixed, fixed),
        ("pair", (fixed + last) * np.sqrt(0.5), (fixed - last) * np.sqrt(0.5)),
        ("eigen", (hi + lo) * np.sqrt(0.5), (hi - lo) * np.sqrt(0.5)),
    ]:
        L = np.kron(U, np.eye(n))
        R = np.kron(V, np.eye(n))
        if name != "fixed":
            assert norm(L.T @ R) < 1e-10
        Z = (L.T @ W) @ R
        if name == "fixed":
            Z -= np.eye(n * n)
        den = la.norm(L.T @ W)
        data[name] = add(Z, den)
        B = right_scaling(Z, n, n)
        if B is not None:
            # When Z = V1 (x) O1 is the first paired term, B on either side
            # approximately whitens it. R is unchanged in the left case.
            data[name + "_right"] = add(Z @ B, den * la.svdvals(B)[0])
            data[name + "_left"] = add(B @ Z, la.norm(B @ (L.T @ W)))
    return data


def space(n, parity):
    u, v = np.tril_indices(n, 0 if parity == 1 else -1)
    idx = np.arange(len(u))
    Q = np.zeros((len(idx), n, n))
    Q[idx, u, v] = np.sqrt(0.5)
    Q[idx, v, u] = parity * np.sqrt(0.5)
    d = u == v
    Q[idx[d], u[d], v[d]] = 1
    return Q.reshape(len(u), -1)


def parity_svd(W, o, v):
    H = paired(W - np.eye(len(W)), o, v)
    items = []
    norm2 = 0.0
    for p in (1, -1):
        A = space(o, p)
        B = space(v, p)
        C = A @ H @ B.T
        norm2 += la.norm(C) ** 2
        u, b, z = la.svd(C, full_matrices=False)
        for k in range(5):
            a = (u[:, k] @ A).reshape(o, o) * np.sqrt(b[k])
            t = (z[k] @ B).reshape(v, v) * np.sqrt(b[k])
            if a.ravel()[np.argmax(abs(a))] < 0:
                a = -a
                t = -t
            items.append((p, b[k], a, t))
    assert abs(norm2 - la.norm(H) ** 2) < 1e-9
    return sorted(items, key=lambda t: -t[1])


def pack(items, tags):
    payload = bytearray()
    for p, _, a, b in items:
        if tags:
            payload.append(int(p == -1))
        elif p == -1:
            raise ValueError("Skew term needs a flag")
        for M in (a, b):
            t = M[np.tril_indices(len(M), 0 if p == 1 else -1)].astype("<f2")
            if not np.isfinite(t).all():
                raise ValueError("overflow")
            payload.extend(t.tobytes())
    return bytes(payload)


def read_payload(buf, tags, o=18, v=36, k=4):
    pos = 0
    out = []
    for _ in range(k):
        p = 1
        if tags:
            if buf[pos] not in (0, 1):
                raise ValueError("Invalid tag")
            p = 1 - 2 * buf[pos]
            pos += 1
        pair = []
        for n in (o, v):
            i, j = np.tril_indices(n, 0 if p == 1 else -1)
            M = np.zeros((n, n), dtype=float)
            M[i, j] = np.frombuffer(buf, dtype="<f2", count=len(i), offset=pos)
            pos += 2 * len(i)
            M[j, i] = p * M[i, j]
            pair.append(M)
        out.append(tuple(pair))
    if pos != len(buf) or not all(np.isfinite(b).all() for a in out for b in a):
        raise ValueError("Invalid binary16 payload")
    return out


def apply(items, b):
    # b[...,a,i] in virtual-major, occupied-minor order.
    ans = np.array(b, dtype=float, copy=True)
    for C, T in items:
        ans += T @ b @ C.T
    return ans


def reconstruct(items):
    return np.eye(648) + sum(np.kron(V, U) for U, V in items)


def digest(D, W, save_to=None):
    n, v = 18, 36
    assert W.shape == D.shape == (n * v, n * v)
    Id = np.eye(n * v)
    check = norm(D @ W - Id)
    if check > 1e-9 or norm(D - D.T) > 1e-10 or norm(W - W.T) > 1e-10:
        raise ArithmeticError("Inconsistent input")
    data = orientation_results(W)
    maxima = {k: max(r[k] for r in data.values()) for k in NAMES}
    results = {}

    def stats(A):
        return dict(
            residual=la.svdvals(Id - D @ A)[0], inverse_norm_error=la.norm(W - A)
        )

    terms = parity_svd(W, n, v)
    for mode in ("symmetric", "mixed"):
        room()
        use = mode == "mixed"
        t = [z for z in terms if z[0] == 1 or use][:4]
        exact = stats(reconstruct([(z[2], z[3]) for z in t]))
        buf = pack(t, use)
        if not use:
            assert len(buf) == 6696
        if save_to:
            dest = save_to / (mode + ".bin16")
            dest.parent.mkdir(exist_ok=True, parents=True)
            with dest.open("xb") as f:
                f.write(buf)
            buf = dest.read_bytes()
        arrays = read_payload(buf, use)
        M = reconstruct(arrays)
        rhs = np.random.default_rng(911).normal(size=(5, v, n))
        row = apply(arrays, rhs)
        err = norm(row.reshape(5, -1) - rhs.reshape(5, -1) @ M.T)
        assert err < 1e-10
        rounded = stats(M)
        gap = max(maxima[t] for t in NAMES if t != "atg") - rounded["residual"]
        results[mode] = dict(
            exact=exact,
            rounded=rounded,
            parity=[z[0] for z in t],
            action_error=err,
            sha256=hashlib.sha256(buf).hexdigest(),
            bytes=len(buf),
            margin=gap,
            separates=bool(gap > 1e-6),
            targets={
                str(a): dict(
                    passes=bool(rounded["residual"] <= a),
                    excluded_by=[k for k, b in maxima.items() if b > a + 1e-10],
                )
                for a in TESTS
            },
        )
    return dict(
        inverse_check=check,
        competitor_bytes=7776,
        individual=data,
        lower=maxima,
        actual=results,
    )


def cached(src, folder, save=False):
    dest = folder / (src.stem + ".json")
    if dest.exists():
        raise FileExistsError(dest.name)
    with np.load(src, allow_pickle=False) as f:
        q = digest(f["D"], f["W"], folder / src.stem if save else None)
    write(dest, q)
    print(
        src.stem,
        q["lower"],
        q["actual"]["symmetric"]["rounded"]["residual"],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--save-payload", action="store_true")
    a = p.parse_args()
    prepare()
    files = sorted(a.cache.glob("s66-*.npz"))
    if not files:
        p.error("First run transfer.py with --cache")
    for src in files:
        cached(src, a.output, a.save_payload)
