# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Build a binary16 approximate response map without constructing the inverse.

The source is a callable yielding (slice, rows of D=I-A) with virtual-major
indices. Produce it from CT.panels(np.ones(648)) for RHF or replay a dense
matrix for an offline check. Only the first route avoids storing A.
"""

from functools import lru_cache
import hashlib

import numpy as np
import scipy.linalg as la
from choose import pack, read_payload, apply


@lru_cache(maxsize=None)
def pairs(n, parity):
    i, j = np.tril_indices(n, 0 if parity == 1 else -1)
    u = np.where(i == j, 0.5, 2 ** (-0.5))
    return i, j, u


def compact(x, p):
    i, j, u = pairs(x.shape[-1], p)
    return (x[..., i, j] + p * x[..., j, i]) * u


def restore(v, n, p):
    i, j, u = pairs(n, p)
    x = np.zeros(v.shape[:-1] + (n, n))
    x[..., i, j] = v * np.where(i == j, 1.0, u)
    x[..., j, i] = x[..., i, j] * p
    return x


def basis(rows, L, n, v):
    if (
        L.start % n
        or L.stop % n
        or L.step not in (1, None)
        or rows.shape != (L.stop - L.start, n * v)
    ):
        raise ValueError("Use contiguous panels of complete virtual orbitals")
    return rows.reshape(-1, n, v, n).transpose(0, 2, 1, 3)


def admit(z, eps):
    """Count positive eigenvalues by a sign projection on a panel.

    z has the rows of D, with corresponding identity subtracted by the caller.
    F and H are Q^t z Q and Q^t z^2 Q. The tested PSD multiplier solves a
    small Lyapunov equation on the numerical range of H before clipping.
    """
    F, H = z
    vals, u = la.eigh(H)
    den = vals[:, None] + vals[None, :]
    w = (u.T @ F) @ u
    s = np.divide(2 * w, den, out=np.zeros_like(w), where=den > eps)
    ds, v = la.eigh((s + s.T) * 0.5)
    t = u @ v
    y = (t * ds.clip(0)) @ t.T
    return float(2 * np.sum(y * F) - np.sum(y * (H @ y)))


def counts(z, L, taus):
    m = len(z)
    h = z @ z.T
    f = z[:, L]
    f = (f + f.T) * 0.5
    idx = np.arange(m)
    d = f[idx, idx]
    var = (h[idx, idx] - d * d).clip(0)
    out = []
    for tau in taus:
        r = (np.abs(d) - tau).clip(0) ** 2
        diag = np.divide(r, var + r, out=np.zeros_like(r), where=(var + r) > 0)
        block = 0.0
        for s in (1, -1):
            F = s * f - tau * np.eye(m)
            H = h - 2 * s * tau * f + tau * tau * np.eye(m)
            block += max(0.0, admit((F, H), 1e-14))
        out.append(max(block, float(diag.sum())))
    return np.array(out)


def sweep(source, k=8, o=18, v=36, taus=(0.001, 0.005, 0.01, 0.02, 0.03, 0.05)):
    """Two passes. Paired SVD by an occupied Gram, separated by parity."""
    pmm = (1, -1)
    gram = {p: np.zeros((len(pairs(o, p)[0]),) * 2) for p in pmm}
    nrow = 0
    score = np.zeros(len(taus))
    frob_sq = 0.0
    for L, Z in source():
        if L.start != nrow:
            raise ValueError("Missing or overlapping panel")
        M = basis(Z, L, o, v)
        for p in pmm:
            B = compact(M, p).reshape(-1, len(gram[p]))
            gram[p] += B.T @ B
        frob_sq += float(np.sum(Z * Z))
        score += counts(Z, L, taus)
        nrow = L.stop
    if nrow != o * v:
        raise ValueError("Incomplete panel stream")
    cand = []
    for p in pmm:
        s, U = la.eigh(gram[p])
        cand.extend(
            (s[i], p, U[:, i]) for i in range(max(0, len(s) - k), len(s)) if s[i] > 0
        )
    cand = sorted(cand, key=lambda a: -a[0])[:k]
    if not cand:
        raise ArithmeticError("Zero residual")
    work = {}
    for p in pmm:
        cols = [u for s, q, u in cand if p == q]
        if cols:
            work[p] = np.array(cols), np.zeros((len(cols), v, v))
    nrow = 0
    for L, Z in source():
        if L.start != nrow:
            raise ValueError("Inconsistent panel order")
        M = basis(Z, L, o, v)
        for p, (U, V) in work.items():
            B = compact(M, p).reshape(-1, U.shape[-1])
            V[:, L.start // o : L.stop // o, :] = (U @ B.T).reshape(len(U), -1, v)
        nrow = L.stop
    if nrow != o * v:
        raise ValueError("Incomplete panel stream")
    terms = []
    for p, (U, V) in work.items():
        for x, y in zip(restore(U, o, p), V, strict=True):
            y = (y + p * y.T) * 0.5
            terms.append((x, y))
    capture = sum(la.norm(y) ** 2 for _, y in terms)
    if abs(capture - sum(s for s, _, _ in cand)) > 1e-8 * max(1.0, capture):
        raise ArithmeticError(
            "The operator must be symmetric and the stream replayable"
        )
    diag = dict(
        passes=2,
        gram_entries=sum(g.size for g in gram.values()),
        retained=len(terms),
        parities=[p for _, p, _ in cand],
        D_frobenius=float(np.sqrt(frob_sq)),
        discarded_F=float(np.sqrt(max(0.0, frob_sq - capture))),
        rank_scores=[
            dict(tolerance=t, score=float(x), lower=int(np.ceil(x - 1e-7)))
            for t, x in zip(taus, score, strict=True)
        ],
    )
    return terms, diag


def reduce_products(terms, k, even=False):
    """SVD of the symmetrized product sum. Discard only after summing."""
    A, B = (np.stack(x) for x in zip(*terms, strict=True))
    output = []
    for p in (1,) if even else (1, -1):
        L, R = compact(A, p).T, compact(B, p).T
        q, a = la.qr(L, mode="economic")
        t, b = la.qr(R, mode="economic")
        U, s, V = la.svd(a @ b.T, full_matrices=False)
        for i in range(min(len(s), k)):
            u = restore((q @ U[:, i]) * np.sqrt(s[i]), A.shape[1], p)
            v = restore((t @ V[i]) * np.sqrt(s[i]), B.shape[1], p)
            if u.ravel()[np.argmax(abs(u))] < 0:
                u = -u
                v = -v
            output.append((p, float(s[i]), u, v))
    return sorted(output, key=lambda item: -item[1])[:k]


def fit(D, k=8, degree=5, num=4):
    """Neumann recursion X <- D + sym(D X), recompressed at each step."""
    if not (k >= num > 0 and degree >= 1):
        raise ValueError("Check internal rank, degree and number of retained products")
    X = []
    path = []
    for j in range(degree):
        terms = D + [(a @ c, b @ d) for a, b in D for c, d in X]
        items = reduce_products(
            terms, num if j == degree - 1 else k, even=(j == degree - 1)
        )
        X = [(u, v) for _, _, u, v in items]
        path.append([s for _, s, _, _ in items])
    if len(items) != num:
        raise ValueError("Insufficient candidate products")
    buf = pack(items, False)
    terms = read_payload(buf, False, k=num, o=X[0][0].shape[0], v=X[0][1].shape[0])
    return (
        terms,
        buf,
        dict(
            degree=degree,
            internal=k,
            products=num,
            kept_singular_values=path,
            bytes=len(buf),
            sha256=hashlib.sha256(buf).hexdigest(),
        ),
    )


def residual_stream(source, terms):
    """Use the symmetry of the applied map to compute I-A(I+T) by panels."""
    o = terms[0][0].shape[0]
    v = terms[0][1].shape[0]

    def stream():
        for L, Z in source():
            # Use -A = D-I to avoid a separate product stack.
            P = Z.copy()
            i = np.arange(len(P))
            P[i, i + L.start] -= 1
            R = apply(terms, P.reshape(len(P), v, o)).reshape(len(P), -1)
            R[i, i + L.start] += 1
            yield L, R

    return stream


def dense_source(A, width=36):
    """Offline reference, equal to the streamed D=I-A in exact arithmetic."""

    def stream():
        for j in range(0, len(A), width):
            q = slice(j, min(j + width, len(A)))
            z = -A[q].copy()
            i = np.arange(len(z))
            z[i, i + j] += 1
            yield q, z

    return stream


def test_matrix(A, k=8, degree=5, certificate=False):
    """With a supplied dense A, check streamed results against independent SVD."""
    src = dense_source(A)
    d = len(A)
    if A.shape != (648, 648) or la.norm(A - A.T) > 1e-8:
        raise ValueError("Expected a symmetric 648 square")
    terms, info = sweep(src, k)
    fit_terms, _, diag = fit(terms, k, degree)
    stream = residual_stream(src, fit_terms)
    R = np.vstack([block for _, block in stream()])
    true = np.eye(d) - A @ (np.eye(d) + sum(np.kron(y, x) for x, y in fit_terms))
    defect = la.norm(true - R)
    if defect > 1e-9:
        raise ArithmeticError(("Panel residual", defect))
    ref = float(la.svdvals(true)[0])
    spectrum = la.eigvalsh(A)
    count = abs(1 - spectrum)
    for p in info["rank_scores"]:
        p["direct"] = int((count > p["tolerance"]).sum())
        if p["lower"] > p["direct"]:
            raise ArithmeticError(("Rank bound", p))
    result = dict(
        first_pass=info,
        fit=diag,
        residual=ref,
        replay_F=float(defect),
        min_distance_identity=float(count.min()),
    )
    if certificate:
        from panel_test import certify

        z = certify(stream, d, 36)
        if z["upper"] < ref - 1e-9 or z["lower"] > ref + 1e-9:
            raise ArithmeticError("Norm certificate mismatch")
        result["bound"] = z
    return result


def cached(src, folder, certificate=False):
    from full import write

    dest = folder / (src.stem + ".json")
    if dest.exists():
        raise FileExistsError(dest.name)
    with np.load(src, allow_pickle=False) as z:
        ans = test_matrix(z["D"], certificate=certificate)
    write(dest, ans)
    print(
        src.stem,
        ans["residual"],
        ans.get("bound", {}).get("upper"),
        [row["lower"] for row in ans["first_pass"]["rank_scores"]],
        flush=True,
    )


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    from full import prepare, room

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--certificate", action="store_true")
    a = p.parse_args()
    prepare()
    for path in sorted(a.cache.glob("s66-*.npz")):
        room()
        cached(path, a.output, a.certificate)
