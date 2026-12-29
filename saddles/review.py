"""Recompute frequencies from raw gradients and orbit generators using NumPy alone."""

import argparse
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parent / "data"


def read(f):
    return json.loads(f.read_bytes())


def maps(c, g):
    x = np.array(c["xyz"])
    d = c["model"]
    sy = d["symbols"]
    Q = np.array(d["axes"])
    a = np.sqrt(3) / 2
    r = Q @ np.array([[-0.5, -a, 0], [a, -0.5, 0], [0, 0, 1]]) @ Q.T
    s = Q @ np.diag([1, -1, -1]) @ Q.T
    h = Q @ np.diag([1, 1, -1]) @ Q.T
    if d["orientation"] == "diag":
        pairs = [
            np.linalg.matrix_power(r, j) @ u for j in range(3) for u in (np.eye(3), s)
        ]
        expected = set(("r", "s"))
    elif d["orientation"] == "ax":
        pairs = [np.eye(3), s, h, h @ s]
        expected = set(("s", "h", "v"))
    else:
        raise ValueError(d["orientation"])
    assert {k for k, v in g["op"].items() if v["compatible"]} == expected
    for op in pairs:
        assert np.allclose(op, op.round(), rtol=0, atol=1e-10)
        T = np.zeros((x.size, x.size))
        for j, v in enumerate(x):
            z = op @ v
            i = np.linalg.norm(x - z, axis=1).argmin()
            assert np.linalg.norm(z - x[i]) < 1e-10 and sy[i] == sy[j]
            T[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = op
        assert np.linalg.norm(T.T @ T - np.eye(len(T))) < 1e-10
        yield T


def basis(x, m):
    w = x - np.average(x, weights=m, axis=0)
    R = np.column_stack(
        [np.tile(np.eye(3), (len(m), 1)), *[np.cross(w, v).ravel() for v in np.eye(3)]]
    )
    mt = np.repeat(m, 3)[:, None]

    def null(A):
        _, s, u = np.linalg.svd(A.T, full_matrices=True)
        assert min(s) > 1e-9
        return u[6:].T

    return null(mt * R), null(np.sqrt(mt) * R) / np.sqrt(mt)


def cart(c, raw):
    assert np.array_equal(c["xyz"], raw["xyz"])
    assert np.array_equal(c["model"]["mass"], raw["mass"])
    assert c["model"]["symbols"] == raw["symbols"]
    assert c["solution"]["maxG"] <= 1e-5 and c["solution"]["residual"] <= 3e-9
    assert all(u["gap"] > 0 and u["residual"] <= 3e-9 for u in raw["log"])
    d = np.array(raw["plus"]) - raw["minus"]
    D = d.reshape(len(d), -1) / (2 * raw["step"])
    return (D + D.T) / 2


def spectrum(H, W):
    return np.linalg.eigh(W.T @ ((H + H.T) / 2) @ W)


def freq(spec):
    e = spec[0]
    return np.sign(e) * np.sqrt(abs(e)) * 5140.48714371583


def delta(a, b):
    return float(np.max(abs(freq(a) - freq(b))))


def panel(root, path):
    p = read(path)
    tag = p["tag"]
    c = read(root / "centres" / f"{tag}.json")
    d = c["model"]
    grid = read(root / "grid" / f"{tag}.json")
    raw = read(root / "cart" / f"{tag}.json")
    gr = list(maps(c, grid))
    assert len(p["log"]) == 2 * len(p["plus"])
    assert all(z["residual"] <= 3e-9 and z["gap"] > 0 for z in p["log"])
    xyz = np.array(c["xyz"])
    U, W = basis(xyz, d["mass"])
    A = cart(c, raw)
    ref = spectrum(A, W)
    assert sum(ref[0] < 0) == 1 and min(abs(ref[0])) > 0
    X = np.array(p["X"])
    q = X.shape[1]
    assert np.linalg.norm(X.T @ X - np.eye(q)) < 1e-10
    assert np.linalg.norm(U @ (U.T @ X) - X) < 1e-10
    M = np.vstack([(U.T @ T @ X).T for T in gr])
    assert np.linalg.matrix_rank(M) == U.shape[1]
    if d["orientation"] == "diag":
        assert np.linalg.norm(M @ M.T - np.eye(len(M))) < 1e-10
    g0 = np.asarray(p["gradient"]).reshape(-1, 1)
    assert np.array_equal(g0.ravel(), np.asarray(raw["gradient"]).ravel())
    plus, minus = [np.asarray(p[s]).reshape(q, -1).T for s in ("plus", "minus")]
    checks = {}
    for kind, Y in [
        ("central", (plus - minus) / (2 * p["step"])),
        ("plus", (plus - g0) / p["step"]),
        ("minus", (g0 - minus) / p["step"]),
    ]:
        N = np.vstack([(U.T @ T @ Y).T for T in gr])
        K = np.linalg.lstsq(M, N, rcond=None)[0]
        H = U @ ((K + K.T) / 2) @ U.T
        est = spectrum(H, W)
        saved = p["analysis"][kind]
        assert np.max(abs(freq(est) - saved["freq"])) < 1e-6
        err = delta(est, ref)
        assert abs(saved["max_cm1"] - err) < 1e-6
        checks[kind] = err
        if kind == "central":
            cos = abs(est[1][:, 0] @ ref[1][:, 0])
            assert abs(cos - saved["overlap"]) < 1e-10
            checks.update(
                negative=int(sum(est[0] < 0)),
                overlap=float(cos),
                imag=float(-freq(est)[0]),
            )
            hf = root / "cart" / f"{tag}-h0.0015.json"
            if hf.exists():
                B = cart(c, read(hf))
                checks["vs_half"] = delta(est, spectrum(B, W))
                checks["vs_extrap"] = delta(est, spectrum((4 * B - A) / 3, W))
                checks["reference_drift"] = delta(ref, spectrum(B, W))
    return dict(tag=tag, q=q, h=p["step"], ref_imag=float(-freq(ref)[0]), **checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT)
    a = ap.parse_args()
    files = sorted((a.data / "probes").glob("*.json"))
    if not files:
        raise ValueError("No stencil records")
    for f in files:
        print(json.dumps(panel(a.data, f), allow_nan=False))
