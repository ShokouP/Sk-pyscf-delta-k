"""Grid-admissible molecular symmetry and the internal Hessian reconstruction."""

import numpy as np
from itertools import product
from system_d3 import WAVENUMBER


def rigid(xyz):
    x = np.asarray(xyz)
    y = x - x.mean(axis=0)
    return np.column_stack(
        [np.tile(np.eye(3), (len(x), 1)), *[np.cross(a, y).ravel() for a in np.eye(3)]]
    )


def internal(xyz, mass):
    m = np.repeat(mass, 3)
    R = rigid(xyz)
    assert np.linalg.matrix_rank(R) == 6 and m.min() > 0
    U = np.linalg.qr(m[:, None] * R, mode="complete")[0][:, 6:]
    P = U @ U.T
    W = np.linalg.qr(np.sqrt(m)[:, None] * R, mode="complete")[0][:, 6:] / np.sqrt(
        m[:, None]
    )
    assert np.max(abs(P @ W - W)) < 1e-10
    return U, P, W


def molecule_op(symbols, x, O):
    img = np.asarray(x) @ O.T
    t = np.linalg.norm(img[:, None, :] - np.asarray(x)[None, :, :], axis=-1)
    ix = t.argmin(axis=1)
    assert t.min(axis=1).max() < 1e-10 and len(set(ix)) == len(x)
    assert all(symbols[j] == symbols[i] for i, j in enumerate(ix))
    return np.kron(np.eye(len(x))[:, ix], O)


def rotations(d):
    u = np.asarray(d["axes"])
    a = np.sqrt(3) / 2
    mats = [
        np.array([[-0.5, -a, 0], [a, -0.5, 0], [0, 0, 1]]),
        np.diag([1, -1, -1]),
        np.diag([1, 1, -1]),
    ]
    ops = [u @ z @ u.T for z in mats]
    return [o.round() if np.max(abs(o - o.round())) < 1e-12 else o for o in ops]


def group(ops, name):
    r, s, h = ops
    I = np.eye(len(r))
    if name == "D3h":
        return [a @ b @ c for a in [I, r, r @ r] for b in [I, s] for c in [I, h]]
    if name in ("D3", "C3v"):
        return [a @ b for a in [I, r, r @ r] for b in [I, s if name == "D3" else s @ h]]
    if name == "C2v":
        return [a @ b for a in [I, s] for b in [I, h]]
    if name == "C1":
        return [I]
    raise KeyError(name)


def basis(Q, seeds):
    result = []
    for z in seeds.T:
        v = Q @ z
        for _ in range(2):
            for w in result:
                v -= w * np.dot(w, v)
        if np.linalg.norm(v) > 1e-8:
            result.append(v / np.linalg.norm(v))
    assert len(result) == round(np.trace(Q))
    return np.column_stack(result) if result else np.zeros((Q.shape[0], 0))


def layout(d, x, name=None):
    name = name or {"diag": "D3", "ax": "C2v", "vert": "C3v"}[d["orientation"]]
    U, P, W = internal(x, d["mass"])
    r, s, h = ops = [molecule_op(d["symbols"], x, O) for O in rotations(d)]
    org = group(ops, name)
    full = group(ops, "D3h")
    assert max(np.linalg.norm(o @ P - P @ o) for o in full) < 1e-9
    I = np.eye(len(P))
    seeds = np.kron(np.eye(len(x)), np.asarray(d["axes"]))

    def get(M):
        return basis(P @ M @ P, seeds)

    if name in ("D3", "C3v"):
        f = s if name == "D3" else s @ h
        A = (I + r + r.T) / 3
        blocks = [get(A @ (I + sig * f) / 2) for sig in (1, -1)]
        E = get((I - A) @ (I + f) / 2)
        G = (2 * r + I) @ E / np.sqrt(3)
    elif name == "C2v":
        blocks = [
            get((I + a * s) @ (I + b * h) / 4) for b, a in product([1, -1], repeat=2)
        ]
        G = E = U[:, :0]
    elif name == "C1":
        blocks = [U]
        G = E = U[:, :0]
    else:
        raise KeyError(name)
    B = np.column_stack(blocks + [E, G])
    n = U.shape[1]
    assert B.shape == U.shape and np.max(abs(B @ B.T - P)) < 1e-10
    m = [L.shape[1] for L in blocks]
    ne = E.shape[1]
    q = max(m + [(ne + 1) // 2])
    X = np.zeros((len(P), q))
    for L in blocks:
        X[:, : L.shape[1]] += L
    for j in range(ne):
        X[:, j // 2] += np.sqrt(2) * (E if j % 2 == 0 else G)[:, j]
    X = X / np.linalg.norm(X, axis=0)
    if name == "C2v" and n == 12:
        # Split the two singly occupied columns so the largest load is three.
        assert sorted(m) == [1, 3, 3, 5]
        X.fill(0)
        for L, columns in zip(
            sorted(blocks, key=lambda L: -L.shape[1]),
            [range(5), [0, 1, 2], [0, 3, 4], [1]],
            strict=True,
        ):
            X[:, columns] += L
        X = X / np.linalg.norm(X, axis=0)
    assert np.max(abs(X.T @ X - np.eye(q))) < 1e-10
    M = np.column_stack([o @ X for o in org])
    sv = np.linalg.svd(U.T @ M, compute_uv=False)
    assert min(sv) > 1e-7 and len(sv) == n
    if name == "D3":
        assert np.ptp(sv) < 1e-10
    return dict(
        name=name,
        P=P,
        U=U,
        W=W,
        X=X,
        ops=org,
        full=full,
        sv=sv,
        scalars=m,
        E=ne,
        n=n,
        q=q,
    )


def sym(H):
    return 0.5 * (H + H.T)


def average(H, group):
    return sum(o @ H @ o.T for o in group) / len(group)


def solve(Y, layout, *, force_full=False, retain=False):
    X, P = layout["X"], layout["P"]
    org = layout["full"] if force_full else layout["ops"]
    M = np.column_stack([g @ X for g in org])
    Z = np.column_stack([g @ Y for g in org])
    H = P @ Z @ np.linalg.pinv(M, rcond=1e-10) @ P
    if retain:
        # The estimator with an exact observed column block, before symmetrizing.
        H = H + (P @ Y - H @ X) @ X.T
    return sym(H)


def modes(H, W):
    lam, z = np.linalg.eigh(sym(W.T @ H @ W))
    return dict(
        freq=WAVENUMBER * np.sign(lam) * np.sqrt(abs(lam)),
        eigen=lam,
        negative=int(sum(lam < 0)),
        lowest=W @ z[:, 0],
    )


def stencil(c):
    D = (np.asarray(c["plus"]) - c["minus"]) / (2 * c["step"])
    return D.reshape(len(D), len(D)).T


def measure(H, H0, L, mass):
    W = L["W"]
    a, b = modes(H, W), modes(H0, W)
    a.update(
        max_cm1=np.max(abs(a["freq"] - b["freq"])),
        first_cm1=abs(a["freq"][0] - b["freq"][0]),
        frob=np.linalg.norm(W.T @ (H - H0) @ W),
        overlap=abs(np.dot(np.repeat(mass, 3) * a["lowest"], b["lowest"])),
    )
    return a
