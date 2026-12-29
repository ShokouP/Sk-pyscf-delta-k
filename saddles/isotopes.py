"""Recover translation-free force constants and change isotope masses. Only NumPy."""

from pathlib import Path
import json, argparse
import numpy as np
from review import read, basis, spectrum, freq, cart

ROOT = Path(__file__).resolve().parent / "transfer"
D = 2.01410177812
CL37 = 36.965902602


def operators(c):
    # Construct the physical signed permutations without using the measurement code.
    xy = np.asarray(c["xyz"])
    d = c["model"]
    r = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    if d["orientation"] == "diag":
        f = -np.eye(3)[[1, 0, 2]]
    elif d["orientation"] == "vert":
        f = np.eye(3)[[0, 2, 1]]
    else:
        raise ValueError(d["orientation"])
    for O in [
        np.linalg.matrix_power(r, k) @ a for a in (np.eye(3), f) for k in range(3)
    ]:
        T = np.zeros((xy.size, xy.size))
        for i, v in enumerate(xy):
            target = O @ v
            j = int(np.linalg.norm(xy - target, axis=1).argmin())
            assert (
                d["symbols"][i] == d["symbols"][j]
                and np.linalg.norm(xy[j] - target) < 1e-9
            )
            T[3 * j : 3 * j + 3, 3 * i : 3 * i + 3] = O
        assert np.array_equal(T.T @ T, np.eye(xy.size))
        yield T


def proj(n):
    return np.eye(3 * n) - np.kron(np.full((n, n), 1 / n), np.eye(3))


def readout(c, p):
    assert p["xyz"] == c["xyz"] and p["tag"] == c["model"]["tag"]
    assert len(p["log"]) == 2 * p["q"]
    assert all(t["residual"] <= 3e-9 and t["gap"] > 0 for t in p["log"])
    assert all(
        max(t["point_error"], t["weight_error"]) < 1e-10 for t in p["grid"].values()
    )
    X = np.array(p["X"])
    Y = (np.array(p["plus"]) - p["minus"]).reshape(p["q"], -1).T / (2 * p["step"])
    assert len(p["grid"]) == 2
    H = invert(c, X, Y)
    assert np.linalg.norm(H - p["K"]) < 1e-9
    return H


def invert(c, X, Y):
    G = list(operators(c))
    mat = np.column_stack([o @ X for o in G])
    val = np.column_stack([o @ Y for o in G])
    P = proj(len(c["xyz"]))
    s = np.linalg.svd(mat, compute_uv=False)
    assert np.linalg.norm(X.T @ X - np.eye(X.shape[1])) < 1e-9
    assert np.linalg.matrix_rank(mat) == len(P) - 3
    assert np.ptp(s[: len(P) - 3]) < 1e-9
    H = P @ val @ np.linalg.pinv(mat, rcond=1e-9) @ P
    H = (H + H.T) / 2
    return H


def variants(c):
    d = c["model"]
    m = np.array(d["mass"])
    assert d["symbols"][1:4] == ["H"] * 3
    for n in range(4):
        u = m.copy()
        u[1 : 1 + n] = D
        yield f"d{n}", u
        if d["symbols"][-1] == "Cl":
            cl = u.copy()
            cl[-1] = CL37
            yield f"d{n}-37", cl


def row(c, H, m):
    x = np.array(c["xyz"])
    _, W = basis(x, m)
    a = spectrum(H, W)
    v = W @ a[1][:, 0]
    ans = dict(cm1=freq(a), negative=int(np.count_nonzero(a[0] < 0)), mode=v)
    if len(x) == 6:

        def slope(j):
            r = x[j] - x[0]
            return float((v.reshape(x.shape)[j] - v[:3]) @ r / np.linalg.norm(r))

        ans["opposite"] = slope(4) * slope(5) < 0
        ans["bond_slopes"] = [slope(4), slope(5)]
    return ans


def matrix(root, tag, kind):
    c = read(root / "centres" / (tag + ".json"))
    assert c["stationary"] and c["solution"]["maxG"] <= 1e-5
    if kind == "cart":
        raw = read(root / "cart" / (tag + ".json"))
        assert raw["step"] == 0.003
        return c, cart(c, raw)
    if kind == "packed":
        return c, readout(c, read(root / "packed" / (tag + ".json")))
    raise KeyError(kind)


def compare(root, tag):
    c, H0 = matrix(root, tag, "cart")
    _, H = matrix(root, tag, "packed")
    P = proj(len(c["xyz"]))
    A = P @ H0 @ P
    G = list(operators(c))
    defect = np.linalg.norm(A - sum(o @ A @ o.T for o in G) / len(G))
    stats = {}
    for name, m in variants(c):
        u, v = row(c, H0, m), row(c, H, m)
        overlap = abs((u["mode"] * np.repeat(m, 3)) @ v["mode"])
        expected = 0 if c["model"]["charge"] == 0 else 1
        err = float(max(abs(u["cm1"] - v["cm1"])))
        passed = (
            u["negative"] == v["negative"] == expected
            and err <= 2
            and (
                expected == 0
                or (
                    min(overlap, 1) > 0.99
                    and u.get("opposite", True)
                    and v.get("opposite", True)
                )
            )
        )
        stats[name] = dict(
            reference=u["cm1"],
            packed=v["cm1"],
            max_cm1=err,
            negative=v["negative"],
            lowest_overlap=overlap if expected else None,
            opposite=bool(v["opposite"]) if "opposite" in v else None,
            passed=bool(passed),
        )
    return dict(
        tag=tag,
        force_constant_error=np.linalg.norm(H - A),
        symmetry_defect=defect,
        variants=stats,
    )


def encode(a):
    if isinstance(a, np.ndarray):
        return a.tolist()
    if isinstance(a, np.generic):
        return a.item()
    raise TypeError(type(a))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tags", nargs="*")
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--json", action="store_true")
    a = p.parse_args()
    tags = a.tags or [f.stem for f in sorted((a.data / "packed").glob("*.json"))]
    if not tags:
        raise ValueError("No measurements")
    for tag in tags:
        z = compare(a.data, tag)
        if a.json:
            print(json.dumps(z, default=encode, allow_nan=False))
        else:
            print(tag, "all-mode maximum errors in cm^-1")
            for k, v in z["variants"].items():
                print(
                    k,
                    round(v["reference"][0], 5),
                    round(v["packed"][0], 5),
                    round(v["max_cm1"], 6),
                    v["passed"],
                )
