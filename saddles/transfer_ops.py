"""Use all translation-free directions so that different mass projections can share K."""

from time import perf_counter
import sys
import numpy as np
from scipy.spatial import cKDTree
from frame_ops import rotations, molecule_op, basis, sym
from system_d3 import prepare, meta, OUT, save, read, molecule, execute, available, dft


def admissible(d, x):
    r, s, h = rotations(d)
    if d["orientation"] == "vert":
        f = s @ h
        name = "C3v"
    elif d["orientation"] == "diag":
        f = s
        name = "D3"
    else:
        raise ValueError(d["orientation"])
    ops = []
    for a in (r, f):
        assert np.max(abs(a - a.round())) < 1e-10
        ops.append(molecule_op(d["symbols"], x, a.round()))
    rotations6 = [
        u @ v
        for u in [np.eye(x.size), ops[0], ops[0].T]
        for v in [np.eye(x.size), ops[1]]
    ]
    return name, ops, rotations6


def design(c):
    # Signed permutations are exact rotations of the discrete atom-centred grid.
    d = c["model"]
    x = np.asarray(c["xyz"])
    name, (r, f), G = admissible(d, x)
    I = np.eye(x.size)
    P = I - np.kron(np.ones((len(x), len(x))) / len(x), np.eye(3))
    U = np.linalg.eigh(P)[1][:, 3:]
    A = (I + r + r.T) / 3
    seeds = np.kron(np.eye(len(x)), np.array(d["axes"]))

    def project(M):
        return basis(P @ M @ P, seeds)

    a = project(A @ (I + f) / 2)
    b = project(A @ (I - f) / 2)
    e = project((I - A) @ (I + f) / 2)
    g = (2 * r + I) @ e / np.sqrt(3)
    counts = (a.shape[1], b.shape[1], e.shape[1])
    q = max(*counts[:2], (counts[2] + 1) // 2)
    n = P.shape[0] - 3
    rho = q / n
    X = np.zeros((len(P), q))
    # Put the short scalar block on query 2 for C3v. The order gives
    # at most two E rows per query and two query slots per E copy.
    if counts in [(4, 1, 5), (3, 1, 4)]:
        X += a
        X[:, 1] += b[:, 0]
    elif counts in [(2, 3, 5), (1, 2, 3)]:
        X[:, : a.shape[1]] += a
        X += b
    else:
        raise ValueError(counts)
    load = np.rint(np.sum(X**2, axis=0)).astype(int)
    # Each E copy occupies one unit interval. Query j takes its share from
    # the consecutive intervals. The first and second slots in each query use
    # the two representation rows. Distinct entries use distinct slots.
    # Work with integer ticks 2q to avoid floating point branch decisions.
    tick = 0
    weights = []
    for j, m in enumerate(load):
        capacity = n - q * m
        slots = []
        while capacity:
            copy, pos = divmod(tick, 2 * q)
            use = min(2 * q - pos, capacity)
            slots.append((copy, use))
            tick += use
            capacity -= use
        assert len(slots) <= 2
        weights.append(slots)
    assert tick == 2 * q * counts[2]
    for j, slots in enumerate(weights):
        for k, (copy, use) in enumerate(slots):
            X[:, j] += np.sqrt(use / q) * (e if k == 0 else g)[:, copy]
    X *= np.sqrt(rho)
    Z = np.hstack([o @ X for o in G])
    assert np.max(abs(X.T @ X - np.eye(q))) < 1e-9
    assert np.max(abs(Z @ Z.T - len(G) * rho * P)) < 1e-9
    return dict(
        name=name, G=G, P=P, U=U, X=X, weights=weights, counts=counts, q=q, rho=rho
    )


def reconstruct(L, Y):
    return sym(
        L["P"]
        @ sum(o @ Y @ L["X"].T @ o.T for o in L["G"])
        @ L["P"]
        / (len(L["G"]) * L["rho"])
    )


def grid(c):
    d = c["model"]
    x = np.asarray(c["xyz"])
    r, s, h = rotations(d)
    f = s if d["orientation"] == "diag" else s @ h
    g = dft.gen_grid.Grids(molecule(d, x))
    g.level = d["level"]
    g.alignment = 1
    g.build(sort_grids=False)
    ix = [np.where(g.atm_idx == i)[0] for i in range(len(x))]
    tree = [cKDTree(g.coords[t]) for t in ix]
    result = {}
    for key, a in [("rotation", r), ("generator", f)]:
        dest = np.linalg.norm((x @ a.T)[:, None] - x[None, :], axis=-1).argmin(axis=1)
        assert np.max(abs(x @ a.T - x[dest])) < 1e-10
        z = np.empty(len(g.coords), int)
        ds = np.empty(len(g.coords))
        for i, j in enumerate(dest):
            ds[ix[i]], t = tree[j].query(g.coords[ix[i]] @ a.T, workers=1)
            z[ix[i]] = ix[j][t]
        mismatch = max(np.max(abs(y - y[z])) for y in [g.weights, g.quadrature_weights])
        if max(np.max(ds), mismatch) > 1e-10 or len(np.unique(z)) != len(z):
            raise ArithmeticError("Not a grid symmetry")
        result[key] = dict(points=len(z), point_error=np.max(ds), weight_error=mismatch)
    return result


def query(tag, h=0.003):
    c = read(f"centres/{tag}.json")
    assert c["stationary"]
    d = c["model"]
    x = np.asarray(c["xyz"])
    dest = f"packed/{tag}.json"
    ver = meta("frame_ops.py", "transfer_ops.py")
    if (OUT / dest).exists():
        assert read(dest)["meta"] == ver
        return
    L = design(c)
    print(tag, L["name"], L["counts"], L["weights"], flush=True)
    mapping = grid(c)
    start = perf_counter()
    out = dict(
        tag=tag,
        meta=ver,
        step=h,
        xyz=x,
        gradient=c["solution"]["G"],
        energy=c["solution"]["energy"],
        grid=mapping,
        plus=[],
        minus=[],
        log=[],
        **{k: L[k] for k in ["name", "X", "counts", "weights", "q", "rho"]},
    )
    for j, v in enumerate(L["X"].T):
        for key, sign in [("plus", 1), ("minus", -1)]:
            available()
            t = perf_counter()
            mol = molecule(d, x + sign * h * v.reshape(x.shape))
            a = execute(mol, d["xc"], d["level"], "ref")
            out[key].append(a["G"])
            out["log"].append(
                dict(
                    j=j,
                    side=key,
                    residual=a["grad"],
                    gap=a["gap"],
                    energy=a["E"],
                    s=perf_counter() - t,
                )
            )
        print(tag, j + 1, L["q"], round(perf_counter() - start, 3), flush=True)
    Y = (np.asarray(out["plus"]) - out["minus"]).reshape(L["q"], -1).T / (2 * h)
    out.update(K=reconstruct(L, Y), seconds=perf_counter() - start)
    save(dest, out)


if __name__ == "__main__":
    prepare()
    for tag in sys.argv[1:]:
        if tag.startswith("check/"):
            s = tag.split("/")[1]
            c = read(f"centres/{s}.json")
            v = design(c)
            print(s, v["counts"], v["weights"], flush=True)
        else:
            query(tag)
