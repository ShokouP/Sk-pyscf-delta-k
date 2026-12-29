"""One extra D3 displacement pair extends archived internal stencils to other masses."""

import numpy as np
import sys
from system_d3 import prepare, save, read, OUT, meta, molecule, execute, available
from isotopes import proj, operators, variants, row
from frame_ops import rigid, stencil, sym


def extension(c):
    x = np.asarray(c["xyz"])
    m = np.array(c["model"]["mass"])
    a, b, n = np.array(c["model"]["axes"]).T
    r = x - np.average(x, axis=0, weights=m)

    def rot(axis):
        t = np.cross(axis, r).ravel()
        return t / np.sqrt(np.dot(t, np.repeat(m, 3) * t))

    z = rot(a) + rot(n)
    return z / np.linalg.norm(z)


def reconstruct(c, X, Y, P):
    G = list(operators(c))
    A = np.hstack([P @ t @ X for t in G])
    B = np.hstack([P @ t @ Y for t in G])
    assert np.linalg.matrix_rank(A) == round(np.trace(P))
    s = np.linalg.svd(A, compute_uv=False)[: round(np.trace(P))]
    return sym(P @ B @ np.linalg.pinv(A, rcond=1e-9) @ P), float(max(s) / min(s))


def assess(c, raw, old, extra):
    x = np.array(c["xyz"])
    h = old["step"]
    X = np.array(old["X"])
    Y = (np.asarray(old["plus"]) - old["minus"]).reshape(X.shape[1], -1).T / (2 * h)
    A = sym(stencil(raw))
    Q = np.linalg.qr(rigid(x))[0]
    P = proj(len(x))
    rigid_null = np.eye(x.size) - Q @ Q.T
    K0, cond0 = reconstruct(c, X, Y, rigid_null)
    Xall = np.column_stack([X, extra["direction"]])
    Yall = np.column_stack(
        [Y, (np.array(extra["plus"]["G"]) - extra["minus"]["G"]).ravel() / (2 * h)]
    )
    K, cond = reconstruct(c, Xall, Yall, P)
    # Isolate loss of rotational information using the *same* full reference.
    ref = rigid_null @ A @ rigid_null
    out = {}
    for tag, m in variants(c):
        base = row(c, A, m)
        entry = dict(first=base["cm1"][0])
        for key, H in [
            ("rigid_approx", K0),
            ("augmented", K),
            ("rigid_only_error", ref),
        ]:
            z = row(c, H, m)
            entry[key] = dict(
                max_cm1=max(abs(z["cm1"] - base["cm1"])),
                first=z["cm1"][0],
                negative=z["negative"],
            )
        out[tag] = entry
    return dict(
        variants=out,
        with_rotation_cond=cond,
        rigid_null_cond=cond0,
        with_rotation_frob=np.linalg.norm(K - P @ A @ P),
        rigid_null_frob=np.linalg.norm(K0 - P @ A @ P),
    )


def run(tag):
    c = read(f"centres/{tag}.json")
    d = c["model"]
    x = np.asarray(c["xyz"])
    assert d["orientation"] == "diag"
    old = read(f"probes/{tag}.json")
    raw = read(f"cart/{tag}.json")
    s = extension(c)
    dest = f"augment/{tag}.json"
    if not (OUT / dest).exists():
        data = dict(
            direction=s,
            step=old["step"],
            tag=tag,
            meta=meta("frame_ops.py", "augment.py", "isotopes.py", "review.py"),
        )
        for k, j in [("plus", 1), ("minus", -1)]:
            available()
            obs = execute(
                molecule(d, x + j * old["step"] * s.reshape(x.shape)),
                d["xc"],
                d["level"],
                "ref",
            )
            data[k] = {key: obs[key] for key in ["G", "E", "grad", "gap", "s"]}
        data["analysis"] = assess(c, raw, old, data)
        save(dest, data)
    data = read(dest)
    assert np.max(abs(s - data["direction"])) < 1e-10
    out = assess(c, raw, old, data)
    for k, e in out["variants"].items():
        print(
            tag,
            k,
            round(e["first"], 5),
            *[
                float(e[key]["max_cm1"])
                for key in ("rigid_only_error", "rigid_approx", "augmented")
            ],
            flush=True,
        )


if __name__ == "__main__":
    prepare()
    for t in sys.argv[1:]:
        run(t)
