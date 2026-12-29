"""Test the finite grid itself and quantify the residual rigid-motion couplings."""

from scipy.spatial import cKDTree
import sys
import numpy as np
from system_d3 import prepare, read, save, OUT, meta, molecule, dft
from frame_ops import rotations, stencil, rigid, sym


def test(tag):
    fname = f"grid/{tag}.json"
    provenance = meta("frame_ops.py", "grid_test.py")
    if (OUT / fname).exists():
        assert read(fname)["meta"] == provenance
        return
    data = read(f"centres/{tag}.json")
    raw = read(f"cart/{tag}.json")
    d = data["model"]
    x = np.array(data["xyz"])
    mol = molecule(d, x)
    g = dft.gen_grid.Grids(mol)
    g.level = d["level"]
    g.alignment = 1
    g.build(sort_grids=False)
    byatom = [np.where(g.atm_idx == i)[0] for i in range(len(x))]
    assert sum(len(k) for k in byatom) == len(g.coords)
    kd = [cKDTree(g.coords[k]) for k in byatom]
    r, s, h = rotations(d)
    out = {}
    for op, a in dict(r=r, s=s, h=h, v=s @ h).items():
        img = x @ a.T
        ix = np.argmin(np.linalg.norm(img[:, None] - x[None, :], axis=-1), axis=1)
        assert np.max(abs(img - x[ix])) < 1e-10
        mapped = np.zeros(len(g.weights), dtype=int)
        dist = np.zeros(len(g.weights))
        for i, (k, j) in enumerate(zip(byatom, ix, strict=True)):
            dist[k], m = kd[j].query(g.coords[k] @ a.T, workers=1)
            mapped[k] = byatom[j][m]
        unique = len(np.unique(mapped))
        w = float(np.max(abs(g.weights - g.weights[mapped])))
        w0 = float(np.max(abs(g.quadrature_weights - g.quadrature_weights[mapped])))
        out[op] = dict(
            one_to_one=unique == len(mapped),
            missed=len(mapped) - unique,
            fraction_within=np.mean(dist < 1e-10),
            max_distance=np.max(dist),
            max_weight=w,
            max_radial_angular=w0,
            compatible=bool(
                unique == len(mapped) and np.max(dist) < 1e-10 and max(w, w0) < 1e-10
            ),
        )
    m = np.sqrt(np.repeat(d["mass"], 3))
    R = np.linalg.qr(m[:, None] * rigid(x))[0]
    H = sym(stencil(raw)) / m[:, None] / m[None, :]
    info = dict(
        meta=provenance,
        tag=tag,
        op=out,
        points=len(g.weights),
        translation=np.linalg.norm(H @ R[:, :3]),
        rotation=np.linalg.norm(H @ R[:, 3:]),
        matrix_norm=np.linalg.norm(H),
    )
    print(
        tag,
        len(g.weights),
        [(k, v["compatible"], round(v["fraction_within"], 3)) for k, v in out.items()],
        info["translation"],
        info["rotation"],
        flush=True,
    )
    save(fname, info)


if __name__ == "__main__":
    prepare()
    for tag in sys.argv[1:]:
        test(tag)
