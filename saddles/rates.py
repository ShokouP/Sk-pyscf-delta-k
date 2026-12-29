"""Gas phase harmonic TST ratio with explicit grid-rotation diagnostic. Python and NumPy."""

import numpy as np
import argparse, json
from pathlib import Path
from isotopes import ROOT, matrix, variants, proj, encode
from review import basis, spectrum, freq

C2 = 6.62607015e-34 * 29979245800 / 1.380649e-23


def sym(A):
    return (A + A.T) / 2


def species(c, K, m, T, imag):
    x = np.asarray(c["xyz"])
    y = x - np.average(x, weights=m, axis=0)
    mu = np.repeat(m, 3)
    R = np.column_stack([np.cross(a, y).ravel() for a in np.eye(3)])
    inertia = R.T @ (mu[:, None] * R)
    J = np.linalg.det(inertia)
    assert J > 0
    W = basis(x, m)[1]
    f = freq(spectrum(K, W))
    if np.count_nonzero(f < 0) != imag or min(abs(f)) < 1e-6:
        raise ArithmeticError(f)
    s = C2 * f[imag:] / T
    thermal = -np.log(-np.expm1(-s)).sum()
    ground = -0.5 * s.sum()
    # Universal constants and identical symmetry numbers cancel in H/D.
    terms = np.array([1.5 * np.log(m.sum()), 0.5 * np.log(J), ground, thermal])
    reduced = float(np.log(s).sum() + thermal + ground)
    rot = R @ np.linalg.inv(np.linalg.cholesky(inertia).T)
    return dict(terms=terms, f=f, red=reduced, R=rot, W=W, mu=mu)


def correction(X, Y, K):
    # Projection of the D slice onto the H vibration and rotation subspaces.
    W, R = X["W"], X["R"]
    Q = X["mu"][:, None] * Y["W"]
    U = W.T @ Q
    Z = np.linalg.solve(U.T, (R.T @ Q).T).T
    A = sym(W.T @ K @ W)
    B = W.T @ K @ R
    D = sym(R.T @ K @ R)
    L = np.column_stack([B, Z.T])
    C = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), D]])
    rho = np.linalg.det(np.eye(6) + C @ L.T @ np.linalg.solve(A, L))
    diff = A + B @ Z + Z.T @ B.T + Z.T @ D @ Z
    independent = np.linalg.det(diff) / np.linalg.det(A)
    assert abs(rho - independent) < 2e-9 and rho > 0
    return float(rho)


def partial(c, H, T, heavy_cl, imag, project=True):
    mm = dict(variants(c))
    suffix = "-37" if heavy_cl else ""
    h, d = mm["d0" + suffix], mm["d3" + suffix]
    P = proj(len(h))
    K = P @ H @ P if project else H
    X = species(c, K, h, T, imag)
    Y = species(c, K, d, T, imag)
    return dict(
        H=X["f"],
        D=Y["f"],
        rho=correction(X, Y, K) if project else None,
        log=X["terms"] - Y["terms"],
        red=X["red"] - Y["red"],
    )


def ratio(r, s):
    terms = s["log"] - r["log"]
    direct = float(np.exp(terms.sum()))
    simple = float(s["H"][0] / s["D"][0] * np.exp(s["red"] - r["red"]))
    factors = dict(
        zip(
            ["translation", "rotation", "zero_point", "thermal"],
            np.exp(terms),
            strict=True,
        )
    )
    if r["rho"] is not None:
        factor = np.sqrt(s["rho"] / r["rho"])
        assert abs(simple * factor / direct - 1) < 2e-10
    else:
        factor = None
    return dict(
        k_H_over_k_D=direct,
        factors=factors,
        uncorrected_product_rule=simple,
        grid_factor=factor,
        product_relative_error=simple / direct - 1,
    )


def run(root, kind, choice="svpd", T=300, heavy=False):
    if not T > 0:
        raise ValueError(T)
    inputs = [matrix(root, t + "-vert-" + choice, kind) for t in ("ch3cl", "fch3cl")]

    def calc(use):
        ref, ts = (partial(c, K, T, heavy, j, use) for j, (c, K) in enumerate(inputs))
        return dict(**ratio(ref, ts), neutral=ref, ts=ts)

    raw = calc(False)
    clean = calc(True)
    return dict(
        source=kind,
        choice=choice,
        Cl=37 if heavy else 35,
        temperature=T,
        raw=raw,
        translation_free=clean,
        translation_shift=clean["k_H_over_k_D"] - raw["k_H_over_k_D"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--choice", default="svpd")
    parser.add_argument("--chlorine37", action="store_true")
    parser.add_argument("--source", choices=["cart", "packed", "both"], default="both")
    a = parser.parse_args()
    for kind in ["cart", "packed"] if a.source == "both" else [a.source]:
        print(
            json.dumps(
                run(a.data, kind, a.choice, a.temperature, a.chlorine37),
                default=encode,
                allow_nan=False,
            )
        )
