# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Effects of a common Cartesian force-constant error. NumPy, no PySCF.
Floating-point evaluation of math/accuracy.md, not interval arithmetic.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from isotopes import ROOT, proj, matrix, variants, encode
from rates import C2, sym, partial, ratio
from review import basis

WAVE = 5140.48714371583
CASES = {
    "fcl": ("ch3cl", "fch3cl", 302),
    "fbr": ("ch3br", "fch3br", 302),
    "clbr": ("ch3br", "clch3br", 300),
}


def op(M):
    return float(np.linalg.norm(M, ord=2))


def nuc(M):
    return float(np.linalg.norm(M, ord="nuc"))


def mode(V, K, Q, E, b, j):
    L = Q.T @ V
    A = sym(V.T @ K @ V)
    D = sym(L.T @ E @ L)
    a, U = np.linalg.eigh(A)
    after = np.linalg.eigvalsh(sym(A + D))
    assert np.sum(a < 0) == j and min(abs(a)) > 0
    inv = sym(np.linalg.inv(A))
    P = sym(L @ inv @ L.T)
    p, e = np.linalg.eigh(P)
    i = np.argmax(abs(p))
    # A perturbation at this threshold must produce a singular matrix.
    pole = -np.outer(e[:, i], e[:, i]) / p[i]
    critical = A + L.T @ pole @ L
    distance = 1 / abs(p[i])
    assert min(abs(np.linalg.eigvalsh(critical))) <= 1e-10 * op(A)
    assert abs(op(pole) - distance) < 1e-11
    eps = op(E)
    kappa = eps / distance
    x = np.sqrt(a[j:])
    z = U[:, j:]
    gradient = -b / (4 * x * np.tanh(b * x / 2))
    G = sym(L @ (z * gradient) @ z.T @ L.T)
    neg = int(sum(after < 0))

    def freqs(v):
        return np.sign(v) * np.sqrt(abs(v)) * WAVE

    result = dict(
        G=G,
        P=P,
        f2=float(np.sum(D**2)),
        distance=distance,
        kappa=kappa,
        freq_delta=max(abs(freqs(a) - freqs(after))),
        negative=neg,
        min_abs_cm1=float(min(abs(freqs(after)))),
    )
    if kappa >= 1:
        return result
    assert neg == j
    # Eqs. (4), (8), (13).
    g = 1 / (op(inv) + eps * op(inv @ L.T) ** 2 / (1 - kappa))
    delta = eps * op(L) ** 2
    l = max(a[j] - delta, g)
    t = b * np.sqrt(l) / 2
    first = b / (4 * np.sqrt(l) * np.tanh(t))
    d = first / (2 * l) + b * b / (16 * l * np.sinh(t) ** 2)
    cross = low = 0.0
    high = b**4 / 1440
    if j:
        n = max(-a[0] - delta, g)
        cross = first / (l + n)
        other = max(b * b / 24, 1 / (2 * n)) / (l + n)
        low = max(1 / (2 * n * n), other)
        high = max(high, other)
    result.update(
        slope=np.array([-cross, d]),
        smooth=np.array([-low, high]),
        worst_f2=eps**2 * float(np.sum((L.T @ L) ** 2)),
    )
    return result


def species(c, K, H, T, j):
    xyz = np.array(c["xyz"])
    P = proj(len(xyz))
    K, H = (sym(P @ A @ P) for A in (K, H))
    Q = np.linalg.eigh(P)[1][:, 3:]
    E = sym(Q.T @ (H - K) @ Q)
    assert np.linalg.norm(Q @ E @ Q.T - (H - K)) < 1e-12
    mm = dict(variants(c))
    V = [basis(xyz, mm[k])[1] for k in ("d0", "d3")]
    a, b = [mode(v, K, Q, E, C2 * WAVE / T, j) for v in V]
    eps = op(E)
    k = max(a["kappa"], b["kappa"])
    G = a["G"] - b["G"]
    theta = np.sum(G * E)
    shared = eps * nuc(G)
    indep = eps * (nuc(a["G"]) + nuc(b["G"]))
    assert abs(theta) <= shared + 1e-12 and shared <= indep + 1e-12
    out = dict(
        eps=eps,
        critical=min(a["distance"], b["distance"]),
        kappa=k,
        first=theta,
        shared=shared,
        independent=indep,
        max_cm1=max(a["freq_delta"], b["freq_delta"]),
        inertia=[a["negative"], b["negative"]],
        min_abs_cm1=min(a["min_abs_cm1"], b["min_abs_cm1"]),
    )
    start = partial(c, K, T, False, j, False)
    end = None
    # At very coarse storage a null mode can straddle zero under algebraically
    # identical projections. Withhold its rate entirely instead of flooring it.
    if out["inertia"] == [j, j] and out["min_abs_cm1"] > 0.001:
        end = partial(c, H, T, False, j, False)
        out["observed"] = float(np.sum(end["log"] - start["log"]))
    if k < 1 and end is not None:
        det = eps * nuc(a["P"] - b["P"]) * k / (2 * (1 - k))
        for name in ("f2", "worst_f2"):
            raw = (a[name] * a["slope"] - b[name] * b["slope"][::-1]) / 2
            smooth = (
                a[name] * a["smooth"] - b[name] * b["smooth"][::-1]
            ) / 2 + np.array([-det, det])
            interval = np.array([max(raw[0], smooth[0]), min(raw[1], smooth[1])])
            assert interval[0] <= 0 <= interval[1]
            out["residual" if name == "f2" else "ball"] = interval
        assert (
            out["residual"][0] - 2e-11
            <= out["observed"] - theta
            <= out["residual"][1] + 2e-11
        )
    return out, start, end


def assess(inputs, T):
    rows = [species(c, K, H, T, j) for j, (c, K, H) in enumerate(inputs)]
    a, b = [x[0] for x in rows]
    base = ratio(rows[0][1], rows[1][1])["k_H_over_k_D"]
    out = dict(
        base=base,
        S=b,
        R=a,
        kappa=max(a["kappa"], b["kappa"]),
        max_cm1=max(a["max_cm1"], b["max_cm1"]),
        first=b["first"] - a["first"],
        independent=a["independent"] + b["independent"],
        shared=a["shared"] + b["shared"],
        certified=False,
        within_ball=False,
        valid=False,
        passed=False,
    )
    if any(row[2] is None for row in rows):
        return out
    signed = b["observed"] - a["observed"]
    other = ratio(rows[0][2], rows[1][2])["k_H_over_k_D"]
    assert abs(signed - np.log(other / base)) < 2e-11
    out.update(
        valid=True,
        signed=signed,
        delta=other - base,
        passed=bool(abs(other - base) <= 0.001 and out["max_cm1"] <= 2),
    )
    if out["kappa"] < 1:
        bounds = out["first"] + b["residual"] - a["residual"][::-1]
        ball = np.array([-out["shared"], out["shared"]]) + b["ball"] - a["ball"][::-1]
        assert bounds[0] - 4e-11 <= signed <= bounds[1] + 4e-11
        assert ball[0] - 4e-11 <= signed <= ball[1] + 4e-11

        def error_limit(v):
            # A bound above the threshold is recorded even if exp overflows.
            if v[1] > 700:
                return None
            return float(base * max(abs(np.expm1(v))))

        signed_limit = error_limit(bounds)
        ball_limit = error_limit(ball)
        out.update(
            bounds=bounds,
            ball=ball,
            limit=signed_limit,
            uniform_limit=ball_limit,
            certified=signed_limit is not None and signed_limit <= 0.001,
            within_ball=ball_limit is not None and ball_limit <= 0.001,
        )
    return out


def quantize(K, method):
    if method.startswith("fp"):
        return K.astype({"fp32": "float32", "fp16": "float16"}[method]).astype(float)
    top = 2 ** (int(method[1:]) - 1) - 1
    step = np.max(abs(K)) / top
    return np.rint(K / step) * step


def analyze(root, name, include_cart=True):
    r, s, T = CASES[name]
    tags = [k + "-vert-svpd" for k in [r, s]]
    inputs = [matrix(root, tag, "packed") for tag in tags]
    if include_cart:
        yield (
            "packed",
            assess(
                [
                    (c, matrix(root, t, "cart")[1], H)
                    for t, (c, H) in zip(tags, inputs, strict=True)
                ],
                T,
            ),
        )
    for bit in ["fp32", "fp16"] + ["i" + str(k) for k in range(4, 17)]:
        yield bit, assess([(c, H, quantize(H, bit)) for c, H in inputs], T)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT)
    p.add_argument("--storage-only", action="store_true")
    p.add_argument("--json", action="store_true")
    p.add_argument("cases", nargs="*", default=["fcl"])
    a = p.parse_args()
    for case in a.cases:
        for key, row in analyze(a.data, case, not a.storage_only):
            if a.json:
                print(
                    json.dumps(
                        dict(case=case, method=key, **row),
                        default=encode,
                        allow_nan=False,
                    )
                )
            else:
                print(
                    case,
                    key,
                    *[
                        f"{row[n]:.5g}" if row.get(n) is not None else "-"
                        for n in (
                            "kappa",
                            "max_cm1",
                            "delta",
                            "first",
                            "limit",
                            "uniform_limit",
                        )
                    ],
                    row["passed"],
                    row["certified"],
                    row["within_ball"],
                )
