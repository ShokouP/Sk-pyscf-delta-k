# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Select nuclear directions using interval updates on the inverse electronic response.

Simulation on a fully assembled matrix. The chosen columns do not consult
the true frequencies. The full matrix is used to provide actions, check
a prescribed stiffness range and audit all reported intervals.
"""

import argparse
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.constants import physical_constants, c
from full import prepare, write, molecule, molecular, configuration
from dense import dense, rhs, residual
from engine import variational, reference_partial
from oxygen import frames
from many import solve

UNITS = np.sqrt(
    physical_constants["Hartree energy"][0]
    / physical_constants["Bohr radius"][0] ** 2
    / physical_constants["atomic mass constant"][0]
) / (2 * np.pi * c * 100)


def cm(ev):
    return UNITS * np.sign(ev) * np.sqrt(abs(ev))


def sym(x):
    return 0.5 * (x + x.T)


def ev(x):
    return np.linalg.eigvalsh(sym(x))


def project(J, T):
    return sym(T.T @ J @ T)


class Band:
    """Keep lower and upper electronic inverses as signed lists of columns."""

    def __init__(self, R, K, low, high):
        if not 0 < low < high:
            raise ValueError("electronic stiffness")
        self.R, self.K = R, K
        self.lo, self.hi = 1 / high, 1 / low
        self.A = np.empty((len(R), 0))
        self.B = self.A.copy()

    def endpoints(self):
        T = self.R.T @ self.R
        C, F = self.R.T @ self.A, self.R.T @ self.B
        upper = self.K - 4 * (self.lo * T + C @ C.T)
        lower = self.K - 4 * (self.hi * T - F @ F.T)
        return sym(lower), sym(upper)

    def add(self, s, w):
        # Q s = w with Q the inverse of the gap-scaled electronic Hessian.
        a = w - (self.lo * s + self.A @ (self.A.T @ s))
        b = (self.hi * s - self.B @ (self.B.T @ s)) - w

        def extend(Y, z):
            t = float(s @ z)
            if t <= 1.0e-14 * (s @ s):
                # Skip an unresolved denominator. The previous one-sided
                # bound remains valid, even when it is no longer tight.
                if t < -1.0e-9 * (s @ s):
                    raise ArithmeticError("inconsistent endpoint")
                return Y
            return np.column_stack([Y, z / np.sqrt(t)])

        self.A, self.B = extend(self.A, a), extend(self.B, b)

    def choose(self, L, U, rule):
        W = U - L
        E = np.eye(len(W))
        if rule == "positive":
            e, Z = np.linalg.eigh(U)
            pos = e > 1.0e-13
            if pos.any() and min(abs(e)) > 1.0e-13:
                E = Z[:, pos] / np.sqrt(e[pos])
        elif rule == "soft":
            e, Z = np.linalg.eigh(0.5 * (U + L))
            E = Z / np.sqrt(np.maximum(abs(e), 1.0e-8))
        elif rule != "global":
            raise ValueError("rule")
        _, Q = np.linalg.eigh(project(W, E))
        z = E @ Q[:, -1]
        return z / np.linalg.norm(z)


def replay(A, R, K, signs, rule, solve_type):
    m, M = signs
    band = Band(R, K, m, M)
    p = len(K)
    scale = ev(band.endpoints()[1] - band.endpoints()[0])[::-1]
    rows = []
    total = 0
    eta = 0.0
    for k in range(p + 1):
        L, U = band.endpoints()
        w = ev(U - L)[-1]
        lo, hi = ev(L), ev(U)
        inertia = bool((lo * hi > 0).all())
        width = np.max(cm(hi) - cm(lo))
        current = dict(
            k=k,
            width=w,
            lo=lo,
            hi=hi,
            cm_width=width,
            negative=[int(sum(hi < 0)), int(sum(lo < 0))],
            signs=inertia,
            products=total if solve_type != "exact" else None,
        )
        rows.append((current, L, U))
        if rule == "global":
            bound = (scale[k] if k < p else 0) + eta
            current.update(upper=bound, slack=bound - w)
            if w > bound + 5.0e-9:
                raise ArithmeticError("width recurrence")
        if k == p or w < 3.0e-12:
            break
        z = band.choose(L, U, "soft" if inertia and rule == "positive" else rule)
        b = R @ z
        if solve_type == "exact":
            x = la.solve(A, b, assume_a="pos")
            work = None
        else:
            eps = 1.0e-5

            def mv(X):
                return (X[:, :, 0] @ A.T)[:, :, None]

            X, status = solve(
                mv, b[None, :, None], np.ones((len(b), 1)), eps, 60, np.float64
            )
            if status["fallback"]:
                raise ArithmeticError("CG failed")
            x = X[0, :, 0]
            work = status["products"] + 1
            total += work
        y = A @ x
        r = b - y
        eta += 4 * (1 / m - 1 / M) * (r @ r)
        current.update(measured_error=float(np.linalg.norm(r)), work=work)
        band.add(y, x)
    # Audit only after the complete adaptive loop.
    exact = K - 4 * R.T @ la.solve(A, R, assume_a="pos")
    for current, L, U in rows:
        current["audit"] = float(min(ev(exact - L)[0], ev(U - exact)[0]))
        if current["audit"] < -1.0e-8:
            raise ArithmeticError("endpoint miss")
    seq = [x[0] for x in rows]

    def first(test):
        return next((x["k"] for x in seq if test(x)), None)

    return dict(
        rule=rule,
        solve=solve_type,
        steps=seq,
        first_index=first(lambda x: x["signs"]),
        first_one_cm=first(lambda x: x["signs"] and x["cm_width"] <= 1.0),
        first_tenth_cm=first(lambda x: x["signs"] and x["cm_width"] <= 0.1),
        frequencies=cm(ev(exact)),
    )


def run(key, xc, level, low, high):
    m = molecule(key)
    mf, ref = molecular(m, xc, level)
    C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ
    no = int(sum(occ > 0))
    V, summary = dense(mf, C, no, None, np.float64)
    H, F, S, stats = reference_partial(mf)
    gap, b = rhs(e, F, S)
    d = len(F)
    q = no**2
    den = np.sqrt(gap.ravel())
    A = np.eye(len(den)) + V[q:, q:] / (den[:, None] * den[None, :])
    v = ev(A)
    item = dict(
        config=configuration(m, key, xc, level, None, 3.0e-10),
        scf=ref,
        explicit=stats,
        electronic=summary,
        dimension=len(v),
        domain=[v[0], v[-1]],
        range=[low, high],
    )
    if not 0 < low < v[0] <= v[-1] < high:
        print(key, xc, level, "outside declared interval", v[0], v[-1], flush=True)
        return dict(**item, eligible=False)
    _, B = frames(m.atom_coords(), m.atom_mass_list(isotope_avg=False))
    X = np.zeros_like(F)
    X[:, :no] = -0.5 * S[:, :no]
    Y = (X.reshape(d, -1) @ V).reshape(X.shape)
    K = project(H + variational(e, occ, F, S, X, Y)[0], B)
    R = residual(X, Y, gap, b).reshape(d, -1).T / den[:, None]
    t = R @ B
    records = []
    for how in ("exact", "cg"):
        for mode in ("global", "positive", "soft"):
            row = replay(A, t, K, (low, high), mode, how)
            records.append(row)
            print(
                key,
                xc,
                level,
                len(K),
                how,
                mode,
                row["first_index"],
                row["first_one_cm"],
                row["first_tenth_cm"],
                round(row["frequencies"][0], 3),
                flush=True,
            )
    return dict(**item, eligible=True, replays=records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", nargs="+", default=["formaldehyde", "water", "nh3-ax-3"])
    p.add_argument("--xc", nargs="+", default=["PBE0"])
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--limits", nargs=2, type=float, default=[0.1, 6.0])
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    prepare()
    data = [run(key, f, a.level, *a.limits) for key in a.case for f in a.xc]
    if a.save:
        write(a.save, data)
