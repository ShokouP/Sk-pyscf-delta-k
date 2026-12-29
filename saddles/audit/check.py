# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Independent small-molecule Hessian audit. Python standard library only."""
import argparse
import json
import math
import sys
from decimal import Decimal
from fractions import Fraction as Q

# CODATA 2022 SI values. Negative output denotes imaginary frequency.
CM = math.sqrt(4.3597447222060e-18 / 1.66053906892e-27) / (
    5.29177210544e-11 * 2 * math.pi * 29979245800)


def number(x):
    if isinstance(x, bool) or not isinstance(x, (int, float, Decimal, Q)):
        raise ValueError("numeric value required")
    if not math.isfinite(float(x)):
        raise ValueError("nonfinite number")
    return Q(str(x))


def vector(x, n):
    if not isinstance(x, (list, tuple)) or len(x) != n:
        raise ValueError("expected array of length %d" % n)
    return [number(v) for v in x]


def array(x, n):
    if not isinstance(x, (list, tuple)) or len(x) != n:
        raise ValueError("expected %d Cartesian triples" % n)
    return [vector(row, 3) for row in x]


def flat(x):
    return [v for row in x for v in row]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(x):
    return math.hypot(*x)


def unit(x):
    s = norm(x)
    if s < 1e-13:
        raise ValueError("degenerate geometry or vector")
    return [a/s for a in x]


def sub(x, y):
    return [a-b for a, b in zip(x, y)]


def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def internal_basis(xyz, mass):
    """Exact Cartesian nullspace of the six mass-inner-product constraints."""
    d = 3*len(xyz)
    axes = [[int(i == j) for j in range(3)] for i in range(3)]
    rows = []
    for e in axes:
        rows.append(flat([[m*a for a in e] for m in mass]))
        rows.append(flat([[m*a for a in cross(e, sub(r, xyz[0]))]
                          for m, r in zip(mass, xyz)]))
    pivots = []
    for i in range(6):
        _, j, k = max((abs(rows[j][k]), j, k) for j in range(i, 6)
                      for k in range(d) if k not in pivots)
        if not rows[j][k]:
            raise ValueError("six rigid modes required, geometry is linear or collapsed")
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [v/rows[i][k] for v in rows[i]]
        for j in range(6):
            if j != i:
                rows[j] = sub(rows[j], [rows[j][k]*v for v in rows[i]])
        pivots.append(k)
    basis = []
    for k in range(d):
        if k not in pivots:
            b = [Q(j == k) for j in range(d)]
            for i, j in enumerate(pivots):
                b[j] = -rows[i][k]
            basis.append(b)
    return basis


def restrict(A, B):
    ab = [[dot(row, b) for row in A] for b in B]
    return [[dot(x, y) for y in ab] for x in B]


def inertia(A):
    """Counts (negative, zero, positive) via exact symmetric elimination."""
    neg = pos = 0
    while A:
        n = len(A)
        i = next((i for i in range(n) if A[i][i]), None)
        if i is not None:
            p = A[i][i]
            neg += int(p < 0)
            pos += int(p > 0)
            keep = [j for j in range(n) if j != i]
            A = [[A[j][k]-A[j][i]*A[i][k]/p for k in keep] for j in keep]
        else:
            pair = next(((j, k) for j in range(n) for k in range(j) if A[j][k]), None)
            if pair is None:
                return neg, n, pos
            i, l = pair
            neg += 1
            pos += 1
            keep = [j for j in range(n) if j not in pair]
            A = [[A[j][k]-(A[j][i]*A[l][k]+A[j][l]*A[i][k])/A[i][l]
                  for k in keep] for j in keep]
    return neg, 0, pos


def jacobi(A):
    """Symmetric maximum-pivot Jacobi rotations, eigenvectors stored as rows."""
    n = len(A)
    U = [[float(i == j) for j in range(n)] for i in range(n)]
    scale = max(map(abs, flat(A)))
    for _ in range(100*n*n):
        m, i, j = max((abs(A[i][j]), i, j) for i in range(n) for j in range(i))
        if m <= 2e-15*scale:
            return sorted((A[i][i], U[i]) for i in range(n))
        t = (A[j][j]-A[i][i])/(2*A[i][j])
        t = math.copysign(1.0, t)/(abs(t)+math.hypot(1.0, t))
        c = 1/math.hypot(1.0, t)
        s = t*c
        A[i][i] -= t*A[i][j]
        A[j][j] += t*A[i][j]
        A[i][j] = A[j][i] = 0.
        for k in range(n):
            if k not in (i, j):
                x, y = A[k][i], A[k][j]
                A[k][i] = A[i][k] = c*x-s*y
                A[k][j] = A[j][k] = s*x+c*y
            x, y = U[i][k], U[j][k]
            U[i][k], U[j][k] = c*x-s*y, s*x+c*y
    raise ArithmeticError("Jacobi did not converge")


def modes(H, B, masses):
    # Orthonormalize in mass coordinates, then recover Cartesian displacements.
    root = [math.sqrt(m) for m in masses]
    W = []
    for b in B:
        u = unit([float(x)*r for x, r in zip(b, root)])
        for _ in range(2):
            for w in W:
                alpha = dot(u, w)
                u = sub(u, [alpha*v for v in w])
        W.append(unit(u))
    P = [[x/r for x, r in zip(w, root)] for w in W]
    A = restrict([list(map(float, row)) for row in H], P)
    A = [[(a+b)/2 for a, b in zip(x, y)] for x, y in zip(A, zip(*A))]
    vals = jacobi([row[:] for row in A])
    residual = max(norm([dot(row, u)-eig*x for row, x in zip(A, u)]) for eig, u in vals)
    if residual > 1e-11 * max(1., max(map(abs, flat(A)))):
        raise ArithmeticError("numerical eigenvectors failed residual check")
    v = [dot(col, vals[0][1]) for col in zip(*P)]
    return [eig for eig, u in vals], [v[i:i+3] for i in range(0, len(v), 3)], residual


def reaction(symbols, xyz, masses, mode):
    """First variations of inversion height and of the two C-X distances."""
    r = [list(map(float, p)) for p in xyz]
    H = [i for i, s in enumerate(symbols) if s == "H"]
    center = symbols.index("N" if len(symbols) == 4 else "C")
    a, b, c = H
    v, w = sub(r[b], r[a]), sub(r[c], r[a])
    normal = unit(cross(v, w))
    p = sub(r[center], r[a])
    area = dot(normal, cross(v, w))
    wb, wc = dot(normal, cross(p, w))/area, dot(normal, cross(v, p))/area
    dq = [[0.]*3 for s in symbols]
    dq[center] = normal
    for j, z in zip(H, (1-wb-wc, wb, wc)):
        dq[j] = [-z*u for u in normal]

    def score(d):
        deriv = dot(flat(d), flat(mode))
        length = norm([a/math.sqrt(m) for a, m in zip(flat(d), masses)])
        return deriv, min(1., abs(deriv)/length)

    height = abs(dot(normal, p))
    change, umbrella = score(dq)
    info = dict(center_plane_distance_bohr=height, umbrella_overlap=umbrella)
    if len(symbols) == 4:
        info.update(coordinate="N height over H plane", overlap=umbrella,
                    geometry_defect_bohr=height, shape_signs=True)
    else:
        X = [i for i, s in enumerate(symbols) if s not in ("H", "C")]
        u, v = [sub(r[j], r[center]) for j in X]
        midpoint = norm([a+b for a, b in zip(u, v)])/2
        tilt = max(norm(cross(u, normal)), norm(cross(v, normal)))
        dx = [[0.]*3 for s in symbols]
        dx[X[0]] = unit(u)
        dx[X[1]] = [-a for a in unit(v)]
        dx[center] = sub(unit(v), unit(u))
        change, overlap = score(dx)
        slopes = [dot(unit(z), sub(mode[j], mode[center])) for j, z in zip(X, (u, v))]
        sign = 1 if change >= 0 else -1
        info.update(coordinate="C-X distance difference", X_indices_zero_based=X,
                    bond_derivatives=[sign*a for a in slopes], shape_signs=slopes[0]*slopes[1] < 0,
                    midpoint_error_bohr=midpoint, transverse_error_bohr=tilt,
                    geometry_defect_bohr=max(height, midpoint, tilt), overlap=overlap)
    info["coordinate_derivative"] = abs(change)
    info["lowest_mode_cartesian"] = [[a if change >= 0 else -a for a in row] for row in mode]
    return info


def analyze(data, *, grad_error=None, third_bound=None, stationarity=1e-5,
            geometry_tol=1e-3, min_overlap=0.5):
    symbols = data["symbols"]
    if not isinstance(symbols, list) or not all(isinstance(s, str) for s in symbols):
        raise ValueError("symbols must be a list of element labels")
    n, d = len(symbols), 3*len(symbols)
    X = [a for a in symbols if a not in ("C", "H")]
    nh3 = sorted(symbols) == ["H", "H", "H", "N"]
    if not nh3 and not (n == 6 and symbols.count("C") == 1 and symbols.count("H") == 3
                        and X[0] == X[1] and X[0] in ("F", "Cl", "Br", "I")):
        raise ValueError("expected NH3 or CH3X2 with identical halogens")
    xyz = array(data["xyz"], n)
    if len(set(map(tuple, xyz))) != n:
        raise ValueError("coincident atoms")
    mass = vector(data["mass"], n)
    h = number(data["step"])
    if min(mass) <= 0 or h <= 0:
        raise ValueError("positive masses and displacement required")
    masses = [m for m in mass for _ in range(3)]
    gradient = flat(array(data["gradient"], n))
    plus, minus = data["plus"], data["minus"]
    if not all(isinstance(a, list) and len(a) == d for a in (plus, minus)):
        raise ValueError("need one positive and one negative gradient per Cartesian coordinate")
    cols = [[x/(2*h) for x in sub(flat(array(p, n)), flat(array(m, n)))]
            for p, m in zip(plus, minus)]
    skew = max(abs(cols[i][j]-cols[j][i])/2 for i in range(d) for j in range(d))
    H = [[(cols[i][j]+cols[j][i])/2 for j in range(d)] for i in range(d)]
    B = internal_basis(xyz, mass)
    K = restrict(H, B)
    S = [[sum(m*u*v for m, u, v in zip(masses, x, y)) for x in B] for y in B]
    eig, mode, residual = modes(H, B, masses)
    shape = reaction(symbols, xyz, masses, mode)
    counts = inertia(K)

    def shifted(t):
        return inertia([[a-t*b for a, b in zip(x, y)] for x, y in zip(K, S)])

    # Test a rational lower margin near the numerical estimate. No reliance on
    # rounded eigenvalues: any positive margin must pass both shifted tests.
    margin = Q(0)
    if counts[1] == 0:
        guess = Q(str(min(map(abs, eig)))) * Q(999999, 1000000)
        for _ in range(20):
            if shifted(guess) == counts == shifted(-guess):
                margin = guess
                break
            guess /= 2
    weight = sum(1/m for m in masses)
    eta = None if grad_error is None else number(grad_error)
    L = None if third_bound is None else number(third_bound)
    tol, gt, ov = map(number, (stationarity, geometry_tol, min_overlap))
    if min(tol, gt, ov, eta or 0, L or 0) < 0 or ov > 1:
        raise ValueError("nonnegative bounds and overlap in [0,1] required")
    expected = (1, 0, d-7)
    gmax = max(map(abs, gradient))
    stationary = gmax <= tol
    matches = shape["shape_signs"] and shape["geometry_defect_bohr"] <= float(gt) and shape["overlap"] >= float(ov)
    evidence = counts == expected and stationary and matches
    budget = {
        "gradient_component_bound": None if eta is None else float(eta),
        "third_gradient_derivative_bound": None if L is None else float(L),
        "verified_discrete_eigenvalue_margin": float(margin),
        "exact_margin_fraction": str(margin),
        "gradient_error_threshold_if_zero_truncation": float(h*margin/weight),
        "stationarity_with_error": None if eta is None else gmax+eta <= tol,
        "conditional_index_one": None,
    }
    if L is not None:
        budget["strict_gradient_error_threshold"] = float(h*(margin/weight - h*h*L/6))
    if L is not None and eta is not None:
        error = eta/h + h*h*L/6
        beta = weight*error
        compatible = skew <= error
        stable = shifted(beta) == expected == shifted(-beta)
        budget.update(entry_error=float(error), eigenvalue_error=float(beta),
                      skew_compatible=compatible, conditional_index_one=compatible and stable)
    result = dict(symbols=symbols, step_bohr=float(h), gradient_inf=float(gmax),
                  stationarity_tolerance=float(tol), geometry_tolerance_bohr=float(gt),
                  minimum_overlap=float(ov), half_skew_max=float(skew), rigid_count=6,
                  inertia=dict(negative=counts[0], zero=counts[1], positive=counts[2]),
                  mass_weighted_eigenvalues=eig, jacobi_max_residual=residual,
                  signed_cm1=[math.copysign(CM*math.sqrt(abs(e)), e) for e in eig],
                  reaction=shape, stationary_screen=stationary, shape_screen=matches,
                  observed_support=evidence, uncertainty=budget)
    if "energy_plus" in data or "energy_minus" in data:
        p = vector(data["energy_plus"], d)
        m = vector(data["energy_minus"], d)
        result["energy_gradient_max_difference"] = float(max(
            abs((a-b)/(2*h)-c) for a, b, c in zip(p, m, gradient)))
        if "energy" in data:
            E = number(data["energy"])
            result["energy_diagonal_max_difference"] = float(max(
                abs((p[j]+m[j]-2*E)/(h*h)-H[j][j]) for j in range(d)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON file, or - for standard input")
    for key, default in (("grad-error", None), ("third-bound", None), ("stationarity", "1e-5"),
                         ("geometry-tol", "1e-3"), ("min-overlap", "0.5")):
        parser.add_argument("--"+key, type=Decimal, default=default)
    args = vars(parser.parse_args())
    path = args.pop("input")
    try:
        if path == "-":
            data = json.load(sys.stdin, parse_float=Decimal)
        else:
            with open(path, encoding="utf-8-sig") as stream:
                data = json.load(stream, parse_float=Decimal)
        result = analyze(data, **args)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
