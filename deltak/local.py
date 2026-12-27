"""Protect a prescribed neutral subspace inside a centered product.

Use real symmetric matrices in orthonormal coordinates. The compact
lower-triangle convention for svec weights off-diagonal entries by sqrt(2).
"""

import math

import numpy as np

from .centered import coupling


def _triangle(m):
    i, j = np.tril_indices(m)
    return i, j, np.where(i == j, 1., math.sqrt(2.))


def svec(a):
    """Isometric vectorization of a real symmetric matrix."""
    a = np.asarray(a)
    if (not np.isrealobj(a) or a.ndim != 2 or not len(a) or a.shape[0] != a.shape[1]
            or not np.allclose(a, a.T, atol=1.e-11, rtol=1.e-9)):
        raise ValueError("expected a real symmetric matrix")
    i, j, w = _triangle(len(a))
    return w*a[i, j]


def lift(o):
    """Matrix taking svec(D) to svec(o @ D @ o.T), including rectangular maps."""
    if not np.isrealobj(o):
        raise ValueError("expected real matrices")
    o = np.asarray(o, dtype=float)
    if o.ndim != 2 or min(o.shape) < 1 or not np.isfinite(o).all():
        raise ValueError("expected a finite nonempty matrix")
    i, j, w = _triangle(o.shape[1])
    rows, cols, scale = _triangle(o.shape[0])
    t = np.empty((len(rows), len(i)))
    for k, (p, q) in enumerate(zip(rows, cols)):
        t[k] = (.5*scale[k]*w)*(o[p, i]*o[q, j]+o[p, j]*o[q, i])
    return t


def center(matrix, m):
    """Remove one-body terms from a small square table in svec convention."""
    identity = svec(np.eye(m))/math.sqrt(m)
    if (not np.isrealobj(matrix)
            or np.shape(matrix) != (len(identity), len(identity))):
        raise ValueError("incompatible pair table")
    x = np.array(matrix, dtype=float, copy=True)
    x -= np.outer(identity, identity @ x)
    x -= np.outer(x @ identity, identity)
    return x


def restrict(pair, frame):
    """Product coefficient vectors on a chosen orthonormal orbital subspace."""
    w = np.asarray(frame)
    if (not np.isrealobj(w) or w.ndim != 2 or not 0 < w.shape[1] <= w.shape[0]
            or np.shape(pair) != (2, len(w), len(w)) or not np.isrealobj(pair)
            or not np.allclose(w.T @ w, np.eye(w.shape[1]), rtol=0., atol=1.e-8)):
        raise ValueError("need a matching pair and an orthonormal frame")
    return [svec(w.T @ x @ w) for x in pair]


def correction(pair, frame, target):
    """Exact-arithmetic orthogonal correction in the local neutral subspace."""
    a, b = restrict(pair, frame)
    if np.shape(target) != (len(a), len(b)):
        raise ValueError("incompatible local target")
    return center(target-np.outer(a, b), frame.shape[1])


def corrected_coupling(pair, frame, delta, density_a, density_b):
    """Add the stored correction to a centered-product contraction.

    frame has shape (n,m). For d=m*(m+1)//2, delta can be a (d,d) dense
    correction or (2,rank,d) factors as returned by compress(). Use matching
    factors from the same calculation. In a non-neutral application, include
    the missing one-body terms separately.
    """
    for x in (density_a, density_b):
        if not np.isrealobj(x) or not np.allclose(x, np.asarray(x).T):
            raise ValueError("need real symmetric densities")
    base = coupling(pair, density_a, density_b)
    w = np.asarray(frame)
    if (not np.isrealobj(w) or w.ndim != 2 or len(w) != len(density_a)
            or not np.isrealobj(delta)):
        raise ValueError("bad frame or correction")
    a, b = (svec(w.T @ x @ w) for x in (density_a, density_b))
    # Neutrality in the full space does not imply neutrality of a
    # restriction. Restore both exact trace projections after storage.
    u = svec(np.eye(w.shape[1])) / math.sqrt(w.shape[1])
    a, b = a-u*(u@a), b-u*(u@b)
    d = np.asarray(delta)
    if d.shape == (len(a), len(b)):
        change = np.einsum("i,ij,j->", a, d, b, dtype=np.float64)
    elif d.ndim == 3 and d.shape[0] == 2 and d.shape[2] == len(a):
        change = (d[0] @ a) @ (d[1] @ b)
    else:
        raise ValueError("wrong correction dimensions")
    value = base + float(change)
    if not math.isfinite(value):
        raise ArithmeticError("nonfinite corrected coupling")
    return value

def compress(delta, absolute_error, *, max_rank=64):
    """Fully pivoted cross approximation to an available small correction.

    Return FP64 factors of shape (2,rank,d) and the measured Frobenius
    errors after each step, starting with rank zero. No claim of minimum
    rank or of sublinear input work. Raises if the requested tolerance was
    not achieved when the final factors were explicitly re-evaluated.
    """
    if not np.isrealobj(delta):
        raise ValueError("expected a real table")
    a = np.asarray(delta, dtype=float)
    tol = float(absolute_error)
    if (a.ndim != 2 or not len(a) or a.shape != (len(a), len(a))
            or not np.isfinite(a).all() or not 0. < tol < math.inf
            or not isinstance(max_rank, int) or max_rank < 1):
        raise ValueError("invalid square table, absolute tolerance or rank limit")
    x = a.copy()
    path = [float(np.linalg.norm(x))]
    terms = []
    for _ in range(min(len(a),max_rank)):
        if path[-1] <= tol:
            break
        i, j = np.unravel_index(np.argmax(np.abs(x)), x.shape)
        h = math.sqrt(abs(x[i, j]))
        if h == 0. or not math.isfinite(h):
            raise ArithmeticError("invalid pivot")
        left = x[:,j]/h
        right = x[i,:]/math.copysign(h, x[i,j])
        terms.append((left, right))
        # Keep the extra work array smaller than a full dense residual.
        for k in range(0,len(x),128):
            x[k:k+128] -= np.outer(left[k:k+128], right)
        path.append(float(np.linalg.norm(x)))
    factors = np.empty((2,len(terms),len(a)))
    for k, (left, right) in enumerate(terms):
        factors[0,k] = left
        factors[1,k] = right
    actual = float(np.linalg.norm(a-factors[0].T@factors[1]))
    if not 0. <= actual <= tol:
        raise ArithmeticError("rank budget insufficient for requested absolute tolerance")
    path[-1] = actual
    return factors, path
