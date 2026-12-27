"""Relative-error decisions from a low-order center and an absolute error radius.

All statements concern a Frobenius ball in exact arithmetic. Only the
four-core exclusion uses the external ATG hypothesis. See CENTERED.md.
"""

import math
from operator import index

import numpy as np

from .atg import H, _dim


def rank_one(gram, coefficient, radius):
    """Robust one-product fit for K = F.T @ C @ F, G = F @ F.T.

    The rows of F are vectorized fields. A positive-definite Gram is
    required. The returned weights multiply the original rows to give two
    unit factors, before multiplying their outer product by amplitude.
    radius is an absolute Frobenius error in the units of K.
    """
    if not (np.isrealobj(gram) and np.isrealobj(coefficient)):
        raise ValueError("expected real matrices")
    g, c = np.asarray(gram, dtype=float), np.asarray(coefficient, dtype=float)
    rad = float(radius)
    if (g.ndim != 2 or len(g) == 0 or g.shape[1] != len(g) or c.shape != g.shape
            or not np.isfinite(g).all() or not np.isfinite(c).all()
            or not np.allclose(g, g.T, rtol=1.e-10, atol=1.e-12)
            or np.any(g.diagonal() <= 0.) or not 0. <= rad < math.inf):
        raise ValueError("bad field Gram, coefficient matrix or radius")
    scale = np.sqrt(g.diagonal())
    correlation = g/np.outer(scale, scale)
    l = np.linalg.cholesky((correlation+correlation.T)*0.5)*scale[:, None]
    u, s, vt = np.linalg.svd(l.T @ c @ l, full_matrices=False)
    norm = float(np.linalg.norm(s))
    if not np.isfinite(norm) or norm <= rad:
        raise ValueError("the ball must exclude the origin")
    eta = rad/norm
    sine = float(np.linalg.norm(s[1:]))/norm
    cosine = float(s[0])/norm
    root = math.sqrt(1.-eta**2)
    co = max(0., cosine*root-sine*eta)
    err = min(1., sine*root+cosine*eta) if co > 0. else 1.
    return dict(
        norm=norm, radius=rad, eta=eta, singular_values=s.tolist(),
        rank_one_center_residual=sine, robust_relative_upper=err,
        amplitude=norm*root*co,
        left=np.linalg.solve(l.T, u[:, 0]).tolist(),
        right=np.linalg.solve(l.T, vt[0, :]).tolist(),
    )


def projected_storage(n, r, norm, radius, length, parallel, *, diagonal_cap,
                      rtol=.10, word_bytes=2, cap_mb=200.):
    """Necessary storage after free one-body terms, conditional on ATG.

    n is the original dimension, r the dimension in each leg of each of
    four orthogonal transition blocks. Each center block has the same norm
    length and absolute overlap parallel with a normalized identity.
    """
    n, r, limit, word = map(_dim, (n, r, diagonal_cap, word_bytes))
    norm, radius, length, parallel, tol, cap = map(
        float, (norm, radius, length, parallel, rtol, cap_mb))
    if (min(n, r) < 2 or 2*r > n or not 0. <= radius < norm < math.inf
            or not 0. <= parallel <= length*(1.+1.e-10)
            or not 0. < 2*length <= norm*(1.+1.e-10)
            or not 0. <= tol < 1. or not 0. <= cap < math.inf):
        raise ValueError("bad block dimensions, norms, tolerance or budget")
    eta = radius/norm
    c = min(1., parallel/length)
    a = min(1., 2.*length/norm)
    # Any feasible line must be close to the ball center.
    total = math.asin(eta)+math.asin(tol)
    t = min(1., math.sin(min(total, math.pi/2))/a)
    gap = max(0., c*math.sqrt(1.-t*t)-t*math.sqrt(1.-c*c))
    price = (r*r)**H
    # Store charged local maps in the original n-dimensional space.
    per_unit = word*4*n*limit**(0.5-H)/1.e6
    minimum = price*gap**2
    q = min(1., cap/(per_unit*price))
    line = a*max(0., c*math.sqrt(1.-q)-math.sqrt(q*(1.-c*c)))
    floor = max(0., line*math.sqrt(1.-eta*eta)-eta*math.sqrt(1.-line*line))
    return dict(
        original_n=n, projected_r=r, bytes_per_entry=word, cap_MB=cap,
        diagonal_product_cap=limit, rtol=tol, eta=eta,
        required_cost_lower=minimum, required_MB_lower=per_unit*minimum,
        cap_relative_lower=floor, reject=bool(cap*(1.+1.e-10)<per_unit*minimum),
    )


def coupling(pair, density_a, density_b, *, rows=128):
    """Contract two real density matrices with a saved product, in FP64.

    pair has shape (2,n,n). Indices on each density use the monomer's own
    orthonormal basis. A centered product omits the one-body part of H.
    """
    p = np.asarray(pair)
    a, b = map(np.asarray, (density_a, density_b))
    count = index(rows)
    if (count < 1 or p.ndim != 3 or p.shape[0] != 2 or p.shape[1] != p.shape[2]
            or not p.shape[1] or a.shape != p.shape[1:] or b.shape != a.shape
            or not all(np.isrealobj(x) for x in (p, a, b))):
        raise ValueError("expected one pair and two matching real square densities")
    def contract(field, dm):
        return math.fsum(float(np.einsum(
            "ij,ij->", field[i:i+count], dm[i:i+count], dtype=np.float64,
        )) for i in range(0, len(dm), count))
    value = contract(p[0], a)*contract(p[1], b)
    if not math.isfinite(value):
        raise ArithmeticError("nonfinite coupling")
    return value
