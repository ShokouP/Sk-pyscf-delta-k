"""Conditional correlation bounds for two repeated labels on a square.

A term is a four-leg tensor network with unrestricted real or complex local
maps. The six bond dimensions follow the order ia, jb, ib, ja, ij, ab.
This model measures network resources. It does not measure floating-point
work, memory, or time. All diagnostics use ordinary floating point.
"""

import math
from operator import index

H = math.sqrt(0.5)


def _dim(x):
    if isinstance(x, bool) or index(x) < 1:
        raise ValueError("dimensions must be positive integers")
    return index(x)


def crossed(s, x, y):
    """Two networks with different low-rank cuts, without a free shift."""
    s, x, y = map(_dim, (s, x, y))
    return ((s, s, 1, 1, x, y), (1, 1, s, s, x, y))


def network_cost(terms):
    """Sum of the width-normalized planar costs of all terms."""
    costs = []
    for term in terms:
        a, b, c, d, x, y = map(_dim, term)
        costs.append(math.sqrt(a * b * c * d) * (x * y) ** H)
    return math.fsum(costs)


def gate(m, n, cosine_lower, rtol, terms, *, norm_lower=0.0):
    """Necessary test on the whole ordered tensor, conditional on ATG.

    norm_lower must be a lower bound on the unscaled target Frobenius norm.
    For real, separately symmetric target and candidate, product_lower bounds
    the largest absolute product-state Rayleigh-quotient error from below.
    It need not apply to a specified state. Units match norm_lower.
    """
    m, n = _dim(m), _dim(n)
    c, t, norm = map(float, (cosine_lower, rtol, norm_lower))
    if (
        min(m, n) < 2
        or not 0 <= c <= 1
        or not 0 <= t < 1
        or norm < 0
        or not math.isfinite(norm)
    ):
        raise ValueError("bad dimensions, cosine, tolerance or norm")
    d = m * n
    g = max(0.0, c * math.sqrt(1.0 - t * t) - t * math.sqrt(1.0 - c * c))
    cost = network_cost(terms)
    bound = d**H * g * g
    q = min(1.0, cost / d**H)
    e = max(0.0, c * math.sqrt(1.0 - q) - math.sqrt(q * (1.0 - c * c)))
    scale = norm * e / math.sqrt(d)
    return dict(
        cost=cost,
        necessary=bound,
        cosine_lower=c,
        rtol=t,
        reject=bool(cost * (1.0 + 1e-10) < bound),
        min_relative_F=e,
        response_lower=scale,
        product_lower=scale * math.sqrt(2.0 / (min(m, n) + 2)),
    )


def choose(m, n, cosine_lower, rtol, candidates, *, use_atg=True):
    """Yield each eligible (name, factory). A factory is never run by the gate.

    Pass triples (name, terms, factory) in preference order. On every eligible
    candidate the caller must still fit and check the actual error. Turning
    use_atg off keeps every candidate, including the known negative controls.
    """
    for name, terms, factory in candidates:
        if not use_atg or not gate(m, n, cosine_lower, rtol, terms)["reject"]:
            yield name, factory

def dense_storage(m, n, cosine_lower, rtol, diagonal_cap, *, word_bytes=4, cap_mb=384.0):
    """Necessary bytes for a sum of explicit, untied, dense four-core terms.

    Each of the four local maps is stored in full. All six edges are
    allowed. In each summand the two diagonal dimensions obey x*y <=
    diagonal_cap. There are no free terms or free fixed factors. The result
    bounds the representation of the output, not its floating-point evaluation.
    See NETWORK.md, section 6. Assumes the cited spectral input.
    """
    m, n, limit, width = map(_dim, (m, n, diagonal_cap, word_bytes))
    cap = float(cap_mb)
    if cap < 0 or not math.isfinite(cap):
        raise ValueError("need a finite nonnegative coefficient cap in MB")
    info = gate(m, n, cosine_lower, rtol, ())
    d = m * n
    factor = 4 * math.sqrt(d) * limit ** (0.5 - H)
    needed = factor * info["necessary"]
    ratio = min(1.0, cap * 1.e6 / (width * factor * d**H))
    c = float(cosine_lower)
    error = max(0., c * math.sqrt(1 - ratio) - math.sqrt(ratio * (1 - c*c)))
    return dict(
        diagonal_product_cap=limit,
        bytes_per_entry=width,
        cap_MB=cap,
        required_entries_lower=needed,
        required_MB_lower=width * needed / 1.e6,
        min_relative_F=error,
        reject=bool(cap * 1.e6 * (1. + 1.e-10) < width * needed),
    )
