# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Exact signed-permutation and internal orbit-span certificates."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd
from check import internal_basis

OCT = list(product(permutations(range(3)), product((-1, 1), repeat=3)))
I = ((0, 1, 2), (1, 1, 1))


def act(g, x):
    p, s = g
    return tuple(s[j] * x[p[j]] for j in range(3))


def multiply(g, h):
    p, s = g
    q, t = h
    return tuple(q[k] for k in p), tuple(s[i]*t[p[i]] for i in range(3))


def det(g):
    p, s = g
    return (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))*s[0]*s[1]*s[2]


def line(x):
    div = gcd(*x)
    if next(a for a in x if a) < 0:
        div = -div
    return tuple(a//div for a in x)


def cube_axes():
    axes = {line(x) for x in product((-1, 0, 1), repeat=3) if any(x)}
    counts = {2: 0, 3: 0}
    for g in OCT:
        p, signs = g
        assert sum(signs[i] for i in range(3) if p[i] == i) != -2
        if det(g) != 1 or g == I:
            continue
        g2 = multiply(g, g)
        order = 2 if g2 == I else 3 if multiply(g2, g) == I else 4
        if order < 4:
            axis, = [x for x in axes if act(g, x) == x]
            assert sum(map(abs, axis)) in ((1, 2) if order == 2 else (3,))
            counts[order] += 1
    assert counts == {2: 9, 3: 8}
    print("proper rotations of orders 2 and 3:", counts)


def triangle(u):
    return [u, u[1:]+u[:1], u[2:]+u[:2]]


def rank(rows):
    reduced = {}
    for row in rows:
        for j, pivot in reduced.items():
            if row[j]:
                row = [a-row[j]*b for a, b in zip(row, pivot)]
        if any(row):
            j = next(i for i, a in enumerate(row) if a)
            reduced[j] = [x/row[j] for x in row]
    return len(reduced)


def orbit_check(u, name, axial, pairs):
    n = (1, 1, 1)
    sites = [(0, 0, 0)] + triangle(u)
    masses = [14, 1, 1, 1]
    if axial:
        sites += [n, (-1, -1, -1)]
        masses = [12, 1, 1, 1, 19, 19]
    group = []
    for g in OCT:
        image = [act(g, x) for x in sites]
        if set(image[1:4]) == set(sites[1:4]) and set(image[4:]) == set(sites[4:]):
            group.append((g, [sites.index(y) for y in image]))
    assert len(group) == (3 if name == "C3" else 6)
    assert sum(det(g) == 1 for g, _ in group) == (6 if name == "D3" else 3)
    # Columns in the exact nullspace of the mass-weighted rigid constraints.
    B = internal_basis([[Q(v) for v in x] for x in sites], list(map(Q, masses)))
    d = len(B)
    rows = []
    for k in range(pairs):
        weights = [((j+2)**(k+2) + 7*j + 3*k) % 23 - 11 for j in range(d)]
        v = [sum(a*b for a, b in zip(weights, col)) for col in zip(*B)]
        for g, permutation in group:
            w = [Q(0)]*len(v)
            for i, target in enumerate(permutation):
                w[3*target:3*target+3] = act(g, v[3*i:3*i+3])
            rows.append(w)
    r = rank(rows)
    print(name, "CH3X2" if axial else "NH3", "directions", pairs, "rank", r, "of", d)
    assert r == d


def main():
    cube_axes()
    for u, name, factor in [((1, -1, 0), "D3", 1), ((2, -1, -1), "C3v", 2),
                            ((3, -2, -1), "C3", 2)]:
        for axial in (False, True):
            orbit_check(u, name, axial, factor*(1+int(axial)))
        if name == "C3":
            continue
        orbit = {frozenset(act(g, x) for x in triangle(u)) for g in OCT}
        proper = {frozenset(act(g, x) for x in triangle(u)) for g in OCT if det(g) == 1}
        assert len(orbit) == 8 and len(proper) == (4 if name == "D3" else 8)
        print(name, "unlabelled triangles in full/proper orbit:", len(orbit), len(proper))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
