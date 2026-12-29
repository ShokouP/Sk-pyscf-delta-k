# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Read three reference ORCA Hessians. No third-party data included in this directory.
The independent readout follows the Kinisot mass, scale and position-average conventions.
"""

from pathlib import Path
import hashlib
import urllib.request
import math
import argparse
import json
import numpy as np

UPSTREAM = "b1969d5164b1ef69a5a51d46c60bea8b952925a2"
BASE = (
    "https://raw.githubusercontent.com/patonlab/Kinisot/"
    + UPSTREAM
    + "/benchmarks/nitroarene_phosphetane/"
)
HASHES = {
    "phno2": "01bcf941c9fe24dcb41a7365c1708fea6b224c27312d054602e79d597e21c661",
    "ts2": "5ee9ccb26b583c657a33fd9ec35cb6c719c1eda5679368c7cd202b1715c220cd",
    "ts1b": "5db59960413c5af21fb75fd69947c49e2abc0689a1c07ed84ef2c39607499277",
}
# Most abundant isotopes, apart from the common 15N tracer. Atomic mass units.
LIGHT = {
    "H": 1.007825032,
    "C": 12.0,
    "N": 15.000108898,
    "O": 15.994914619,
    "P": 30.973761998,
}
O18 = 17.999159612
SCALE = 0.9614
TEMP = 393.0
CM = math.sqrt(4.3597447222071e-18 / (5.29177210903e-11**2 * 1.66053906660e-27)) / (
    2 * math.pi * 2.99792458e10
)
C2 = 6.62607015e-34 * 2.99792458e10 / 1.380649e-23
B = C2 * CM * SCALE / TEMP
SITES = {"a": (0,), "b": (1,), "both": (0, 1)}


def verify(data, key):
    if hashlib.sha256(data).hexdigest() != HASHES[key]:
        raise ValueError("Unexpected source bytes: " + key)


def download(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for key in HASHES:
        f = directory / (key + ".hess")
        if f.exists():
            verify(f.read_bytes(), key)
            continue
        with urllib.request.urlopen(BASE + f.name, timeout=45) as req:
            data = req.read(1000001)
        verify(data, key)
        with f.open("xb") as stream:
            stream.write(data)


def read(directory, key):
    raw = (directory / (key + ".hess")).read_bytes()
    verify(raw, key)
    lines = [s.strip() for s in raw.decode("ascii").splitlines()]
    i = lines.index("$atoms") + 1
    n = int(lines[i])
    atoms = [r.split() for r in lines[i + 1 : i + 1 + n]]
    symbols = [r[0] for r in atoms]
    assert symbols.count("O") == 2 and symbols.count("N") == 1
    xyz = np.array([r[2:5] for r in atoms], float)
    avg = np.array([r[1] for r in atoms], float)
    k = lines.index("$vibrational_frequencies") + 1
    assert int(lines[k]) == n * 3
    original = np.array([r.split()[1] for r in lines[k + 1 : k + 1 + n * 3]], float)
    k = lines.index("$hessian") + 1
    d = 3 * n
    assert int(lines[k]) == d
    A = np.full((d, d), np.nan)
    k += 1
    while not np.isfinite(A[:, -1]).all():
        ids = list(map(int, lines[k].split()))
        assert ids and 0 <= ids[0] <= ids[-1] < d
        k += 1
        for j in range(d):
            v = lines[k].split()
            assert int(v[0]) == j and len(v) == len(ids) + 1
            A[j, ids] = np.array(v[1:], float)
            k += 1
    assert np.isfinite(A).all() and abs(A - A.T).max() < 1e-8
    masses = np.array([LIGHT[s] for s in symbols])
    sites = np.where(np.array(symbols) == "O")[0]
    return (A + A.T) * 0.5, xyz, masses, sites, avg, original


def rigid(x):
    t = np.tile(np.eye(3), (len(x), 1))
    r = np.cross(np.eye(3)[:, None, :], x - x.mean(0)).reshape(3, -1).T
    return np.column_stack([t, r])


def frames(x, m):
    """Return a mass-normal orthonormal basis for rigid and internal vectors."""
    v = np.repeat(np.sqrt(m), 3)
    Q = np.linalg.qr(v[:, None] * rigid(x), mode="complete")[0] / v[:, None]
    return Q[:, :6], Q[:, 6:]


def masssets(m, sites):
    yield "light", m
    for key, indices in SITES.items():
        d = m.copy()
        d[sites[list(indices)]] = O18
        yield key, d


def sym(A):
    return (A + A.T) * 0.5


def reference(A, x, m, saddle):
    W = frames(x, m)[1]
    ev = np.linalg.eigvalsh(sym(W.T @ A @ W))
    assert np.sum(ev < 0) == int(saddle) and min(abs(ev)) > 1.0e-14
    return ev


def sigma(ev):
    return np.sqrt(abs(ev)) * np.sign(ev) * CM


def direct(a, b, heat=B):
    """Log of the reduced partition function ratio divided by the imaginary ratio."""
    n = int(a[0] < 0)
    assert n == int(b[0] < 0)

    def stable(x):
        z = heat * np.sqrt(x[n:]) / 2
        return np.log(np.sinh(z) / z)

    out = math.fsum(stable(a) - stable(b))
    if n:
        out += 0.5 * math.log(b[0] / a[0])
    return out


def full(directory, key):
    A, x, m, sites, avg, original = read(directory, key)
    saddle = key != "phno2"
    e = reference(A, x, avg, saddle)
    dev = max(abs(np.sort(original) - np.sort(np.r_[sigma(e), np.zeros(6)])))
    group = {tag: reference(A, x, d, saddle) for tag, d in masssets(m, sites)}
    a = group["light"]
    rates = {tag: direct(a, group[tag]) for tag in SITES}
    return dict(
        atoms=len(x),
        oxygen_numbers=(sites + 1).tolist(),
        orca_max_cm1=float(dev),
        signed_low=float(sigma(a)[0]),
        signed_label={tag: float(sigma(group[tag])[0]) for tag in SITES},
        log_rho=rates,
    )


def combine(r, s):
    out = {
        name: np.exp(np.asarray(r[name]) - np.asarray(s[name])[::-1]) for name in SITES
    }

    def mean(z):
        return np.logaddexp(z["a"], z["b"]) - math.log(2)

    out["single"] = np.exp(mean(r) - mean(s)[::-1])
    return {k: v.tolist() for k, v in out.items()}


def pairs(data):
    def wrap(k):
        return {t: [v, v] for t, v in data[k]["log_rho"].items()}

    return {
        key: {tag: val[0] for tag, val in combine(wrap("phno2"), wrap(key)).items()}
        for key in ("ts2", "ts1b")
    }


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.fetch:
        download(a.data)
    obs = {k: full(a.data, k) for k in HASHES}
    print(json.dumps(dict(reference=obs, kie=pairs(obs)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
