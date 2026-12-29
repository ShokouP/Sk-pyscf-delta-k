# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Gas-phase CH3Cl/CD3Cl isotope effect from two gradient stencils, without tunneling."""
import argparse
import json
import math
from decimal import Decimal
from fractions import Fraction as Q

if __package__:
    from . import check as lin
else:
    import check as lin

DEUTERIUM = Q("2.01410177812")
C2 = 6.62607015e-34 * 29979245800 / 1.380649e-23  # h c / k_B, K cm
SYMBOLS = {"neutral": ["C","H","H","H","Cl"], "ts": ["C","H","H","H","F","Cl"]}


def rotor(xyz, m):
    """Determinant of the inertia tensor about the isotope-specific center of mass."""
    com = [lin.dot(x, m)/sum(m) for x in zip(*xyz)]
    coords = [lin.sub(x, com) for x in xyz]
    I = [[sum(w*((i == j)*lin.dot(r, r)-r[i]*r[j]) for r, w in zip(coords, m))
          for j in range(3)] for i in range(3)]
    det = lin.dot(I[0], lin.cross(I[1], I[2]))
    if det <= 0:
        raise ValueError("nonlinear molecule required")
    return float(det)


def spectrum(xyz, m, H, kind, isotope):
    B = lin.internal_basis(xyz, m)
    counts = lin.inertia(lin.restrict(H, B))
    expected = (0,0,9) if kind == "neutral" else (1,0,11)
    if counts != expected:
        raise ValueError(f"{kind} {isotope} inertia {counts}, expected {expected}")
    eig, _, residual = lin.modes(H, B, [w for w in m for _ in range(3)])
    pos = [lin.CM*math.sqrt(x) for x in eig if x > 0]
    imag = [lin.CM*math.sqrt(-x) for x in eig if x < 0]
    if len(pos) != counts[2] or len(imag) != counts[0]:
        raise ArithmeticError(f"{kind} {isotope} numerical signs disagree with exact count")
    return dict(mass_u=list(map(float,m)), total_mass_u=float(sum(m)),
                inertia_determinant_u3_bohr6=rotor(xyz, m),
                inertia=dict(negative=counts[0], zero=counts[1], positive=counts[2]),
                positive_cm1=pos, imaginary_abs_cm1=imag[0] if imag else None,
                zpe_cm1=math.fsum(pos)/2, jacobi_max_residual=residual)


def molecule(data, kind):
    symbols = SYMBOLS[kind]
    if data["symbols"] != symbols:
        raise ValueError(f"{kind} expects ordered symbols {symbols}")
    n, d = len(symbols), 3*len(symbols)
    xyz = lin.array(data["xyz"], n)
    mass = lin.vector(data["mass"], n)
    if len(set(map(tuple,xyz))) != n or min(mass) <= 0:
        raise ValueError("distinct positions and positive masses required")
    hm = mass[1:4]
    if len(set(hm)) != 1 or hm[0] >= DEUTERIUM:
        raise ValueError("supply three equal light hydrogen masses in u")
    deuterated = [DEUTERIUM if s == "H" else w for s,w in zip(symbols,mass)]
    h = lin.number(data["step"])
    grad = lin.flat(lin.array(data["gradient"], n))
    pm = [data["plus"], data["minus"]]
    if h <= 0 or not all(isinstance(rows, list) and len(rows) == d for rows in pm):
        raise ValueError(f"expected {d} pairs of gradient displacements with a positive step")
    cols = [[x/(2*h) for x in lin.sub(lin.flat(lin.array(p,n)), lin.flat(lin.array(m,n)))]
            for p,m in zip(*pm)]
    skew = max(abs(cols[i][j]-cols[j][i])/2 for i in range(d) for j in range(d))
    H = [[(cols[i][j]+cols[j][i])/2 for i in range(d)] for j in range(d)]
    return dict(symbols=symbols, step_bohr=float(h), gradient_inf=float(max(map(abs,grad))),
                half_skew_max=float(skew), H=spectrum(xyz,mass,H,kind,"H"),
                D=spectrum(xyz,deuterated,H,kind,"D"))


def combine(neutral, ts, T):
    # log(k_H/k_D) = log Q_TS,H - log Q_TS,D - log Q_R,H + log Q_R,D.
    terms = [(ts["H"], 1), (ts["D"], -1), (neutral["H"], -1), (neutral["D"], 1)]
    def logratio(key):
        return math.fsum(sign*math.log(s[key]) for s,sign in terms)
    modes = [(nu,sign) for s,sign in terms for nu in s["positive_cm1"]]
    logs = dict(translation=1.5*logratio("total_mass_u"),
                rotation=0.5*logratio("inertia_determinant_u3_bohr6"),
                zero_point=-0.5*C2/T*math.fsum(sign*nu for nu,sign in modes),
                thermal=-math.fsum(sign*math.log(-math.expm1(-C2*nu/T)) for nu,sign in modes))
    total = math.fsum(logs.values())
    classical = math.fsum([logs["translation"], logs["rotation"],
                           -math.fsum(sign*math.log(nu) for nu,sign in modes)])
    imag = ts["H"]["imaginary_abs_cm1"]/ts["D"]["imaginary_abs_cm1"]
    return dict(temperature_K=T, k_H_over_k_D=math.exp(total), log_k_H_over_k_D=total,
                factors={k:math.exp(x) for k,x in logs.items()}, log_factors=logs,
                high_temperature=dict(classical_limit=math.exp(classical),
                                      imaginary_ratio=imag,
                                      relative_difference=math.expm1(classical-math.log(imag))),
                neutral=neutral, ts=ts)


def analyze(neutral, ts, temperature=300):
    T = float(lin.number(temperature))
    if T <= 0:
        raise ValueError("positive temperature in kelvin required")
    mn, mt = lin.vector(neutral["mass"],5), lin.vector(ts["mass"],6)
    if mn != mt[:4]+mt[-1:]:
        raise ValueError("use identical masses for shared atoms of CH3Cl and the transition state")
    return combine(molecule(neutral,"neutral"), molecule(ts,"ts"), T)


def self_test():
    # A synthetic invariant quadratic form with known H spectrum. Choose
    # an unstable C-H stretch to make the imaginary frequency mass-sensitive.
    def build(kind, saddle):
        symbols = SYMBOLS[kind]
        xyz = lin.array([[0,0,0],[2,0,1],[-1,2,1],[-1,-2,1]]+
                        ([[0,0,-4]] if kind == "ts" else [])+[[0,0,3]], len(symbols))
        m = [Q({"C":12,"H":1,"F":19,"Cl":35}[s]) for s in symbols]
        M = [a for a in m for _ in range(3)]
        d = len(M)
        g = [-2,0,-1,2,0,1]+[0]*(d-6)
        basis = [[x/w for x,w in zip(g,M)]]
        for v in lin.internal_basis(xyz,m):
            for u in basis:
                mu = [a*w for a,w in zip(u,M)]
                coeff = lin.dot(v,mu)/lin.dot(u,mu)
                v = lin.sub(v,[coeff*a for a in u])
            if any(v):
                basis.append(v)
        assert len(basis) == d-6
        H = [[Q(0)]*d for _ in range(d)]
        for k,b in enumerate(basis):
            a = [x*w for x,w in zip(b,M)]
            lam = Q(-1 if saddle and k==0 else 1, 100)/lin.dot(b,a)
            H = [[x+lam*a[i]*a[j] for i,x in enumerate(row)] for j,row in enumerate(H)]
        h = Q(1,128)
        def stencil(sign):
            return [[[sign*h*x for x in row[i:i+3]] for i in range(0,d,3)] for row in H]
        return dict(symbols=symbols, xyz=xyz, mass=m, gradient=[[0,0,0] for _ in m],
                    step=h, plus=stencil(1), minus=stencil(-1))

    r, t = build("neutral",False), build("ts",True)
    out = analyze(r,t)
    for species in ("neutral","ts"):
        assert all(abs(x-lin.CM/10)<1e-8 for x in out[species]["H"]["positive_cm1"])
    assert abs(out["ts"]["H"]["imaginary_abs_cm1"]-lin.CM/10)<1e-8
    high = out["high_temperature"]
    assert high["imaginary_ratio"] > 1.01 and abs(high["relative_difference"]) < 1e-11
    def partition(s, T):
        return (s["total_mass_u"]**1.5*math.sqrt(s["inertia_determinant_u3_bohr6"]) /
                math.prod(2*math.sinh(C2*x/(2*T)) for x in s["positive_cm1"]))
    for T in (300,600):
        n, ts = out["neutral"], out["ts"]
        ref = (partition(ts["H"],T)*partition(n["D"],T)/
               (partition(ts["D"],T)*partition(n["H"],T)))
        trial = combine(n,ts,T)
        assert abs(trial["k_H_over_k_D"]/ref-1) < 1e-12
        assert abs(math.prod(trial["factors"].values())/ref-1) < 1e-12
    try:
        molecule(build("ts",False),"ts")
    except ValueError as exc:
        assert "inertia" in str(exc)
    else:
        raise AssertionError("stable transition state accepted")
    print("Synthetic spectrum, RRHO ratios, high-temperature limit and saddle rejection passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("neutral", nargs="?")
    parser.add_argument("ts", nargs="?")
    parser.add_argument("--temperature", type=Decimal, default=Decimal(300))
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            parser.error("self-test requires assertions")
        return self_test()
    if not args.neutral or not args.ts:
        parser.error("neutral and transition-state JSON files required")
    def read(path):
        with open(path, encoding="utf-8-sig") as fp:
            return json.load(fp,parse_float=Decimal)
    try:
        result = analyze(read(args.neutral), read(args.ts), args.temperature)
        print(json.dumps(result,indent=2,allow_nan=False))
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
