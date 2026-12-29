# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Independent C3v orbit reconstruction and H/D RRHO audit from paired gradient probes."""
import argparse
from decimal import Decimal
from fractions import Fraction as Q
from itertools import permutations
import json
import math
from pathlib import Path

if __package__:
    from . import check as lin, kie
else:
    import check as lin
    import kie

TOL = Q("1e-8")
HALOGENS = {"F", "Cl", "Br", "I"}


def project(x):
    """Cartesian orthogonal projection off the three uniform translations."""
    mean = [sum(x[k::3])/(len(x)//3) for k in range(3)]
    return [a-mean[j%3] for j,a in enumerate(x)]


def maximum(x):
    return max(map(abs, x))


def group(symbols, xyz):
    """Return the six pullback permutations on flattened atom-major vectors."""
    origin = xyz[symbols.index("C")]
    r = [lin.sub(x,origin) for x in xyz]
    G = []
    defect = Q(0)
    for axes in permutations(range(3)):
        p = []
        for label,target in zip(symbols,r):
            distances = [(maximum([x[k]-t for k,t in zip(axes,target)]), i)
                         for i,x in enumerate(r) if symbols[i] == label]
            matches = [(d,i) for d,i in distances if d <= TOL]
            if len(matches) != 1:
                raise ValueError("C3v atom matching failed or is ambiguous in this frame")
            d,i = matches[0]
            defect = max(d,defect)
            p.extend(3*i+k for k in axes)
        G.append(tuple(p))
    d = 3*len(symbols)
    if (len(set(G)) != 6 or any(sorted(p)!=list(range(d)) for p in G)
            or any(tuple(p[j] for j in s) not in G for p in G for s in G)):
        raise ValueError("coordinate actions do not form the required group")
    return G,defect


def average(Y, X, G):
    """Sum of y x^T over paired columns, averaged over the six simultaneous actions."""
    M = [[lin.dot(a,b) for b in zip(*X)] for a in zip(*Y)]
    return [[sum(M[p[i]][p[j]] for p in G)/len(G) for j in range(len(M))]
            for i in range(len(M))]


def frame(data, centre, kind):
    model = centre.get("model",centre)
    labels = model["symbols"]
    n = {"neutral":5,"ts":6}[kind]
    if (not isinstance(labels,list) or len(labels)!=n or labels.count("C")!=1
            or labels.count("H")!=3 or any(s not in HALOGENS|{"C","H"} for s in labels)):
        raise ValueError("expected CH3X and CH3XY with halogens X and Y")
    xyz = lin.array(data["xyz"],n)
    if "xyz" in centre and maximum(lin.sub(lin.flat(xyz),lin.flat(lin.array(centre["xyz"],n))))>TOL:
        raise ValueError("packed and centre geometries differ")
    mass = lin.vector(model["mass"],n)
    hm = {m for m,s in zip(mass,labels) if s=="H"}
    if min(mass)<=0 or len(hm)!=1 or max(hm)>=kie.DEUTERIUM:
        raise ValueError("positive masses and equivalent light H atoms required")
    G,defect = group(labels,xyz)
    d = 3*n
    q = data["q"]
    if data["name"]!="C3v" or type(q) is not int or q<1 or len(data["X"])!=d:
        raise ValueError("expected C3v, positive integer q and 3N by q probe matrix X")
    rho = Q(q,d-3)
    if abs(lin.number(data["rho"])-rho)>TOL*rho:
        raise ValueError("rho must equal q/(3N-3)")
    cols = [list(v) for v in zip(*(lin.vector(row,q) for row in data["X"]))]
    X = list(map(project,cols))
    drift = max(maximum(lin.sub(x,y)) for x,y in zip(X,cols))
    norm_defect = max(abs(lin.dot(x,x)-1) for x in cols)
    if max(drift,norm_defect)>TOL:
        raise ValueError("probes must be translation free with unit norm")
    S = average(X,X,G)
    error = max(abs(S[i][j]/rho-int(i==j)+Q(int(i%3==j%3),n))
                for i in range(d) for j in range(d))
    # A strict row-sum bound below one rules out any missed internal direction.
    if error>TOL or d*error>=1:
        raise ValueError("missing directions or non-tight orbit frame")
    checks = dict(q=q, rho_fraction=str(rho), group_size=len(G), geometry_error_bohr=float(defect),
                  probe_translation_max=float(drift), probe_squared_norm_error=float(norm_defect),
                  relative_frame_entry_error=float(error), coverage_lower_bound=float(1-d*error))
    return labels,mass,xyz,G,X,rho,checks


def reconstruct(data, centre, kind):
    labels,mass,xyz,G,X,rho,checks = frame(data,centre,kind)
    n = len(labels)
    h = lin.number(data["step"])
    gradient = lin.flat(lin.array(data["gradient"],n))
    pm = [data["plus"],data["minus"]]
    if h<=0 or not all(isinstance(x,list) and len(x)==len(X) for x in pm):
        raise ValueError("positive step and one pair per probe required")
    raw = [[a/(2*h) for a in lin.sub(lin.flat(lin.array(p,n)),lin.flat(lin.array(m,n)))]
           for p,m in zip(*pm)]
    Y = list(map(project,raw))
    A = average(Y,X,G)
    d = 3*n
    H = [[(A[i][j]+A[j][i])/(2*rho) for j in range(d)] for i in range(d)]
    if any(H[i][j]!=H[p[i]][p[j]] for p in G for i in range(d) for j in range(d)):
        raise ArithmeticError("group invariance failed")
    if any(project(row)!=row for row in H):
        raise ArithmeticError("translation nullspace failed")
    fit = max(maximum(lin.sub([lin.dot(row,x) for row in H],y)) for x,y in zip(X,Y))
    scale = maximum(lin.flat(Y))
    if scale==0:
        raise ValueError("zero projected response")
    checks.update(step_bohr=float(h),gradient_inf=float(maximum(gradient)),
                  gradient_symmetry_error=float(max(abs(gradient[i]-gradient[p[i]])
                                                     for p in G for i in range(d))),
                  response_translation_max=float(max(maximum(lin.sub(y,z)) for y,z in zip(raw,Y))),
                  half_skew_max=float(max(abs(A[i][j]-A[j][i])/(2*rho)
                                          for i in range(d) for j in range(d))),
                  fit_max=float(fit),fit_over_response_max=float(fit/scale))
    return H,labels,mass,xyz,checks


def molecule(data, centre, kind, hessians):
    H,labels,mass,xyz,checks = reconstruct(data,centre,kind)
    heavy = [kie.DEUTERIUM if s=="H" else m for s,m in zip(labels,mass)]
    result = dict(symbols=labels,checks=checks,H=kie.spectrum(xyz,mass,H,kind,"H"),
                  D=kie.spectrum(xyz,heavy,H,kind,"D"))
    if hessians:
        result["hessian_Eh_per_bohr2"] = [list(map(float,row)) for row in H]
    return result


def analyze(neutral, ts, neutral_atoms, ts_atoms, temperature=300, hessians=False):
    T = float(lin.number(temperature))
    if T<=0:
        raise ValueError("positive temperature required")
    a = molecule(neutral,neutral_atoms,"neutral",hessians)
    b = molecule(ts,ts_atoms,"ts",hessians)
    shared = set(zip(b["symbols"],b["H"]["mass_u"]))
    if any(pair not in shared for pair in zip(a["symbols"],a["H"]["mass_u"])):
        raise ValueError("inconsistent shared elements or isotope masses")
    out = kie.combine(a,b,T)
    if any(not math.isfinite(x) or x<=0 for x in [out["k_H_over_k_D"],*out["factors"].values()]):
        raise ArithmeticError("rate ratio or partition factor outside floating-point range")
    return out


def self_test():
    def make(saddle):
        labels = ["C","H","H","H"]+(["F"] if saddle else [])+["I"]
        n = len(labels)
        xyz = [[0,0,0],[2,-1,-1],[-1,2,-1],[-1,-1,2]]+([[2,2,2]] if saddle else [])+[[-3,-3,-3]]
        centre = dict(xyz=xyz,model=dict(symbols=labels,mass=[12,1,1,1]+([19] if saddle else [])+[127]))
        # A Helmert basis on the first axis becomes tight after the six permutations.
        X = [[(int(i<j)-j*int(i==j))*int(k==0)/math.sqrt(j*(j+1))
              for i in range(n) for k in range(3)] for j in range(1,n)]
        v = [-2]*3+[0]*9+[1]*6 if saddle else [0]*(3*n)
        exact = [[(int(i==j)-int(i%3==j%3)/n-v[i]*v[j]/9)/100
                  for j in range(3*n)] for i in range(3*n)]
        def gradients(sign):
            return [[[sign*0.01*lin.dot(row,x) for row in exact[i:i+3]]
                     for i in range(0,3*n,3)] for x in X]
        data = dict(xyz=xyz,gradient=[[0,0,0]]*n,step=.01,plus=gradients(1),minus=gradients(-1),
                    name="C3v",X=list(map(list,zip(*X))),q=n-1,rho=1/3)
        return data,centre,exact
    a,c,A = make(False)
    b,e,B = make(True)
    out = analyze(a,b,c,e,hessians=True)
    for kind,expected in (("neutral",A),("ts",B)):
        recovered = out[kind]["hessian_Eh_per_bohr2"]
        assert maximum(lin.sub(lin.flat(recovered),lin.flat(expected)))<1e-14
    assert out["ts"]["D"]["imaginary_abs_cm1"]>0
    bad = dict(a,X=[row[:-1]+[row[0]] for row in a["X"]])
    for change in (bad,dict(a,rho=0),dict(a,plus=[]),dict(a,step=0),
                   dict(a,xyz=[[1,0,0]]+a["xyz"][1:])):
        try:
            reconstruct(change,c,"neutral")
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("Synthetic C3v reconstruction, spectra and failure checks passed.")


def load(path):
    with Path(path).open(encoding="utf-8-sig") as stream:
        return json.load(stream, parse_float=Decimal)


def read_pair(path, override):
    path = Path(path)
    return load(path),load(override or path.parent.parent/"centres"/path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("neutral",nargs="?")
    parser.add_argument("ts",nargs="?")
    parser.add_argument("--neutral-atoms")
    parser.add_argument("--ts-atoms")
    parser.add_argument("--temperature",type=Decimal,default=Decimal(300))
    parser.add_argument("--hessians",action="store_true")
    parser.add_argument("--self-test",action="store_true")
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            parser.error("self-test requires assertions")
        return self_test()
    if not args.neutral or not args.ts:
        parser.error("supply two packed files")
    try:
        a,c = read_pair(args.neutral,args.neutral_atoms)
        b,e = read_pair(args.ts,args.ts_atoms)
        out = analyze(a,b,c,e,args.temperature,args.hessians)
        print(json.dumps(out,indent=2,allow_nan=False))
    except (ArithmeticError,KeyError,OSError,TypeError,ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
