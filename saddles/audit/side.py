# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Enclose the RRHO H/D ratio for two exact Cartesian symmetric matrices."""
import argparse
from collections import Counter
from decimal import (Decimal, Context, ROUND_FLOOR, ROUND_CEILING, Underflow, Subnormal)
from fractions import Fraction as Q
from functools import lru_cache
import json
import math

if __package__:
    from . import check as lin
else:
    import check as lin

CM = Q("5140.48714371583")
C2 = Q("6.62607015e-34") * 29979245800 / Q("1.380649e-23")
D_MASS = Q("2.01410177812")
CTX = Context(prec=56)
CTX.traps[Underflow] = CTX.traps[Subnormal] = True


def rational(x):
    if type(x) in (list,tuple) and len(x)==2:
        a,b = map(rational,x)
        if a.denominator!=1 or b.denominator!=1 or not b:
            raise ValueError("expected integer numerator and nonzero integer denominator")
        return a/b
    if type(x) not in (int,Decimal,str,Q):
        raise ValueError("use exact numbers, decimal strings or integer fractions")
    return Q(x)


def parse(data, n):
    symbols = data["symbols"]
    if (len(symbols)!=n or symbols.count("C")!=1 or symbols.count("H")!=3 or
            not set(symbols)<={"C","H","F","Cl","Br","I"}):
        raise ValueError("expected CH3X and CH3XY")
    xyz = [list(map(rational,row)) for row in data["xyz"]]
    m = list(map(rational,data["mass"]))
    if (len(xyz)!=n or any(len(x)!=3 for x in xyz) or len(set(map(tuple,xyz)))!=n
            or len(m)!=n or min(m)<=0):
        raise ValueError("expected distinct Cartesian triples and positive masses")
    light = {w for s,w in zip(symbols,m) if s=="H"}
    if len(light)!=1 or max(light)>=D_MASS:
        raise ValueError("expected equivalent light hydrogen masses")
    d = 3*n
    upper = data["upper"]
    if len(upper)==d and all(isinstance(row,list) and len(row)==d-i for i,row in enumerate(upper)):
        upper = lin.flat(upper)
    if len(upper)!=d*(d+1)//2:
        raise ValueError("wrong upper triangle length")
    H = [[None]*d for _ in range(d)]
    entries = iter(upper)
    for i in range(d):
        for j in range(i,d):
            H[i][j] = H[j][i] = rational(next(entries))
    return symbols,xyz,m,H


def integer_inertia(A):
    """Exact symmetric Bareiss elimination. A is a mutable integer matrix."""
    n = len(A)
    prev = 1
    neg = 0
    for k in range(n):
        p = next((j for j in range(k,n) if A[j][j]),None)
        if p is None:
            tail = [[Q(a,prev) for a in row[k:]] for row in A[k:]]
            a,b,c = lin.inertia(tail)
            return neg+a,b,k-neg+c
        if p!=k:
            A[p],A[k] = A[k],A[p]
            for row in A:
                row[p],row[k] = row[k],row[p]
        pivot = A[k][k]
        neg += int((pivot<0)!=(prev<0))
        for i in range(k+1,n):
            for j in range(i,n):
                v,rem = divmod(pivot*A[i][j]-A[i][k]*A[k][j],prev)
                if rem:
                    raise ArithmeticError("nonexact fraction-free division")
                A[i][j] = A[j][i] = v
        prev = pivot
    return neg,0,n-neg


def eig_ticks(K, S, guesses, expected, bits):
    """Enclose each ordered root by adjacent dyadic ticks or an exact tick."""
    den = math.lcm(*(a.denominator for matrix in (K,S) for row in matrix for a in row))
    scale = 1 << bits
    def clear(A,factor):
        return [[a.numerator*(den//a.denominator)*factor for a in row] for row in A]
    A,B = clear(K,scale),clear(S,1)
    @lru_cache(None)
    def count(j):
        return integer_inertia([[x-j*y for x,y in zip(a,b)] for a,b in zip(A,B)])
    if count(0)!=expected:
        raise ValueError(f"projected inertia {count(0)}, expected {expected}")
    ticks = []
    for i,guess in enumerate(guesses):
        def reached(j):
            neg,zero,_ = count(j)
            return neg+zero>i
        k = math.floor(guess*scale) if math.isfinite(guess) else 0
        span = 1
        if reached(k):
            hi = k
            while reached(hi-span):
                span *= 2
            lo = hi-span
        else:
            lo = k
            while not reached(lo+span):
                span *= 2
            hi = lo+span
        while hi-lo>1:
            mid = (lo+hi)//2
            if reached(mid):
                hi = mid
            else:
                lo = mid
        if count(hi)[0]<=i:
            lo = hi
        if lo<=0<=hi:
            raise ArithmeticError("a nonzero root interval touches zero, increase --bits")
        ticks.append((lo,hi))
    return ticks,count.cache_info().currsize


def directed(x, up):
    ctx = CTX.copy()
    ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
    return ctx.divide(Decimal(x.numerator),Decimal(x.denominator))


def transcend(x, name, up):
    # Both functions are increasing. Round the argument outwards, then pad the
    # nearest-rounded transcendental by one adjacent representable number.
    if name=="ln" and x<=0:
        raise ArithmeticError("unresolved positive logarithm argument")
    if name=="exp" and x < -200:
        return Q(1,1<<200) if up else Q(0)
    arg = directed(x,up)
    near = getattr(arg,name)(context=CTX)
    return Q(near.next_plus(CTX) if up else near.next_minus(CTX))


def decimals(interval):
    return [str(directed(x,up)) for x,up in zip(interval,(False,True))]


def frequency(tick, bits, up):
    square = CM**2 * Q(abs(tick),1<<bits)
    scale = 10**34
    a = math.isqrt((square.numerator*scale*scale)//square.denominator)
    return Q(a+int(up),scale)


def oscillator(x, up):
    z = 1-transcend(-x,"exp",up)
    return -x/2-transcend(z,"ln",not up)


def rotor_factor(xyz,m):
    # mass^3 times the determinant of the inertia tensor about the mass center.
    total = sum(m)
    center = [lin.dot(x,m)/total for x in zip(*xyz)]
    shifted = [lin.sub(x,center) for x in xyz]
    I = [[sum(w*(int(i==j)*lin.dot(r,r)-r[i]*r[j]) for r,w in zip(shifted,m))
          for j in range(3)] for i in range(3)]
    value = total**3*lin.dot(I[0],lin.cross(I[1],I[2]))
    if value<=0:
        raise ValueError("nonpositive mass-rotation determinant")
    return value


def species(xyz,m,H,T,bits,saddle):
    B = lin.internal_basis(xyz,m)
    masses = [w for w in m for _ in range(3)]
    K = lin.restrict(H,B)
    S = [[sum(a*w*b for a,w,b in zip(x,masses,y)) for y in B] for x in B]
    try:
        guesses,_,_ = lin.modes(H,B,masses)
    except (ArithmeticError,ValueError):
        guesses = [0.]*len(B)
    inertia = (1,0,11) if saddle else (0,0,9)
    ticks,tests = eig_ticks(K,S,guesses,inertia,bits)
    mass_rot = rotor_factor(xyz,m)
    loglo = transcend(mass_rot,"ln",False)/2
    loghi = transcend(mass_rot,"ln",True)/2
    positive,imag = [],None
    for a,b in ticks:
        if b<0:
            imag = decimals((frequency(b,bits,False),frequency(a,bits,True)))
            continue
        low,high = frequency(a,bits,False),frequency(b,bits,True)
        positive.append(decimals((low,high)))
        loglo += oscillator(C2*high/T,False)
        loghi += oscillator(C2*low/T,True)
    report = dict(inertia=inertia,lambda_ticks=ticks,inertia_evaluations=tests,
                  positive_cm1=positive,imaginary_abs_cm1=imag,
                  reduced_log_partition=decimals((loglo,loghi)))
    return report,loglo,loghi


def analyze(data, bits=48):
    if type(bits)!=int or not 1<=bits<=256:
        raise ValueError("expect between 1 and 256 bisection bits")
    T = rational(data["temperature"])
    if T<=0:
        raise ValueError("positive temperature required")
    neutral = parse(data["neutral"],5)
    ts = parse(data["ts"],6)
    if Counter(zip(neutral[0],neutral[2]))-Counter(zip(ts[0],ts[2])):
        raise ValueError("inconsistent common masses")
    out = dict(temperature_K=str(T),bits=bits,lambda_denominator=1<<bits)
    lower = upper = Q(0)
    for name,(labels,xyz,m,H) in (("neutral",neutral),("ts",ts)):
        out[name] = {}
        heavy = [D_MASS if s=="H" else w for w,s in zip(m,labels)]
        for symbol,mass in (("H",m),("D",heavy)):
            report,lo,hi = species(xyz,mass,H,T,bits,name=="ts")
            out[name][symbol] = report
            if (name=="ts")== (symbol=="H"):
                lower += lo
                upper += hi
            else:
                lower -= hi
                upper -= lo
    if lower>upper:
        raise ArithmeticError("invalid interval")
    logratio = decimals((lower,upper))
    ratio = decimals((transcend(lower,"exp",False),transcend(upper,"exp",True)))
    side = "above_one" if Decimal(ratio[0])>1 else "below_one" if Decimal(ratio[1])<1 else "unresolved"
    out.update(log_k_H_over_k_D=logratio,k_H_over_k_D=ratio,side=side)
    return out


def self_test():
    def build(saddle):
        labels = ["C","H","H","H"]+(["F"] if saddle else [])+["Cl"]
        m = [{"C":12,"H":1,"Cl":35,"F":19}[s] for s in labels]
        xyz = [[0,0,0],[2,0,1],[-1,2,1],[-1,-2,1]]+([[0,0,-4]] if saddle else [])+[[0,0,3]]
        mass = [w for w in m for _ in range(3)]
        d = len(mass)
        g = lin.flat([[0,0,z] for z in [-2,0,0,0,1,1]]) if saddle else [0]*d
        den = sum(Q(x*x,w) for x,w in zip(g,mass)) if saddle else Q(1)
        s = Q(1,1024) if saddle else Q(1,8)
        upper = [s*(mass[i]*int(i==j)-2*g[i]*g[j]/den)
                 for i in range(d) for j in range(i,d)]
        return dict(symbols=labels,mass=m,xyz=xyz,upper=[str(x) for x in upper])
    assert integer_inertia([[0,3],[3,0]])==(1,0,1)
    K = [[Q(-1),Q(0)],[Q(0),Q(2)]]
    S = [[Q(3),Q(0)],[Q(0),Q(3)]]
    ticks,_ = eig_ticks(K,S,[1.,-1.],(1,0,1),8)
    assert ticks==[(-86,-85),(170,171)]
    data = dict(temperature="302",neutral=build(False),ts=build(True))
    out = analyze(data)
    assert out["side"]=="above_one"
    assert out["neutral"]["H"]["lambda_ticks"]==[(1<<45,1<<45)]*9
    assert out["ts"]["H"]["lambda_ticks"]==[(-(1<<38),-(1<<38))]+[(1<<38,1<<38)]*11
    assert Q(out["ts"]["H"]["imaginary_abs_cm1"][0])<=CM/32<=Q(out["ts"]["H"]["imaginary_abs_cm1"][1])
    print("Synthetic inertia, bisection, repeated roots, frequency and ratio checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",nargs="?")
    parser.add_argument("--bits",type=int,default=48)
    parser.add_argument("--self-test",action="store_true")
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            parser.error("self-test requires assertions")
        return self_test()
    if not args.input:
        parser.error("input JSON required")
    try:
        with open(args.input,encoding="utf-8-sig") as stream:
            out = analyze(json.load(stream,parse_float=Decimal),args.bits)
        print(json.dumps(out,indent=2,allow_nan=False))
    except (ArithmeticError,KeyError,OSError,TypeError,ValueError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
