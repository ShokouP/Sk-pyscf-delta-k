# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Audit the candidate substitution mode of F + CH3Cl on a fixed energy model."""
import argparse
from decimal import Decimal
from fractions import Fraction as Q
import json
import math
import sys

if __package__:
    from . import check as lin
else:
    import check as lin


def geometry(r, c, f, cl, hs):
    """Local geometry in a moving frame whose positive axis goes from F to Cl."""
    axis = lin.unit(lin.sub(r[cl], r[f]))
    rel = [lin.sub(p, r[c]) for p in r]
    axial = [lin.dot(x, axis) for x in rel]
    plane = [lin.sub(x, [z*u for u in axis]) for x, z in zip(rel, axial)]
    heights = [axial[j] for j in hs]
    radii = [lin.norm(plane[j]) for j in hs]
    centroid = [sum(plane[j][k] for j in hs)/3 for k in range(3)]
    h0, h1, h2 = [r[j] for j in hs]
    normal = lin.unit(lin.cross(lin.sub(h1,h0), lin.sub(h2,h0)))
    if lin.dot(normal, axis) < 0:
        normal = [-a for a in normal]
    transverse = max(lin.norm(plane[j]) for j in (f, cl))
    distances = [lin.norm(rel[j]) for j in (f, cl)]
    return dict(
        C_F_bohr=distances[0], C_Cl_bohr=distances[1], C_Cl_minus_C_F_bohr=distances[1]-distances[0],
        center_from_H_plane_bohr=lin.dot(normal,lin.sub(r[c],h0)),
        ring_axial_offset_bohr=sum(heights)/3, axis_F_to_Cl=axis,
        bracketed=axial[f] < 0 < axial[cl], axis_error_bohr=transverse,
        ring_center_error_bohr=lin.norm(centroid), ring_height_range_bohr=max(heights)-min(heights),
        ring_radius_range_bohr=max(radii)-min(radii),
        geometry_defect_bohr=max(transverse, lin.norm(centroid), max(heights)-min(heights),
                                  max(radii)-min(radii)))


def reaction(symbols, xyz, mass, v, preview):
    c, f, cl = [symbols.index(x) for x in ("C","F","Cl")]
    hs = [i for i, x in enumerate(symbols) if x == "H"]
    r = [list(map(float, row)) for row in xyz]
    m = list(map(float, mass))
    center = geometry(r,c,f,cl,hs)
    u, w = [lin.unit(lin.sub(r[j],r[c])) for j in (f,cl)]
    slopes = [lin.dot(axis,lin.sub(v[j],v[c])) for axis,j in ((u,f),(w,cl))]
    # q = distance(C,Cl) - distance(C,F), choose the sign of increasing q.
    if slopes[1] < slopes[0]:
        v = [[-a for a in row] for row in v]
        slopes = [-a for a in slopes]
    dq = slopes[1]-slopes[0]
    tangent_length = math.sqrt(1/m[f]+1/m[cl]+lin.dot(lin.sub(u,w),lin.sub(u,w))/m[c])
    overlap = min(1., dq/tangent_length)
    norm_m = math.sqrt(sum(a*lin.dot(x,x) for a,x in zip(m,v)))
    translation = lin.norm([sum(a*x[k] for a,x in zip(m,v)) for k in range(3)])/math.sqrt(sum(m))
    rel = [lin.sub(x,r[c]) for x in r]
    torques = [lin.cross(x,y) for x,y in zip(rel,v)]
    rotation = lin.norm([sum(a*x[k] for a,x in zip(m,torques)) for k in range(3)])
    rotation /= math.sqrt(sum(a*lin.dot(x,x) for a,x in zip(m,rel)))
    check = max(abs(norm_m-1),translation,rotation)
    if check > 1e-8:
        raise ArithmeticError("rigid projection or mass normalization failed")
    info = dict(
        coordinate="r(C,Cl) - r(C,F)", X_indices_zero_based=[f,cl],
        bond_derivatives=slopes, shape_signs=slopes[0] < 0 < slopes[1],
        coordinate_derivative=dq, overlap=overlap, lowest_mode_cartesian=v,
        mass_norm=norm_m, translation_residual=translation, rotation_residual=rotation,
        geometry_defect_bohr=center["geometry_defect_bohr"], center=center)
    if preview > 0:
        scale = preview/max(map(lin.norm,v))
        out = {}
        for name, s in (("minus",-1),("plus",1)):
            moved = [[a+s*scale*b for a,b in zip(x,y)] for x,y in zip(r,v)]
            g = geometry(moved,c,f,cl,hs)
            out[name] = {key: g[key] for key in ("C_F_bohr","C_Cl_bohr","C_Cl_minus_C_F_bohr",
                                                "center_from_H_plane_bohr")}
        out["opposite_changes"] = (out["plus"]["C_F_bohr"] < center["C_F_bohr"] < out["minus"]["C_F_bohr"]
                                   and out["minus"]["C_Cl_bohr"] < center["C_Cl_bohr"] < out["plus"]["C_Cl_bohr"])
        out["maximum_atomic_shift_bohr"] = preview
        info["preview"] = out
    return info


def uncertainty(K, B, masses, eig, counts, gmax, h, skew, eta, L, tol):
    S = [[sum(m*u*v for m,u,v in zip(masses,x,y)) for x in B] for y in B]
    def shifted(t):
        return lin.inertia([[a-t*b for a,b in zip(x,y)] for x,y in zip(K,S)])
    margin = Q(0)
    if counts[1] == 0:
        candidate = Q(str(min(map(abs,eig))))*Q(999999,1000000)
        for _ in range(20):
            if shifted(candidate) == counts == shifted(-candidate):
                margin = candidate
                break
            candidate /= 2
    weight = sum(1/m for m in masses)
    budget = dict(
        verified_discrete_eigenvalue_margin=float(margin), exact_margin_fraction=str(margin),
        gradient_error_threshold_if_zero_truncation=float(h*margin/weight),
        gradient_component_bound=None if eta is None else float(eta),
        third_gradient_derivative_bound=None if L is None else float(L),
        stationarity_with_error=None if eta is None else gmax+eta<=tol, conditional_index_one=None)
    if L is not None:
        budget["strict_gradient_error_threshold"] = float(h*(margin/weight-h*h*L/6))
    if eta is not None and L is not None:
        eps = eta/h + h*h*L/6
        beta = eps*weight
        budget.update(entry_error=float(eps),eigenvalue_error=float(beta),skew_compatible=skew<=eps,
                      conditional_index_one=skew<=eps and shifted(beta)==(1,0,11)==shifted(-beta))
    return budget


def analyze(data, *, grad_error=None, third_bound=None, stationarity=1e-5,
            geometry_tol=1e-3, min_overlap=0.5, preview_bohr=0.02):
    symbols = data["symbols"]
    if (not isinstance(symbols,list) or not all(isinstance(s,str) for s in symbols)
            or sorted(symbols)!=["C","Cl","F","H","H","H"]):
        raise ValueError("expect C, H, H, H, F, Cl. Isotopes change masses only")
    xyz = lin.array(data["xyz"],6)
    if len(set(map(tuple,xyz))) != 6:
        raise ValueError("coincident atoms")
    mass = lin.vector(data["mass"],6)
    masses = [m for m in mass for _ in range(3)]
    h = lin.number(data["step"])
    if min(mass)<=0 or h<=0:
        raise ValueError("positive masses and displacement required")
    gradient = lin.flat(lin.array(data["gradient"],6))
    gmax = max(map(abs,gradient))
    plus, minus = data["plus"],data["minus"]
    if not all(isinstance(x,list) and len(x)==18 for x in (plus,minus)):
        raise ValueError("expected 18 paired gradient displacements")
    cols = [[x/(2*h) for x in lin.sub(lin.flat(lin.array(p,6)),lin.flat(lin.array(m,6)))]
            for p,m in zip(plus,minus)]
    skew = max(abs(cols[i][j]-cols[j][i])/2 for i in range(18) for j in range(18))
    H = [[(cols[i][j]+cols[j][i])/2 for j in range(18)] for i in range(18)]
    B = lin.internal_basis(xyz,mass)
    K = lin.restrict(H,B)
    counts = lin.inertia(K)
    eig, v, residual = lin.modes(H,B,masses)
    eta = None if grad_error is None else lin.number(grad_error)
    L = None if third_bound is None else lin.number(third_bound)
    tol,gt,ov,preview = map(lin.number,(stationarity,geometry_tol,min_overlap,preview_bohr))
    if min(tol,gt,ov,preview,eta or 0,L or 0)<0 or ov>1:
        raise ValueError("negative bound or invalid overlap")
    budget = uncertainty(K,B,masses,eig,counts,gmax,h,skew,eta,L,tol)
    shape = reaction(symbols,xyz,mass,v,float(preview))
    matches = (shape["shape_signs"] and shape["center"]["bracketed"] and
               shape["geometry_defect_bohr"]<=float(gt) and shape["overlap"]>=float(ov))
    stationary = gmax<=tol
    report = dict(symbols=symbols,mass=list(map(float,mass)),step_bohr=float(h),gradient_inf=float(gmax),
                  stationarity_tolerance=float(tol),geometry_tolerance_bohr=float(gt),minimum_overlap=float(ov),
                  half_skew_max=float(skew),rigid_count=6,
                  inertia=dict(negative=counts[0],zero=counts[1],positive=counts[2]),
                  mass_weighted_eigenvalues=eig,jacobi_max_residual=residual,
                  signed_cm1=[math.copysign(lin.CM*math.sqrt(abs(e)),e) for e in eig],
                  reaction=shape,stationary_screen=stationary,shape_screen=matches,
                  observed_support=counts==(1,0,11) and stationary and matches,uncertainty=budget)
    if "energy_plus" in data or "energy_minus" in data:
        p,m = [lin.vector(data[key],18) for key in ("energy_plus","energy_minus")]
        report["energy_gradient_max_difference"] = float(max(
            abs((a-b)/(2*h)-c) for a,b,c in zip(p,m,gradient)))
        if "energy" in data:
            E = lin.number(data["energy"])
            report["energy_diagonal_max_difference"] = float(max(
                abs((p[j]+m[j]-2*E)/(h*h)-H[j][j]) for j in range(18)))
    return report


def self_test():
    # Distinct axial distances and a hydrogen plane displaced from carbon.
    # Projecting M - 2gg^T/(g^T M^-1 g) leaves one eigenvalue -1 and eleven +1.
    s = math.sqrt(3.)
    xyz = [[0,0,0],[2,0,0.4],[-1,s,0.4],[-1,-s,0.4],[0,0,-3],[0,0,4]]
    mass = [12,1,1,1,19,35]
    m = [Q(x) for x in mass for _ in range(3)]
    h = Q(1,128)
    def build(q):
        g = lin.flat([[0,0,z] for z in q])
        den = sum(x*x/y for x,y in zip(g,m))
        H = [[m[i]*int(i==j)-2*g[i]*g[j]/den for i in range(18)] for j in range(18)]
        def displacements(sign):
            return [[[sign*h*H[j][3*i+k] for k in range(3)] for i in range(6)] for j in range(18)]
        return dict(symbols=["C","H","H","H","F","Cl"],mass=list(mass),xyz=xyz,step=h,
                    gradient=[[0,0,0] for _ in mass],plus=displacements(1),minus=displacements(-1))
    data = build([-2,0,0,0,1,1])
    report = analyze(data,grad_error=0,third_bound=0)
    assert report["observed_support"] and report["uncertainty"]["conditional_index_one"]
    assert all(abs(x-y)<1e-11 for x,y in zip(report["mass_weighted_eigenvalues"],[-1]+[1]*11))
    assert report["reaction"]["preview"]["opposite_changes"] and report["reaction"]["overlap"] > .999999
    data["mass"][1] = 2
    isotope = analyze(data)
    assert isotope["observed_support"] and isotope["mass_weighted_eigenvalues"][1] < .99
    wrong = analyze(build([0,0,0,0,-1,1]),min_overlap=0)
    assert wrong["inertia"]["negative"]==1 and not wrong["reaction"]["shape_signs"]
    assert not wrong["observed_support"]
    assert not analyze(data,grad_error=1,third_bound=0)["uncertainty"]["conditional_index_one"]
    print("Synthetic unequal-bond, offset-plane, isotope, same-sign and uncertainty checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", help="gradient stencil in JSON, or - for stdin")
    parser.add_argument("--self-test",action="store_true")
    for key,default in (("grad-error",None),("third-bound",None),("stationarity","1e-5"),
                        ("geometry-tol","1e-3"),("min-overlap","0.5"),("preview-bohr","0.02")):
        parser.add_argument("--"+key,type=Decimal,default=default)
    args = vars(parser.parse_args())
    if args.pop("self_test"):
        if not __debug__:
            parser.error("self-test requires assertions")
        return self_test()
    path = args.pop("input")
    if not path:
        parser.error("input file or --self-test required")
    try:
        if path == "-":
            data = json.load(sys.stdin,parse_float=Decimal)
        else:
            with open(path,encoding="utf-8-sig") as stream:
                data = json.load(stream,parse_float=Decimal)
        print(json.dumps(analyze(data,**args),indent=2,allow_nan=False))
    except (ValueError,ArithmeticError,OSError,TypeError,KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
