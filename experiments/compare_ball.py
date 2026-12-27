"""Compare candidate expansions inside one common absolute-error ball.

Only the saved 16-field Gram and scalar data are needed. No external
packages, full integrals, fits, or ATG input. See COMPARISON.md.
"""
import argparse
from pathlib import Path
import json
import math


def matmul(a,b):
    return [[math.fsum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def dot(a,b):
    return math.fsum(x*y for row,col in zip(a,b) for x,y in zip(row,col))


def bounds(n, e, norm_sq, inner, *, angular_sq=None):
    if not 0. <= e < n or norm_sq < 0.:
        raise ValueError("invalid ball or candidate")
    if norm_sq == 0.:
        return [1.,1.]
    b = n*n-e*e
    angular = max(0., n*n*norm_sq-inner*inner if angular_sq is None else angular_sq)
    center = math.hypot(b-inner, math.sqrt(angular))/b
    rad = math.sqrt(norm_sq)*e/b
    return [max(0., center-rad),center+rad]


def compare(fifth, fits):
    if (fifth["xyz_sha256"],fifth["basis"]) != (fits["xyz_sha256"],fits["basis"]):
        raise ValueError("different molecule or basis")
    gram = fifth["full_gram"]
    coeff = fifth["mixed_coefficients"]
    out = []
    for row in fifth["rows"]:
        distance = row["distance_A"]
        fit = next(x for x in fits["rows"] if x["distance_A"] == distance)
        if "rank_one" not in fit:
            continue
        radius = distance/0.52917721092
        def partial(m):
            return [[math.fsum(coeff[d][i][j]/radius**d for d in range(m-1))
                     for j in range(len(gram))] for i in range(len(gram))]
        center = partial(5)
        gkg = matmul(matmul(gram,center),gram)
        n = math.sqrt(dot(gkg,center))
        e = row["fifth_error_scaled_F"]
        data = fit["rank_one"]
        if not math.isclose(n,data["norm"],rel_tol=1.e-10):
            raise ArithmeticError("center norm mismatch")
        ranges = {}
        for d in (2,3,4,5):
            a = partial(d)
            sq = dot(matmul(matmul(gram,a),gram),a)
            # Compute the area via the omitted polynomials. This avoids
            # subtracting two large equal terms when the candidate is K.
            diff = [[x-y for x,y in zip(r,t)] for r,t in zip(center,a)]
            dd = dot(matmul(matmul(gram,diff),gram),diff)
            area_sq = n*n*dd-dot(gkg,diff)**2
            ranges["degree_"+str(d)] = bounds(n,e,sq,dot(gkg,a),angular_sq=area_sq)
        leader = data["singular_values"][0]
        for label, amp in (("svd_rank_one",leader),("robust_rank_one",data["amplitude"])):
            ranges[label] = bounds(n,e,amp**2,amp*leader)
        if (not math.isclose(ranges["robust_rank_one"][1], data["robust_relative_upper"],
                             rel_tol=1.e-9,abs_tol=1.e-12)
                or not math.isclose(ranges["degree_5"][1],e/(n-e),rel_tol=1.e-8)):
            raise ArithmeticError("inversion and angular formulas disagree")
        out.append(dict(distance_A=distance,relative_F_ranges=ranges))
    return dict(geometry=fifth["geometry"],basis=fifth["basis"],rows=out,
                scope="Real-arithmetic Frobenius error ranges over the same ball. "
                      "No claim that endpoints arise from realizable molecules.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    folder = Path(__file__).resolve().parent/"observations"
    ap.add_argument("--input",type=Path,default=folder/"fifth-beta.json")
    ap.add_argument("--fits",type=Path,default=folder/"centered-beta.json")
    ap.add_argument("--out",type=Path,required=True)
    a = ap.parse_args()
    result = compare(json.loads(a.input.read_text()),json.loads(a.fits.read_text()))
    a.out.parent.mkdir(exist_ok=True,parents=True)
    with a.out.open("x",encoding="utf8") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")
    for r in result["rows"]:
        if r["distance_A"] in (75,80,100):
            print(r["distance_A"], r["relative_F_ranges"])
