"""Recompute selected claims from the archived JSON files with Python only.

This checks the published records. It does not repeat electronic structure
calculations, reconstruct a large four-index table, or prove the external
spectral hypothesis. Run from a checkout, without Python's -O option.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(root):
    def read(name):
        return json.loads((root/(name+".json")).read_text(encoding="utf8"))

    def row(name, distance):
        return next(q for q in read(name)["rows"] if q["distance_A"] == distance)

    def saved_input_digest(name):
        # These five inputs were hashed with CRLF when the Windows runs wrote
        # them. Git ships LF. Restore only the recorded newline convention.
        raw = (root/(name+".json")).read_bytes()
        lf = raw.replace(b"\r\n", b"\n")
        original = lf.replace(b"\n", b"\r\n")
        check(raw in (lf, original) and b"\r" not in lf, "unexpected line endings")
        return hashlib.sha256(original).hexdigest()

    score = read("no-floor")
    scores = [q["released"]["budget_floor"] for q in score["fixed"]]
    check(len(scores)==8 and score["complete"] and min(scores)>16, "score range")
    check(all(q["all_same_bits"] and q["guard"]["calls"]==0
              for q in score["fixed"]), "original table ablation")
    check(score["ground"]["guard"]["calls"]==0, "ground control")
    print("Score ablation, eight tables",min(scores),max(scores))
    for name in ("toluene-1","toluene-4","caffeine-4"):
        data = read(name)
        check(data["complete"] and data["df_verified"], "DF verification")
        case = data["case"]
        times = {}
        for method in ("native","grid","mixed","delta"):
            x = [r["wall_s"] for r in case["runs"] if r["method"] == method]
            check(len(x)==4 and math.isclose(median(x),case["summary"][method]["median_s"]),
                  "median time")
            times[method] = round(median(x),5)
        print(name,times)
    for ref, alt in [("native-diffuse","sector-diffuse"),("native-diffuse","azo-grouped"),
                     ("native-estr","estr-packed")]:
        a, b = read(ref), read(alt)
        check(all(a[k]==b[k] for k in ("sha","basis","xc","o","v","level")), "TDA input")
        check(abs(a["ground_E_Eh"]-b["ground_E_Eh"])<1.e-7, "TDA reference")
        x, y = a["excited"], b["excited"]
        n = len(x["eV"])
        check(n==len(y["eV"])==len(y["residual_Eh"]), "TDA roots")
        cap = b["cap_mb"]
        check(y["retained_K_MB"] <= cap < a["dense_K_MB"],"TDA cap")
        check(max(y["residual_Eh"]) < y["residual_limit"],"TDA residual")
        def err(key):
            return max(abs(l-r) for l,r in zip(x[key],y[key]))
        print(alt,"roots",n,"ratio",x["total_s"]/y["total_s"],
              "max |dE| eV",err("eV"),"max |df|",err("oscillator"),
              "max residual Eh",max(y["residual_Eh"]))
    for item in read("storage")["rows"]:
        name = item["geometry"]
        x = row("axial-"+name,18)
        y = row("axial-"+name,24)
        check(y["stop_network_search"] and y["cost_ratio_upper"] <= 1.05,"stop criterion")
        c, t, n = x["cosine_lower"], item["rtol"], item["n"]
        g = max(0.,c*math.sqrt(1-t*t)-t*math.sqrt(1-c*c))
        st = item["four_core"]
        d = st["diagonal_product_cap"]
        h = math.sqrt(.5)
        mb = 4*st["bytes_per_entry"]*n*d**(.5-h)*(n*n)**h*g*g/1.e6
        check(math.isclose(mb,st["required_MB_lower"]) and
              item["explicit_two_rings_MB"]<=st["cap_MB"]<mb, "storage")
        check(x["product_rel_upper"] < t < x["crossed"]["min_relative_F"], "direct product")
        print(name,"MB lower",mb,"vs product",item["product_f64_MB"],
              "relative upper",x["product_rel_upper"],"24 A cost ratio",y["cost_ratio_upper"])
    misses = []
    data = read("neutral-high")
    for r in data["rows"]:
        f = r["prediction"]["refined"]
        val = r["four_center_Eh"]
        miss = max(0.,f["lo_Eh"]-val,val-f["hi_Eh"])
        if miss > 0.:
            misses.append((r["direction"],r["R_A"],miss))
        check(miss<=5.e-14, "neutral diagnostic")
    check(len(data["rows"])==12 and len(misses)==2 and
          all(d==60 for _,d,_ in misses), "archived strict containment count")
    print("Neutral, strictly contained 10/12. Misses in Eh", misses)
    block = row("fifth-beta",80)["decisions"][0]
    check(block["fifth_centered_relative_upper"] < .1 < block["centered_relative_lower"],
          "fifth-degree separation")
    file = read("centered-beta")
    raw = file["materialized"]
    dec = row("centered-beta",80)["budgets"][0]
    check(file["input_sha256"]==saved_input_digest("fifth-beta"), "moment input hash")
    check(dec["two_cycles_MB"] <= dec["cap_MB"] < dec["required_MB_lower"],"centered storage")
    check(raw["relative_upper_after_rounding"] < .1 and raw["retained_bytes"] == 8*3880**2,
          "saved product")
    print("Centered beta, 80 A", dec["required_MB_lower"],"MB lower",
          raw["retained_bytes"]/1.e6,"MB product",raw["relative_upper_after_rounding"])
    small = read("centered-water")["materialized"]
    check(.1 < small["direct_relative_F"] < small["relative_upper_after_rounding"],
          "water negative control")
    active = read("active88")
    small_basis = read("active22")
    for name in ("sign88","slim88"):
        m, v = read(name), read(name+"-probes")
        check(m["large_sha256"]==saved_input_digest("active88")
              and m["small_sha256"]==saved_input_digest("active22")
              and v["report_sha256"]==saved_input_digest(name), "local inputs")
        err = m["saved_delta_error_Eh"]+active["final_loss_F_Eh"]
        check(math.isclose(err/active["active_centered_F_Eh"],m["final_local_relative_range"][1])
              and m["crosscheck_difference_Eh"] <= active["final_loss_F_Eh"]
              +small_basis["final_loss_F_Eh"]+1.e-12, "correction loss")
        check(m["total_bytes"]==raw["retained_bytes"]+8*3880*88+16*m["rank"]*3916,
              "retained arrays")
        direct = active["illustrative_probes"]
        def flat(x):
            return [v for row in x for v in row]
        triples = list(zip(flat(direct["direct_cm_inverse"]),flat(direct["rank_one_cm_inverse"]),
                           flat(v["corrected_cm_inverse"])))
        test = [z for z in triples if abs(z[0])>v["threshold_cm_inverse"]]
        check(len(triples)==81 and len(test)==80 and sum(a*b<=0 for a,b,c in test)==3
              and all(a*c>0 for a,b,c in test), "probe signs")
        check(math.isclose(max(abs(a-c) for a,b,c in triples),v["max_abs_cm_inverse"]),
              "checked scalar differences")
        print(name,"rank",m["rank"],"MB",m["total_bytes"]/1.e6,
              "local relative limit",m["final_local_relative_range"][1],
              "max inverse cm",v["max_abs_cm_inverse"],"sign errors 3 -> 0 of 80")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parent/"observations")
    run(p.parse_args().root)
