"""Generate the static benchmark selector from versioned JSON using the standard library."""
import json
import math
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
NAMES = {
    "caffeine": ("Caffeine", "咖啡因"),
    "estradiol": ("Estradiol", "雌二醇"),
    "strychnine": ("Strychnine", "士的宁"),
    "tetrodotoxin": ("Tetrodotoxin", "河豚毒素"),
    "toluene": ("Toluene", "甲苯"),
    "naphthalene": ("Naphthalene", "萘"),
    "aspirin": ("Aspirin", "阿司匹林"),
    "anthracene": ("Anthracene", "蒽"),
    "iodobenzene": ("Iodobenzene", "碘苯"),
    "p-nitroaniline": ("p-Nitroaniline", "对硝基苯胺"),
    "salicylaldehyde-in": ("Salicylaldehyde, OH in", "水杨醛 · 羟基向内"),
    "salicylaldehyde-out": ("Salicylaldehyde, OH out", "水杨醛 · 羟基向外"),
    "betaine": ("Betaine", "甜菜碱内盐"),
    "sodium-acetate": ("Sodium acetate", "乙酸钠离子对"),
    "s66-17": ("Uracil H-bond", "尿嘧啶氢键"),
    "s66-24": ("Benzene stack", "苯堆积"),
    "s66-26": ("Uracil stack", "尿嘧啶堆积"),
}
BASIS = {"6-31g*": "6-31G(d)", "6-31+g*": "6-31+G(d)", "cc-pvdz": "cc-pVDZ"}
CASES = [
    "core-4", "large-1", "large-2", "large-3", "core-3", "core-5", "core-2", "core-1",
    "eri-1", "eri-2", "basis-1", "basis-2", "basis-3", "basis-4",
    "contacts-1", "contacts-2", "contacts-3", "contacts-4", "s66-1", "s66-2", "s66-3",
    "functionals-1", "functionals-4", "functionals-2", "functionals-3", "m06grid-1", "m06more-1",
]


def compact(key):
    raw = json.loads((ROOT / "results" / (key + ".json")).read_text(encoding="utf8"))
    opts, case = raw["settings"], raw["case"]
    summary, runs = case["summary"], case["runs"]
    times = {}
    for method in ("native", "grid", "delta"):
        if method not in summary and method == "grid":
            continue
        trials = [r for r in runs if r["method"] == method]
        duration = median(r["wall_s"] for r in trials)
        if len(trials) != opts["repeat"] or not math.isclose(duration, summary[method]["median_s"]):
            raise ValueError("inconsistent wall time " + key)
        times[method] = duration
    error = max(abs(r["dE_Eh"]) for r in runs if r["method"] == "delta")
    if error != summary["delta"]["max_abs_dE_Eh"] or any(r["grad"] > opts["grad"] for r in runs):
        raise ValueError("inconsistent precision " + key)
    backend = {r.get("fine_backend", case["target"]) for r in runs}
    if len(backend) != 1:
        raise ValueError("multiple backends for " + key)
    return dict(
        id=key,
        name=NAMES[case["name"]],
        basis=BASIS.get(case["basis"], case["basis"].upper().replace("DEF2-", "def2-")),
        xc=case["xc"],
        backend=backend.pop(),
        aos=case["nao"],
        level=opts["level"],
        repeat=opts["repeat"],
        cap=opts["cap_mb"],
        cache=max((r.get("cache_MB") or 0.0 for r in runs if r["method"] == "delta"), default=0.0),
        fallback=summary["delta"]["fallback"],
        error=error,
        times=times,
    )


if __name__ == "__main__":
    records = [compact(k) for k in CASES]
    payload = json.dumps(records, ensure_ascii=False, allow_nan=False, indent=2)
    (ROOT / "docs" / "cases.js").write_bytes(("const measured = " + payload + ";\n").encode())
    print(len(records), "ground-state comparisons")
