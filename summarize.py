"""Render measured values from benchmark JSON without importing PySCF."""

import argparse
import json
import math
from pathlib import Path
from statistics import median


def f(x, fmt=".3f"):
    return format(x, fmt) if x is not None else "—"


def table(title, header, rows):
    if rows:
        print("\n## " + title + "\n")
        print("| " + " | ".join(header) + " |")
        print("|" + "|".join(["---"] + ["---:"] * (len(header) - 1)) + "|")
        for row in rows:
            if len(row) != len(header):
                raise ValueError("bad table width")
            print("| " + " | ".join(map(str, row)) + " |")


def conformer_differences(contacts):
    """Salicylaldehyde out minus in. Dipole changes use vector magnitudes."""
    if set(contacts) != {"in", "out"}:
        return []
    p0, a, sa = contacts["in"]
    p1, b, sb = contacts["out"]
    for key in ("basis", "xc", "target", "electrons", "atoms", "methods", "ecp"):
        if a[key] != b[key]:
            raise ValueError("mismatched conformers")
    if any(sa[k] != sb[k] for k in ("level", "grad", "cheap", "repeat", "tail", "steps")):
        raise ValueError("mismatched conformer settings")

    def read(case, method, index):
        return next(r for r in case["runs"] if r["method"] == method and r["run"] == index)

    output = []
    ref = {}
    for method in ("native", *(m for m in a["methods"] if m != "native")):
        energy, dipole, errors, mu_errors = [], [], [], []
        for i in range(sa["repeat"]):
            u, v = read(a, method, i), read(b, method, i)
            if u.get("auxbasis") != v.get("auxbasis"):
                raise ValueError("inconsistent auxiliary bases")
            de = (v["energy"] - u["energy"]) * 627.5094730451958
            dmu = math.hypot(*v["dipole_D"]) - math.hypot(*u["dipole_D"])
            if method == "native":
                ref[i] = (de, dmu)
            energy.append(de)
            dipole.append(dmu)
            errors.append(abs(de - ref[i][0]))
            mu_errors.append(abs(dmu - ref[i][1]))
        output.append(
            [
                f"[out](results/{p1}) − [in](results/{p0})",
                method,
                f(median(energy), ".8f"),
                f(max(errors), ".3e"),
                f(median(dipole), ".6f"),
                f(max(mu_errors), ".3e"),
            ]
        )
    return output


def make(folder):
    ground, charge, exchange, projected, tda, audit, interaction = [], [], [], [], [], [], []
    global_rows, cp, storage, states = [], [], [], []
    frozen, direct, parity = [], [], []
    contacts = {}
    print("# Local measurements\n")
    print(
        "Source files are linked in the first column of each table. Times are in seconds. "
        "The ground-state ratios divide the native median by the trial median. "
        "Each row is one geometry with the stated repeated runs. "
        "Read the [benchmark protocol](BENCHMARKS.md) before comparing rows."
    )
    for path in sorted(folder.glob("*.json")):
        obj = json.loads(path.read_text(encoding="utf-8"))

        def link(text, name=path.name):
            return f"[{text}](results/{name})"

        if "case" in obj:
            c = obj["case"]
            s = obj["settings"]
            ms = c["methods"]
            if s["suite"] == "contacts" and c["name"] in (
                "salicylaldehyde-in",
                "salicylaldehyde-out",
            ):
                contacts[c["name"].rsplit("-", 1)[1]] = (path.name, c, s)
            for key in ms:
                rows = [r for r in c["runs"] if r["method"] == key]
                if len(rows) != s["repeat"]:
                    raise ValueError("missing runs")
                if not math.isclose(
                    median(r["wall_s"] for r in rows), c["summary"][key]["median_s"], rel_tol=1e-12
                ):
                    raise ValueError("inconsistent summary")
                if any(
                    r["grad"] > s["grad"] or r["gap"] <= 0 or not math.isfinite(r["energy"])
                    for r in rows
                ):
                    raise ValueError("failed native acceptance")
            for method in ["delta", "witness"]:
                if method not in ms:
                    continue
                base = c["summary"]["native"]
                a = c["summary"][method]
                grid = c["summary"].get("grid", {}).get("median_s")
                name = c["name"] + (" • trace" if method == "witness" else "")
                if s["suite"].startswith("m06"):
                    name += f" • grid {s['cheap']}, {s['steps']} steps"
                ground.append(
                    [
                        link(name),
                        c["xc"],
                        c["basis"].replace("*", "(d)"),
                        c["target"],
                        s["level"],
                        c["nao"],
                        s["repeat"],
                        f(base["median_s"]),
                        f(grid),
                        f(a["median_s"]),
                        f(a["speedup_native"], ".2f"),
                        f(a["vs_grid"], ".2f"),
                        f(a["max_abs_dE_Eh"], ".2e"),
                        f(a["max_grad"], ".2e"),
                        a["fallback"],
                        a["disabled"],
                    ]
                )
                rr = [r for r in c["runs"] if r["method"] == method]
                frozen.append(
                    [
                        link(name),
                        c["xc"],
                        c["basis"].replace("*", "(d)"),
                        c["target"],
                        f(min(r["gap"] for r in rr), ".4f"),
                        f(max(r["grad"] / (math.sqrt(2) * r["gap"]) for r in rr), ".2e"),
                        f(max(r["grad"] ** 2 / (2 * r["gap"]) for r in rr), ".2e"),
                    ]
                )
                maxdq = max(
                    (r["max_abs_lowdin_e"] for r in rr if "max_abs_lowdin_e" in r), default=None
                )
                charge.append(
                    [
                        link(name),
                        c["xc"],
                        c["basis"].replace("*", "(d)"),
                        c["target"],
                        f(a["max_abs_dP_F"], ".2e"),
                        f(a["max_dipole_D"], ".2e"),
                        f(maxdq, ".2e"),
                        f(rr[0].get("cache_MB"), ".1f"),
                        f(rr[0].get("lr_cache_MB"), ".1f"),
                    ]
                )
        elif "checks" in obj:
            t = obj["checks"]
            if "frozen_bounds" in t:
                direct.append(
                    [
                        link(path.stem),
                        f(t["frozen_change_F"], ".2e"),
                        f(t["frozen_bounds"]["projector_F"], ".2e"),
                        f(t["frozen_drop_Eh"], ".2e"),
                        f(t["frozen_bounds"]["linear_drop_Eh"], ".2e"),
                    ]
                )
            audit.append(
                [
                    link(path.stem),
                    f(t["energy_closure_Eh"], ".2e"),
                    f(t["rechecked_grad"], ".2e"),
                    f(t["trace_error"], ".2e"),
                    f(t.get("delta_tight_Eh"), ".2e"),
                    f(t.get("delta_P_F"), ".2e"),
                    f(t.get("relative_weighted_K_F"), ".2e"),
                    f(t.get("delta_dipole_D"), ".2e"),
                ]
            )
        elif "cp_kcal_mol" in obj:
            cp.append(
                [
                    link(obj["name"]),
                    obj["basis"],
                    f(obj["uncorrected_kcal_mol"]["delta"], ".5f"),
                    f(obj["shift_kcal_mol"]["delta"], ".5f"),
                    f(obj["cp_kcal_mol"]["native"], ".5f"),
                    f(obj["cp_kcal_mol"]["delta"], ".5f"),
                    f(obj["algorithm_delta_kcal_mol"], ".2e"),
                    f(obj.get("cp_d3_kcal_mol", {}).get("delta"), ".5f"),
                ]
            )
        elif "interaction_kcal_mol" in obj:
            interaction.append(
                [
                    link(obj["name"]),
                    obj["basis"],
                    f(obj["interaction_kcal_mol"]["native"], ".6f"),
                    f(obj["interaction_kcal_mol"]["delta"], ".6f"),
                    f(obj["algorithm_delta_kcal_mol"], ".3e"),
                    f(obj.get("d3_correction_kcal_mol"), ".4f"),
                    f(obj.get("corrected_kcal_mol", {}).get("delta"), ".4f"),
                ]
            )
        elif "path" in obj and "summary" in obj:
            s = obj["summary"]
            for k, a in s.items():
                label = obj["name"] + (
                    " • ε=" + str(obj.get("screen_error", 0.10)) if "collective" in s else ""
                )
                if obj.get("fixed_tail"):
                    label += " fixed"
                if k in ("one_trace", "collective"):
                    rec = next(x for x in obj["runs"] if x["method"] == k)
                    global_rows.append(
                        [
                            link(label),
                            k,
                            rec["rank"],
                            f(rec["max_score"], ".3f"),
                            f(rec["tail_multiplier"], ".3f"),
                            f(s["delta"]["median_s"] / a["median_s"], ".3f"),
                            f(a["max_rel_K_F"], ".2e"),
                            f(a["max_abs_dEx_Eh"], ".2e"),
                        ]
                    )
                exchange.append(
                    [
                        link(label),
                        k,
                        obj["repeat"],
                        f(a["median_s"]),
                        f(a["setup_s"]),
                        f(a["vs_native"], ".2f"),
                        f(a["changing_vs_native"], ".2f"),
                        f(a["max_rel_K_F"], ".2e"),
                        f(a["max_abs_dEx_Eh"], ".2e"),
                        f(a["max_fine_abs_K_F"], ".2e"),
                    ]
                )
            if "witness" in s:
                row = next(x for x in obj["runs"] if x["method"] == "witness")
                projected.append(
                    [
                        link(label),
                        len(row["selected"]),
                        row["rank"],
                        f(row["max_score"], ".2f"),
                        f(row["tail_multiplier"], ".2f"),
                        f(s["delta"]["median_s"] / s["witness"]["median_s"], ".3f"),
                        f(s["all_traces"]["median_s"] / s["witness"]["median_s"], ".3f"),
                    ]
                )
        elif "nstates" in obj:
            for k, a in obj["summary"].items():
                r = next(x for x in obj["rows"] if x["mode"] == k)
                if "parity" in r:
                    chars = r["parity"]
                    for i, lbl in enumerate(chars["C2h"]):
                        parity.append(
                            [
                                link(obj["name"]),
                                k,
                                i + 1,
                                f(r["eV"][i], ".7f"),
                                f(r["oscillator"][i], ".2e"),
                                f(chars["inversion"][i], ".5f"),
                                f(chars["mirror_xy"][i], ".5f"),
                                lbl,
                            ]
                        )
                if k != "native":
                    storage.append(
                        [
                            link(obj["name"]),
                            k,
                            f(r["budget_floor"], ".2f"),
                            f(r["gamma"], ".4f"),
                            f(r["residual_K_F"] / r["K_F"], ".4f"),
                            r["storage_dtype"],
                            f(r["dense_K_MB"], ".3f"),
                            f(r["storage_error_F"] / r["K_F"], ".2e"),
                            f(r["fp32_envelope_F"] / r["K_F"], ".2e"),
                        ]
                    )
                if k in ("native", "witness"):
                    states.append(
                        [
                            link(obj["name"]),
                            obj["basis"].replace("*", "(d)"),
                            k,
                            ", ".join(f(x, ".8f") for x in r["eV"]),
                            ", ".join(f(x, ".3e") for x in r["oscillator"]),
                        ]
                    )
                if any(
                    max(v["residual_Eh"]) > v["residual_limit"]
                    for v in obj["rows"]
                    if v["mode"] == k
                ):
                    raise ValueError("failed native TDA check")
                tda.append(
                    [
                        link(obj["name"]),
                        obj["xc"],
                        k,
                        obj["repeat"],
                        obj["nstates"],
                        f(a["solve_s"]),
                        f(a["total_s"]),
                        f(a["vs_native_without_extra_check"], ".2f"),
                        f(a["max_abs_error_eV"], ".2e"),
                        f(a["max_abs_error_f"], ".2e"),
                        f(a["min_overlap"], ".8f"),
                        f(a["max_residual_Eh"], ".2e"),
                        f(r.get("storage_error_F"), ".2e"),
                    ]
                )
    table(
        "End-to-end ground states",
        [
            "Geometry",
            "XC",
            "Basis",
            "Target",
            "Grid",
            "AO",
            "Runs",
            "Native",
            "Grid only",
            "Trial",
            "vs native",
            "vs grid",
            "Max abs ΔE (Eh)",
            "Max gradient",
            "Fallback",
            "Disabled",
        ],
        ground,
    )
    table(
        "Salicylaldehyde OH rotation",
        [
            "Difference",
            "Mode",
            "Energy (kcal/mol)",
            "Max abs change vs native (kcal/mol)",
            "Dipole magnitude change (D)",
            "Max abs change vs native (D)",
        ],
        conformer_differences(contacts),
    )
    table(
        "Density and dipole checks",
        [
            "Geometry",
            "XC",
            "Basis",
            "Target",
            "Max ΔP (F)",
            "Max Δμ (D)",
            "Max abs Δq (e)",
            "K cache (MB)",
            "Long-range cache (MB)",
        ],
        charge,
    )
    table(
        "K alone on the same density trajectory",
        [
            "Geometry",
            "Mode",
            "Runs",
            "Total",
            "Setup",
            "vs native",
            "Changing only",
            "Max rel K",
            "Max abs ΔEx (Eh)",
            "Max fine K error (F)",
        ],
        exchange,
    )
    table(
        "Screened channels",
        [
            "Geometry",
            "Atoms kept",
            "Rank",
            "Max floor",
            "Tail multiplier",
            "vs delta",
            "vs all traces",
        ],
        projected,
    )
    table(
        "Single collective trace on the K replay",
        [
            "Geometry",
            "Mode",
            "Rank",
            "Floor",
            "Tail multiplier",
            "vs delta",
            "Max rel K",
            "Max abs ΔEx (Eh)",
        ],
        global_rows,
    )
    table(
        "Fresh native re-evaluations",
        [
            "Source",
            "Closure (Eh)",
            "Gradient",
            "Electron number error",
            "ΔE vs tight (Eh)",
            "ΔP vs tight",
            "Rel weighted K",
            "Δμ vs tight (D)",
        ],
        audit,
    )
    table(
        "One frozen-Fock step, calculated from each recorded gradient and block gap",
        [
            "Geometry",
            "XC",
            "Basis",
            "Target",
            "Min gap (Eh)",
            "Max projector bound (F)",
            "Max linear drop bound (Eh)",
        ],
        frozen,
    )
    if frozen:
        print(
            "\nThese diagnostics concern a fixed matrix. They do not bound the self-consistent total energy error."
        )
    table(
        "Independent diagonalization at the audited density",
        ["Source", "Measured ΔP", "Bound on ΔP", "Linear drop (Eh)", "Bound on drop (Eh)"],
        direct,
    )
    table(
        "S66 interaction energies in kcal/mol, no counterpoise",
        ["Geometry", "Basis", "Native", "Delta", "Algo. difference", "D3(BJ)", "Delta + D3(BJ)"],
        interaction,
    )
    table(
        "Full counterpoise in kcal/mol",
        [
            "Geometry",
            "Basis",
            "Uncorrected",
            "Shift",
            "Native CP",
            "Delta CP",
            "Algo. difference",
            "Delta CP + D3(BJ)",
        ],
        cp,
    )
    table(
        "Singlet TDA excitation energies and length-gauge oscillator strengths",
        ["Geometry", "Basis", "Mode", "Energies in eV", "Oscillator strengths"],
        states,
    )
    table(
        "Parity checks for centered planar TDA geometries",
        ["Geometry", "Mode", "Root", "Energy (eV)", "Oscillator", "Inversion", "Mirror xy", "C2h"],
        parity,
    )
    table(
        "Projected TDA exchange storage",
        [
            "Geometry",
            "Mode",
            "Floor",
            "Cosine",
            "Residual fraction",
            "Dtype",
            "Dense MB",
            "Rel storage error",
            "Rel FP32 envelope",
        ],
        storage,
    )
    table(
        "Singlet TDA on fixed orbitals",
        [
            "Geometry",
            "XC",
            "Mode",
            "Runs",
            "Roots",
            "Solver",
            "Checked",
            "vs native solver",
            "Max abs ΔE (eV)",
            "Max abs Δf",
            "Min overlap",
            "Residual (Eh)",
            "Storage error (F)",
        ],
        tda,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, nargs="?", default=Path("results"))
    make(p.parse_args().folder)
