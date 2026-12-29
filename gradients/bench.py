"""Interleaved end-to-end single-core trials with replayable checkpoints.

Run in one process. Never remove account of rejected steps. References and
out-of-band diagnostics are stored separately and do not select the method.
"""

from __future__ import annotations
from time import perf_counter, process_time
from datetime import datetime, timezone
import os, sys, gc, json
import psutil
from common import (
    OUT,
    THREADS,
    meta,
    environment,
    usage,
    setup,
    rks,
    exact,
    check,
    errors,
    write,
    sha,
)
from routes import execute, TOL, GTOL, ETOL
from terminal import kernels
from build import binary

PANELS = {
    "full": [
        "native",
        "grid",
        "delta",
        "restart+pull",
        "diag+pull",
        "ciah+pull",
        "match+pull",
        "delta+pull",
        "response",
        "response64+joint",
        "response+pull",
        "response+joint",
    ],
    "core": [
        "native",
        "delta",
        "grid+pull",
        "ciah+pull",
        "delta+pull",
        "response+pull",
        "response+joint",
    ],
    "large": ["native", "delta", "grid+pull", "ciah+pull", "response+joint"],
    "extra": ["grid+pull", "delta+pull", "ciah+pull", "response+joint"],
}


def clock():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def guard():
    processes = []
    for proc in psutil.process_iter(["name", "cmdline", "memory_info"]):
        try:
            info = proc.info
            if proc.pid == os.getpid() or not (info["name"] or "").lower().startswith(
                "python"
            ):
                continue
            mem = info["memory_info"]
            if mem and mem.rss > 150 * 2**20:
                processes.append(round(mem.rss / 2**20))
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    use = usage()
    if use["free_MiB"] < 3600:
        raise MemoryError("Not enough RAM. Resume later.")
    use["other_python_MiB"] = sorted(processes)
    return use


def warm():
    kernels()
    for rt in ("grid", "delta", "ciah+pull", "response+joint"):
        execute(*setup("n2"), rt)
    gc.collect()


def schedule(tags, r):
    n = len(tags)
    offset = (r // 2 * max(1, n // 3)) % n
    z = tags[offset:] + tags[:offset]
    if r % 2:
        z = z[::-1]
    return z


def measure(key, rt, ref=None, audit=False):
    before = guard()
    gc.collect()
    mol, xc, level = setup(key)
    when = clock()
    a = process_time()
    b = perf_counter()
    try:
        v = execute(mol, xc, level, rt, keep=audit)
    except Exception as ex:
        return dict(
            route=rt,
            status="error",
            error=f"{type(ex).__name__} {str(ex)[:300]}",
            elapsed_before_failure=perf_counter() - b,
            when=when,
            load=before,
        )
    v["wall"] = perf_counter() - b
    v["process"] = process_time() - a
    v["when"] = when
    v["load"] = before
    v["after"] = usage()
    v["status"] = "complete"
    if audit:
        C, V, F = [v.pop(k) for k in ("C", "V", "F")]
        t = perf_counter()
        mf = rks(mol, xc, level)
        e, f = exact(mf, C, mf.get_hcore())
        residual, gap = check(f, C, V)
        diff = errors(F, f)["max"]
        v["postcheck"] = dict(
            delta_E=abs(v["E"] - e),
            delta_F=diff,
            grad=residual,
            gap=gap,
            s=perf_counter() - t,
            pass_audit=abs(v["E"] - e) <= 1e-8
            and diff <= 1e-9
            and residual <= TOL
            and gap > 0,
        )
    if ref:
        e = abs(v["E"] - ref["E"])
        g = errors(v["G"], ref["G"])
        v.update(
            delta_E=e,
            delta_G=g,
            passed=e <= ETOL
            and g["max"] <= GTOL
            and v["grad"] <= TOL
            and v["gap"] > 0
            and v.get("postcheck", {}).get("pass_audit", True),
        )
    return v


def run(key, kind, count):
    assert THREADS == 1 and count >= 1
    core = int(os.environ.get("SK_CORE", "-1"))
    proc = psutil.Process()
    if core >= 0:
        proc.cpu_affinity([core])
        assert proc.cpu_affinity() == [core]
    tags = PANELS[kind]
    state = guard()
    print("start", clock(), key, kind, core, state, flush=True)
    identifier = kind + "-" + key
    folder = "timed/" + identifier
    (OUT / folder).mkdir(parents=True, exist_ok=True)
    header = dict(
        **meta(key),
        **environment("linear.py", "routes.py", "bench.py"),
        core=core,
        library=sha(binary()),
        labels=tags,
        repeats=count,
        code=kind,
        method="DF",
        tol=TOL,
        etol=ETOL,
        gtol=GTOL,
    )
    canonical = json.loads(json.dumps(header))

    def fetch(f):
        path = OUT / f
        if path.is_file():
            val = json.loads(path.read_bytes())
            if val["header"] != canonical:
                raise ValueError("Settings changed, use new output directory")
            return val["value"]

    def save(f, val):
        write(f, dict(header=header, value=val))

    wam = clock()
    warm()
    target = folder + "/reference.json"
    ref = fetch(target)
    if ref is None:
        ref = measure(key, "ref")
        save(target, ref)
    if ref["status"] != "complete" or ref["grad"] > 3.0e-9 or ref["gap"] <= 0:
        raise ArithmeticError(ref)
    print("reference", clock(), key, round(ref["wall"], 3), ref["grad"], flush=True)
    for r in range(count):
        for i, tag in enumerate(schedule(tags, r)):
            f = folder + f"/r{r:02d}-{i:02d}.json"
            row = fetch(f)
            if row is not None:
                if row["route"] != tag:
                    raise ValueError("order mismatch")
                continue
            row = measure(key, tag, ref, audit=r == 0 and tag.endswith("+joint"))
            row.update(round=r, index=i, warmup_stamp=wam)
            save(f, row)
            if row["status"] == "complete":
                print(
                    r,
                    i,
                    key,
                    tag,
                    round(row["wall"], 4),
                    round(row["process"], 4),
                    "%.2g" % row["delta_E"],
                    "%.3g" % row["delta_G"]["max"],
                    "%.2g" % row["grad"],
                    row["fallback"],
                    bool(row["passed"]),
                    flush=True,
                )
            else:
                print(r, i, key, tag, row["error"], flush=True)


if __name__ == "__main__":
    for group in sys.argv[1:]:
        key, kind, count = group.split("/")
        run(key, kind, int(count))
