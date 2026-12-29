"""Interleaved full BFGS runs for M2 and a separate accuracy pass.
python -B carry_trial.py run water form-b3 ammonia
python -B carry_trial.py refs water form-b3 ammonia
"""

import sys, os, json, gc, time
import psutil
import numpy as np
from common import THREADS, OUT, write, usage, sha, environment, text_hash
from move_trial import name_of, stored
from carry import METHODS, prepare, optimize, LIMIT, STOP
from routes import execute
from bench import clock, warm, guard, schedule
from build import binary


def meta(key, cpu):
    m, xc, level, x = prepare(key)
    geo = "\n".join(
        f"{m.atom_symbol(i)} " + " ".join(f"{c:.16e}" for c in a)
        for i, a in enumerate(x)
    )
    entry = dict(
        **environment(
            "move.py",
            "move_trial.py",
            "routes.py",
            "linear.py",
            "bench.py",
            "carry.py",
            "carry_trial.py",
            "gtrial.py",
        ),
        system=key,
        xc=xc,
        basis=m.basis,
        level=level,
        x0=x.tolist(),
        geometry_bohr=geo,
        xyz_hash=text_hash(geo),
        cpu=cpu,
        methods=list(METHODS),
        library=sha(binary()),
        stop=STOP,
        limit=LIMIT,
        repeats=3,
    )
    return json.loads(json.dumps(entry))


def rows_for(key, cpu, refs=False):
    base = "carry/" + key
    folder = OUT / base
    folder.mkdir(exist_ok=True, parents=True)
    header = meta(key, cpu)
    if not refs:
        warm()
    selected = {}
    for i in range(header["repeats"]):
        for j, tag in enumerate(schedule(list(METHODS), i)):
            name = f"r{i:02d}-{j:02d}.json"
            v = stored(folder, name, header)
            if v is None:
                if refs:
                    raise FileNotFoundError(name)
                before = sample_guard()
                gc.collect()
                when = clock()
                v = optimize(key, tag)
                for r in v["records"]:
                    r["key"] = name_of(r["point"])
                write(
                    base + "/" + name,
                    dict(
                        header=header,
                        round=i,
                        index=j,
                        result=v,
                        before=before,
                        after=usage(),
                        when=when,
                    ),
                )
                print(
                    key,
                    i,
                    j,
                    tag,
                    v["success"],
                    round(v["wall"], 4),
                    [a["fine_calls"] for a in v["records"]],
                    [a["fallback"] for a in v["records"] if a["fallback"]],
                    flush=True,
                )
                if v.get("stack"):
                    print(v["stack"], flush=True)
            if v["method"] != tag:
                raise ValueError(tag)
            if refs:
                for r in v["records"]:
                    assert r["key"] == name_of(r["point"])
                    selected[r["key"]] = r["point"]
    if not refs:
        return
    mol, xc, level, _ = prepare(key)
    dst = folder / "refs"
    dst.mkdir(exist_ok=True)
    nnew = 0
    for sig, xy in selected.items():
        name = sig + ".json"
        if stored(dst, name, header) is not None:
            continue
        before = sample_guard()
        previous = OUT / "move" / key / "refs" / name
        old = None
        if previous.is_file():
            row = json.loads(previous.read_bytes())
            h = row["header"]
            agree = [
                "system",
                "xc",
                "basis",
                "level",
                "pyscf",
                "numpy",
                "libxc",
                "threads",
                "v1_solver",
            ]
            if not all(header[k] == h[k] for k in agree) or row["point"] != xy:
                raise ValueError(sig)
            if not all(header["source"][k] == v for k, v in h["source"].items()):
                raise ValueError(h["source"])
            old = sha(previous)
            ref = row["result"]
        else:
            nnew += 1
            try:
                ref = execute(
                    mol.set_geom_(np.array(xy), unit="Bohr", inplace=False),
                    xc,
                    level,
                    "ref",
                )
                ref.update(status="complete")
            except Exception as ex:
                ref = dict(status="error", error=repr(ex))
        write(
            base + "/refs/" + name,
            dict(header=header, result=ref, point=xy, before=before, m_hash=old),
        )
        if ref["status"] != "complete":
            print(key, sig, ref["error"], flush=True)
    print(key, len(selected), "reference coordinates,", nnew, "new", flush=True)


guard_at = 0.0


def sample_guard():
    global guard_at
    if time.perf_counter() - guard_at > 15:
        v = guard()
        guard_at = time.perf_counter()
    else:
        v = usage()
        if v["free_MiB"] < 4000:
            raise MemoryError("RAM")
    return v


if __name__ == "__main__":
    if not __debug__ or THREADS != 1:
        raise ValueError("One thread, with checks")
    cpu = int(os.environ.get("SK_CORE", "-1"))
    if cpu >= 0:
        proc = psutil.Process()
        proc.cpu_affinity([cpu])
        assert proc.cpu_affinity() == [cpu]
    mode = sys.argv[1]
    if mode not in ("run", "refs"):
        raise ValueError(mode)
    guard()
    for key in sys.argv[2:]:
        rows_for(key, cpu, mode == "refs")
