"""Serial trajectory experiment. References are generated later in another process."""

import os, sys, json, gc, hashlib
import psutil
import numpy as np
from common import OUT, THREADS, write, environment, meta, sha, usage
from move import METHODS, STOP, initial, optimize
from bench import warm, guard, clock, schedule
from build import binary
from routes import execute


def name_of(point):
    return hashlib.sha256(np.asarray(point, dtype="<f8").tobytes()).hexdigest()


def metadata(key, cpu):
    desc = dict(
        **meta(key),
        **environment("move.py", "move_trial.py", "routes.py", "linear.py", "bench.py"),
        cpu=cpu,
        library=sha(binary()),
        methods=METHODS,
        stop=STOP,
        x0=initial(key)[3].tolist(),
        repeats=3,
    )
    return json.loads(json.dumps(desc))


def stored(folder, name, h):
    if (folder / name).exists():
        data = json.loads((folder / name).read_bytes())
        if data["header"] != h:
            raise ValueError("Settings or code changed")
        return data["result"]


def tests(key, base, cpu, pilot=False):
    h = metadata(key, cpu)
    folder = OUT / base
    folder.mkdir(exist_ok=True, parents=True)
    guard()
    warm()
    # Warm all libraries outside the timer. Every path pays for the same first point.
    for i in range(1 if pilot else h["repeats"]):
        for j, tag in enumerate(schedule(list(METHODS), i)):
            name = f"r{i:02d}-{j:02d}.json"
            v = stored(folder, name, h)
            if v is not None:
                if v["method"] != tag:
                    raise ArithmeticError(name)
                continue
            before = guard()
            stamp = clock()
            gc.collect()
            v = optimize(key, tag)
            for t in v["records"]:
                t["key"] = name_of(t["point"])
            write(
                base + "/" + name,
                dict(
                    header=h,
                    result=v,
                    round=i,
                    index=j,
                    before=before,
                    when=stamp,
                    after=usage(),
                ),
            )
            print(
                key,
                i,
                j,
                tag,
                v.get("success"),
                v.get("nfev"),
                v.get("nit"),
                v["wall"],
                [a["fine_calls"] for a in v["records"]],
                v.get("message"),
                flush=True,
            )
            if "stack" in v:
                print(v["stack"], flush=True)
                if pilot:
                    raise RuntimeError(tag)


def refs(key, base, cpu):
    h = metadata(key, cpu)
    folder = OUT / base
    dst = folder / "refs"
    dst.mkdir(exist_ok=True)
    inputs = {}
    for f in sorted(folder.glob("r*-*.json")):
        z = stored(folder, f.name, h)
        for rec in z["records"]:
            assert name_of(rec["point"]) == rec["key"]
            inputs[rec["key"]] = rec["point"]
    assert inputs
    print(key, "New reference count", len(inputs), flush=True)
    mol, xc, level, _ = initial(key)
    for i, (sig, xyz) in enumerate(inputs.items()):
        name = sig + ".json"
        if stored(dst, name, h) is not None:
            continue
        before = guard()
        try:
            v = execute(
                mol.set_geom_(np.array(xyz), unit="Bohr", inplace=False),
                xc,
                level,
                "ref",
            )
            v.update(status="complete")
        except Exception as exc:
            v = dict(status="error", error=repr(exc))
        write(
            base + "/refs/" + name, dict(header=h, result=v, point=xyz, before=before)
        )
        if i % 5 == 0 or v["status"] != "complete":
            print(key, i, sig[:7], v.get("grad"), v.get("error"), flush=True)


if __name__ == "__main__":
    if not __debug__ or THREADS != 1:
        raise RuntimeError("Enable checks, one CPU")
    cpu = int(os.environ.get("SK_CORE", "-1"))
    p = psutil.Process()
    if cpu >= 0:
        p.cpu_affinity([cpu])
        assert p.cpu_affinity() == [cpu]
    action = sys.argv[1]
    if action not in ("pilot", "run", "refs"):
        raise ValueError(action)
    for key in sys.argv[2:]:
        subdir = ("move-pilot/" if action == "pilot" else "move/") + key
        if action == "refs":
            refs(key, subdir, cpu)
        else:
            tests(key, subdir, cpu, action == "pilot")
