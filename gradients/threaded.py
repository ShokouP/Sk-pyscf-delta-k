"""Four-CPU matched extension, independent of the one-CPU bench.run driver."""

from __future__ import annotations
import sys, os, json
import psutil
from common import THREADS, OUT, write, meta, environment, sha
from pyscf import lib
import bench
from build import binary
from routes import TOL, ETOL, GTOL


def run(key, cores):
    proc = psutil.Process()
    assert len(set(cores)) == len(cores) == THREADS == 4 and lib.num_threads() == 4
    proc.cpu_affinity(cores)
    assert sorted(proc.cpu_affinity()) == sorted(cores)
    labels = ["native", "delta", "delta+pull", "ciah+pull", "response+joint"]
    root = "timed/four-" + key
    header = dict(
        **meta(key),
        **environment("linear.py", "routes.py", "bench.py", "threaded.py"),
        core=cores,
        labels=labels,
        repeats=3,
        code="four",
        method="DF",
        etol=ETOL,
        tol=TOL,
        gtol=GTOL,
        library=sha(binary()),
        py_threads=lib.num_threads(),
    )
    canon = json.loads(json.dumps(header))
    for name, n, _ in header["pools"]:
        if n is not None and n != 4:
            raise ArithmeticError((name, n))
    (OUT / root).mkdir(parents=True, exist_ok=True)

    def fetch(name):
        f = OUT / root / name
        if f.is_file():
            v = json.loads(f.read_bytes())
            if v["header"] != canon:
                raise ValueError("Settings or code changed")
            return v["value"]

    def save(name, row):
        write(root + "/" + name, dict(header=header, value=row))

    print(key, header["pools"], cores, bench.guard(), flush=True)
    stamp = bench.clock()
    bench.warm()
    ref = fetch("reference.json")
    if ref is None:
        ref = bench.measure(key, "ref")
        save("reference.json", ref)
    if ref["status"] != "complete" or ref["grad"] > 3e-9 or ref["gap"] <= 0:
        raise ArithmeticError(ref)
    for r in range(3):
        for i, tag in enumerate(bench.schedule(labels, r)):
            name = f"r{r:02d}-{i:02d}.json"
            row = fetch(name)
            if row:
                if row["route"] != tag:
                    raise ValueError(name)
                continue
            row = bench.measure(key, tag, ref, audit=r == 0 and tag.endswith("+joint"))
            row.update(round=r, index=i, warmup_stamp=stamp)
            save(name, row)
            print(
                key,
                r,
                i,
                tag,
                row.get("wall"),
                row.get("process"),
                row.get("passed"),
                row.get("error"),
                flush=True,
            )


if __name__ == "__main__":
    cores = list(map(int, os.environ["SK_CORES"].split(",")))
    for name in sys.argv[1:]:
        run(name, cores)
