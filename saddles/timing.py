"""Single-worker benchmark for a frequency calculation starting at a given geometry."""

import gc, sys, time
import numpy as np
from system_d3 import prepare, available, read, save, OUT, meta, execute
from frame_ops import layout, measure, stencil, sym
from cycles import step
from common import setup

PANELS = {
    "pilot": [
        "native",
        "fresh",
        "shared",
        "mirror",
        "fresh-mirror",
        "fresh:forward",
        "shared:forward",
        "analytic",
    ],
    "main": [
        "fresh",
        "shared",
        "mirror",
        "fresh-mirror",
        "fresh:forward",
        "shared:forward",
        "analytic",
    ],
    "axis": ["fresh", "mirror", "shared:forward", "analytic"],
    "short": ["mirror", "shared:forward", "analytic"],
    "tiny": ["fresh:tiny", "shared:tiny"],
    "native": ["native"],
}


def schedule(tags, r):
    j = (r // 2 * max(1, len(tags) // 3)) % len(tags)
    z = tags[j:] + tags[:j]
    return z[::-1] if r % 2 else z


def grade(result, c, full):
    L = layout(c["model"], c["xyz"])
    H0 = sym(stencil(full))
    compared = measure(np.asarray(result["Hhat"]), H0, L, c["model"]["mass"])
    accepted = (
        compared["negative"] == 1
        and compared["max_cm1"] <= 2
        and compared["overlap"] > 0.99
    )
    accepted = accepted and bool(
        np.max(abs(np.array(result["centre"]["gradient"]))) <= 1e-5
    )
    return dict(passed=bool(accepted), **compared)


def run(tag, panel, n):
    c = read(f"centres/{tag}.json")
    d = c["model"]
    x = np.asarray(c["xyz"])
    targets = PANELS[panel]
    full = read(f"cart/{tag}.json")
    ver = meta("frame_ops.py", "cycles.py", "timing.py")
    inputs = dict(tag=tag, panel=panel, methods=targets, meta=ver, xyz=c["xyz"])
    for r in range(n):
        for i, label in enumerate(schedule(targets, r)):
            f = f"timing/{tag}/{panel}/{r:02d}-{i:02d}.json"
            if (OUT / f).exists():
                item = read(f)
                assert item["inputs"] == inputs and item["route"] == label
                continue
            available()
            gc.collect()
            t = time.perf_counter()
            item = dict(inputs=inputs, round=r, index=i, route=label)
            try:
                row = step(d, x, label)
                obs = grade(row, c, full)
                item.update(run=row, comparison=obs, status="ok")
                print(
                    tag,
                    panel,
                    r,
                    label,
                    round(row["wall"], 3),
                    round(row["cpu"], 3),
                    row["fine_calls"],
                    row["fallbacks"],
                    round(obs["max_cm1"], 6),
                    obs["passed"],
                    flush=True,
                )
            except (
                ArithmeticError,
                RuntimeError,
                ValueError,
                MemoryError,
                AssertionError,
            ) as ex:
                item.update(
                    status="failure",
                    error=f"{type(ex).__name__} {ex}"[:300],
                    wall=time.perf_counter() - t,
                )
                print("failed", tag, r, label, item["error"], flush=True)
                if isinstance(ex, MemoryError):
                    raise
            save(f, item)


if __name__ == "__main__":
    prepare()
    execute(*setup("n2"), "response+joint")
    for arg in sys.argv[1:]:
        name, panel, n = arg.split("/")
        run(name, panel, int(n))
