"""Three-round extension to two fixed conformers and an S66 pi stack."""

import sys
import bench

if __name__ == "__main__":
    original = bench.environment
    bench.environment = lambda *a: original(*a, "wide.py")
    bench.PANELS["wide"] = [
        "native",
        "delta",
        "grid+pull",
        "delta+pull",
        "ciah+pull",
        "response+joint",
    ]
    for key in sys.argv[1:]:
        bench.run(key, "wide", 3)
