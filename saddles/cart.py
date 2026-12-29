"""Build the unreduced reference stencil from separately initialized tight SCF runs."""

import sys, time
import numpy as np
from system_d3 import OUT, meta, read, save, molecule, available, prepare, execute


def cart(tag, h=0.003):
    tic = time.perf_counter()
    centre = read(f"centres/{tag}.json")
    d = centre["model"]
    ident = tag if h == 0.003 else f"{tag}-h{h:g}"
    dest = f"cart/{ident}.json"
    provenance = meta("cart.py")
    assert h > 0 and centre["meta"] == meta()
    if (OUT / dest).exists():
        assert read(dest)["meta"] == provenance
        return
    x = np.array(centre["xyz"])
    u = centre["solution"]
    res = dict(
        meta=provenance,
        tag=tag,
        symbols=d["symbols"],
        mass=d["mass"],
        xyz=x,
        gradient=u["G"],
        step=h,
        energy=u["energy"],
        plus=[],
        minus=[],
        energy_plus=[],
        energy_minus=[],
        log=[],
    )
    for j, b in enumerate(np.eye(x.size)):
        for sign, side in [(1, "plus"), (-1, "minus")]:
            name = f"columns/{ident}/{j}_{side}.json"
            if not (OUT / name).exists():
                available()
                start = time.perf_counter()
                mol = molecule(d, x + sign * h * b.reshape(x.shape))
                val = execute(mol, d["xc"], d["level"], "ref")
                item = dict(
                    meta=provenance,
                    xyz=x,
                    tag=tag,
                    j=j,
                    side=side,
                    step=h,
                    energy=val["E"],
                    gradient=val["G"],
                    residual=val["grad"],
                    gap=val["gap"],
                    s=time.perf_counter() - start,
                )
                save(name, item)
            item = read(name)
            assert (
                item["meta"] == provenance
                and np.array_equal(item["xyz"], x)
                and (item["tag"], item["j"], item["side"], item["step"])
                == (tag, j, side, h)
            )
            res[side].append(item["gradient"])
            res["energy_" + side].append(item["energy"])
            res["log"].append(
                {k: item[k] for k in ["j", "side", "residual", "gap", "s"]}
            )
        print(ident, j + 1, x.size, round(time.perf_counter() - tic, 1), flush=True)
    res["s_sum"] = sum(v["s"] for v in res["log"])
    save(dest, res)


if __name__ == "__main__":
    prepare()
    for arg in sys.argv[1:]:
        if "@" in arg:
            t, s = arg.split("@")
            cart(t, float(s))
        else:
            cart(arg)
