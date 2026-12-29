"""Unaccelerated matched-grid test of packed displacements and their signed modes."""

import time, sys
import numpy as np
from system_d3 import OUT, meta, prepare, read, save, molecule, execute, available
from frame_ops import layout, measure, average, solve, sym, stencil


def stats(c, raw, info):
    L = layout(c["model"], c["xyz"])
    D = stencil(raw)
    P = L["P"]
    H0 = sym(D)
    H = P @ H0 @ P
    X = L["X"]
    h = info["step"]
    yp = np.asarray(info["plus"]).reshape(len(X.T), -1).T
    ym = np.asarray(info["minus"]).reshape(len(X.T), -1).T
    g = np.asarray(info["gradient"]).reshape(-1, 1)

    def report(A):
        return measure(A, H0, L, c["model"]["mass"])

    Y = (yp - ym) / (2 * h)
    Hd = solve(Y, L)
    G = L["ops"]
    full = L["full"]
    return dict(
        n=L["n"],
        q=L["q"],
        method=L["name"],
        sv=L["sv"],
        scalars=L["scalars"],
        E=L["E"],
        reference=report(H0),
        fd_half_skew=np.linalg.norm(D - D.T) / 2,
        rigid_leak=np.linalg.norm(H0 - H),
        compatible_defect=np.linalg.norm(H - average(H, G)),
        full_group_defect=np.linalg.norm(H - average(H, full)),
        product_error=np.linalg.norm(P @ (Y - H0 @ X)),
        compatible_fit=np.linalg.norm(P @ Y - Hd @ X),
        compatible_projection=report(average(H, G)),
        full_projection=report(average(H, full)),
        central=report(Hd),
        retained=report(solve(Y, L, retain=True)),
        full=report(solve(Y, L, force_full=True)),
        plus=report(solve((yp - g) / h, L)),
        minus=report(solve((g - ym) / h, L)),
    )


def packed(tag, h=0.003):
    ident = tag if h == 0.003 else f"{tag}-h{h:g}"
    name = f"probes/{ident}.json"
    provenance = meta("frame_ops.py", "probe.py")
    c = read(f"centres/{tag}.json")
    d = c["model"]
    x = np.array(c["xyz"])
    t = time.perf_counter()
    L = layout(d, x)
    print(ident, "probes", L["q"], "frame", np.round(L["sv"], 3), flush=True)
    if (OUT / name).exists():
        info = read(name)
        assert info["meta"] == provenance
    else:
        u = c["solution"]
        info = dict(
            meta=provenance,
            tag=tag,
            step=h,
            gradient=u["G"],
            energy=u["energy"],
            X=L["X"],
            plus=[],
            minus=[],
            log=[],
        )
        for j, b in enumerate(L["X"].T):
            for side, sign in [("plus", 1), ("minus", -1)]:
                available()
                start = time.perf_counter()
                v = execute(
                    molecule(d, x + h * sign * b.reshape(x.shape)),
                    d["xc"],
                    d["level"],
                    "ref",
                )
                info[side].append(v["G"])
                info["log"].append(
                    dict(
                        j=j,
                        side=side,
                        energy=v["E"],
                        residual=v["grad"],
                        gap=v["gap"],
                        s=time.perf_counter() - start,
                    )
                )
        info["s_sum"] = time.perf_counter() - t
        obs = stats(c, read(f"cart/{tag}.json"), info)
        info["analysis"] = obs
        save(name, info)
    v = info["analysis"]
    print(
        ident,
        "max cm-1",
        *[
            k + "=" + str(round(v[k]["max_cm1"], 6))
            for k in ("central", "full", "plus", "minus")
        ],
        "defect",
        v["compatible_defect"],
        v["full_group_defect"],
        flush=True,
    )


if __name__ == "__main__":
    prepare()
    for arg in sys.argv[1:]:
        t, *step = arg.split("@")
        packed(t, *(float(s) for s in step))
