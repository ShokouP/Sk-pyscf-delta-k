"""Test saved compressed factors against direct local couplings from carbon.py."""
import argparse
import json
from pathlib import Path

import numpy as np
from pyscf import gto, lib
from pyscf.data import nist
from threadpoolctl import threadpool_limits

from carbon import chain, probes, select
from centered_storage import sha
from deltak.local import center, corrected_coupling, restrict


def check(a):
    if a.out.exists():
        raise FileExistsError("use a fresh output path")
    original = json.loads(a.direct.read_text(encoding="utf8"))
    new = json.loads(a.report.read_text(encoding="utf8"))
    probe = original["illustrative_probes"]
    if (sha(a.direct) != new["large_sha256"] or sha(a.pair) != new["pair_sha256"]
            or sha(a.local) != new["file_sha256"] or sha(a.xyz) != original["xyz_sha256"]):
        raise ValueError("wrong data or line endings")
    pair = np.load(a.pair, mmap_mode="r", allow_pickle=False)
    with np.load(a.local, allow_pickle=False) as f:
        w, factors = f["frame"], f["delta"]
    mat = gto.M(atom="\n".join(a.xyz.read_text(encoding="utf-8-sig").splitlines()[2:]),
                basis="cc-pvqz",verbose=0)
    order = chain(mat)
    radial = original["radial_zero_based"]
    _,_,_, frame, sm = select(mat, order, radial)
    np.testing.assert_allclose(w, frame, rtol=0., atol=1.e-9)
    m = len(sm)
    x, y = restrict(pair,w)
    baseline = center(np.outer(x,y),m)
    after = baseline+center(factors[0].T@factors[1],m)
    result = probes(sm, radial, baseline, baseline, after)
    calc = np.asarray(result["protected_cm_inverse"])
    ref = np.asarray(probe["direct_cm_inverse"])
    before = np.asarray(probe["rank_one_cm_inverse"])
    np.testing.assert_allclose(before, result["direct_cm_inverse"], atol=1.e-10,rtol=1.e-10)
    # Check a single scalar through the public full-basis API as well.
    # Use orbital 9 -> 14 on both copies with a shared phase convention.
    _, _, _, narrow, _ = select(mat, order, [2])
    k = np.arange(1,23)
    mo = narrow @ (np.sqrt(2./23)*np.sin(np.pi*np.outer(k,[9,14])/23))
    tr = np.outer(mo[:,0],mo[:,1])
    tr = (tr+tr.T)*.5
    scalar = corrected_coupling(pair,w,factors,tr,tr)*nist.HARTREE2WAVENUMBER
    np.testing.assert_allclose(scalar,calc[2,2],rtol=0.,atol=1.e-9)
    limit = probe["threshold_cm_inverse"]
    mask = abs(ref) > limit
    upper = new["product_transition_abs_upper_Eh"]*nist.HARTREE2WAVENUMBER
    err = float(abs(calc-ref).max())
    if err > upper+1.e-10:
        raise ArithmeticError("probe error above the Frobenius estimate")
    out = dict(
        rank=new["rank"], threads=a.threads, retained_bytes=new["total_bytes"],
        direct_sha256=sha(a.direct), report_sha256=sha(a.report),
        compared_signs=int(mask.sum()), threshold_cm_inverse=limit,
        initial_sign_errors=int(np.sum(mask & (ref*before <= 0.))),
        final_sign_errors=int(np.sum(mask & (ref*calc <= 0.))),
        max_abs_cm_inverse=err, product_transition_abs_upper_cm_inverse=upper,
        original_9_14_cm_inverse=float(before[2,2]),
        direct_9_14_cm_inverse=float(ref[2,2]),
        corrected_9_14_full_api_cm_inverse=float(scalar),
        corrected_cm_inverse=calc.tolist(),
        scope="The 81 scalar probes are inside the fitted active block. "
              "These are open-chain model orbitals, not excited-state assignments.",
    )
    print(new["rank"], err, upper, out["final_sign_errors"], scalar)
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with a.out.open("x",encoding="utf8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("xyz","pair","local","report","direct","out"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--threads",type=int,choices=range(1,9),default=4)
    args = p.parse_args()
    lib.num_threads(args.threads)
    with threadpool_limits(limits=args.threads):
        check(args)
