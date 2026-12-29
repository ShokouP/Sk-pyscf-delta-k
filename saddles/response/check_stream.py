# SPDX-License-Identifier: MIT OR CC-BY-4.0
"""Build a restricted RHF response map directly from DF panels, then validate.

Use --reference to form the dense matrix and inverse only after generating the
approximation. The projected DF cache is optional and counted separately.
"""

import argparse
from pathlib import Path

import numpy as np
import scipy.linalg as la
import pyscf

from ctstream import CT
from full import prepare, room, write
from transfer import centre, dimer, local_orbitals, normalized
from panel_fit import fit, sweep, residual_stream
from panel_test import certify


def run(inputs, case, delta, cache=True, reference=True, checkpoint=room, save=None):
    mol, cfg = dimer(inputs, case, delta)
    checkpoint()
    mf, sc = centre(mol, "RHF", 0)
    O, V, gap, orb = local_orbitals(mf)
    op = CT(mf.with_df, O, V, gap, panel=2, block=48, cache=cache)
    cfg.update(
        xc="RHF",
        pyscf=pyscf.__version__,
        df_projected_cache=cache,
        nao=mol.nao,
        auxbasis=mf.with_df.auxbasis,
    )

    def source():
        for q, z in op.panels(1.0):
            checkpoint()
            yield q, z

    checkpoint()
    terms, diagnostics = sweep(source)
    packed, buf, fitted = fit(terms)
    stream = residual_stream(source, packed)
    bound = certify(stream, 648, 36)
    counts = op.stats
    out = dict(
        config=cfg,
        scf=sc,
        orbitals=orb,
        panels=diagnostics,
        fit=fitted,
        bound=bound,
        counts_before_reference=counts,
    )
    if save:
        save.parent.mkdir(exist_ok=True, parents=True)
        with save.open("xb") as f:
            f.write(buf)
    if reference:
        checkpoint()
        A, W, stats = normalized(mf, O, V, gap, True)
        I = np.eye(len(A))
        D = I - A
        P = I + sum(np.kron(b, a) for a, b in packed)
        R = I - A @ P
        exact = la.svdvals(R)[0]
        if not bound["lower"] - 1e-9 <= exact <= bound["upper"] + 1e-9:
            raise ArithmeticError(("Norm", exact, bound))
        e = la.eigvalsh(A)
        for row in diagnostics["rank_scores"]:
            if row["lower"] > np.count_nonzero(abs(1 - e) > row["tolerance"]):
                raise ArithmeticError("Rank estimate failed")
        Z = np.random.default_rng(7791).normal(size=(648, 4))
        Z /= la.norm(Z, axis=0)
        idx = 18 * np.arange(36) + 17
        applied = op.operator(Z)
        cols = op.columns(1.0, idx)
        row_error = 0.0
        for L, X in source():
            row_error = max(row_error, float(abs(X - D[L]).max()))
        errors = dict(
            panel_max=row_error,
            diagonal_max=float(abs(op.diagonal() - A.diagonal()).max()),
            action_max=float(abs(applied - A @ Z).max()),
            column_max=float(abs(cols - D[:, idx]).max()),
        )
        if max(errors.values()) > 1e-9:
            raise ArithmeticError(errors)
        out["reference"] = dict(
            errors=errors,
            checks=stats,
            residual=exact,
            inverse_F=la.norm(W - P),
            identity_distance=min(abs(1 - e)),
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("--case", type=int, choices=(17, 26), default=26)
    p.add_argument("--extension", type=float, default=0)
    p.add_argument(
        "--replay-df", action="store_true", help="Disable projected factor cache"
    )
    p.add_argument("--reference", action="store_true")
    p.add_argument("--payload", type=Path)
    p.add_argument("--save", type=Path, required=True)
    a = p.parse_args()
    if a.save.exists() or (a.payload and a.payload.exists()):
        raise FileExistsError("Use new outputs")
    prepare()
    rec = run(
        a.inputs, a.case, a.extension, not a.replay_df, a.reference, save=a.payload
    )
    write(a.save, rec)
    print(rec["fit"]["bytes"], rec["bound"]["upper"])
