"""Small/medium singlet TDA problems with a fixed, real DF-RKS reference.

A projected exchange matrix replaces repeated full AO DF-K builds. The
unmodified PySCF action checks every returned root. No gradients, spin-orbit
coupling, or full non-Hermitian TDDFT are implied.
"""

import time
import numpy as np
from pyscf import lib, tdscf
from pyscf.data import nist
from .witness import network_floor


def _pair_index(n):
    i, j = np.indices((n, n))
    a, b = np.maximum(i, j), np.minimum(i, j)
    return a * (a + 1) // 2 + b


def _tensor(df, co, cv, weight, need_j):
    """Return unique symmetric (ij|ab) entries, plus (P|ia) if requested."""
    if df._cderi is None:
        df.build()
    p, o, v = df.get_naoaux(), co.shape[1], cv.shape[1]
    oo = np.empty((p, o * (o + 1) // 2))
    vv = np.empty((p, v * (v + 1) // 2))
    ov = np.empty((p, o * v)) if need_j else None
    i = 0
    for packed in df.loop(blksize=24):
        b = lib.unpack_tril(np.ascontiguousarray(packed))
        j = i + len(b)
        tmp = b @ co
        oo[i:j] = lib.pack_tril(co.T @ tmp)
        vv[i:j] = lib.pack_tril(cv.T @ (b @ cv))
        if need_j:
            ov[i:j] = (tmp.transpose(0, 2, 1) @ cv).reshape(j - i, o * v)
        i = j
    if i != p:
        raise ValueError("unexpected number of DF rows")
    k = oo.T @ vv
    k *= weight
    return k, ov


class PairResponse:
    """Static DF two-electron part of the singlet TDA matrix on OV vectors."""

    def __init__(self, mf, *, mode="witness", cap_mb=384.0, budget=16.0, table_rtol=3.0e-8):
        if mode not in {"fp64", "fp32", "scalar", "witness", "adaptive", "always"}:
            raise ValueError("choose fp64, fp32, scalar, witness or adaptive")
        if not (0 < table_rtol < 1):
            raise ValueError("require a relative table tolerance in (0,1)")
        if not mf.converged or not getattr(mf, "with_df", None) or mf.mol.spin:
            raise ValueError("need a converged closed-shell DF-RKS reference")
        if (
            mf.mo_coeff.ndim != 2
            or not np.isrealobj(mf.mo_coeff)
            or not np.isin(mf.mo_occ, [0, 2]).all()
            or mf.mol.symmetry
            or getattr(mf, "only_dfj", False)
        ):
            raise ValueError("need real, integer occupations, full DF-JK and symmetry=False")
        self.mode = mode
        co = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 2])
        cv = np.ascontiguousarray(mf.mo_coeff[:, mf.mo_occ == 0])
        self.o, self.v = o, v = co.shape[1], cv.shape[1]
        d = o * v
        dtype = np.float64 if mode == "fp64" else np.float32
        mem = d * d * np.dtype(dtype).itemsize / 1.0e6
        if mem > cap_mb:
            raise MemoryError(f"projected K needs {mem:.1f} MB, cap {cap_mb} MB")
        omega, long, short = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)
        if short <= 0 or (omega and (omega <= 0 or long <= 0)):
            raise ValueError("unsupported exchange kernel")
        h, self.ov = _tensor(mf.with_df, co, cv, short, True)
        if omega:
            with mf.with_df.range_coulomb(omega) as df:
                lr, _ = _tensor(df, co, cv, long - short, False)
                h += lr
                del lr
        io, iv = _pair_index(o), _pair_index(v)
        di, da = io.diagonal(), iv.diagonal()
        wi, wa = np.full(h.shape[0], 2.0), np.full(h.shape[1], 2.0)
        wi[di], wa[da] = 1.0, 1.0
        norm = float(np.sqrt(wi @ np.einsum("ij,ij,j->i", h, h, wa)))
        tr = float(h[np.ix_(di, da)].sum())
        gamma = min(1.0, abs(tr) / (np.sqrt(d) * norm)) if norm else 0.0
        floor = None
        if mode in ("witness", "adaptive"):
            floor = float(network_floor(o, v, gamma, 0.1)) if min(o, v) >= 2 else 0.0
        self.protect = mode == "always" or (
            floor is not None and floor > budget * (1.0 + 1.0e-10)
        )
        self.shift = 0.0
        if mode == "scalar":
            # Unconditional one-dimensional projection onto the identity.
            self.shift = tr / d
            h[np.ix_(di, da)] -= self.shift
        if self.protect:
            # Subtract the orthogonal projection onto A⊗I + I⊗B. It is
            # handled in double precision on every vector, outside SGEMM.
            a = h[:, da].mean(axis=1)
            b = h[di].mean(axis=0)
            b[da] -= tr / d
            self.left, self.right = a[io], b[iv]
            h[:, da] -= a[:, None]
            h[di] -= b[None, :]
        residual_norm = float(np.sqrt(wi @ np.einsum("ij,ij,j->i", h, h, wa)))
        # FP32 round-to-nearest model. The tiny additive term covers gradual
        # underflow. Verify the actual storage error as a separate check below.
        envelope = 2.0**-24 * residual_norm + d * 2.0**-150
        if mode == "adaptive" and envelope > table_rtol * norm:
            dtype = np.float64
            mem = d * d * 8 / 1.0e6
            if mem > cap_mb:
                raise MemoryError("FP32 storage budget failed and FP64 exceeds the memory cap")
        self.k = np.empty((o, v, o, v), dtype=dtype)
        squared = 0.0
        # One occupied row at a time keeps peak temporary storage bounded.
        for i in range(o):
            block = h[io[i]][:, iv].transpose(1, 0, 2)
            self.k[i] = block
            err = block - self.k[i]
            squared += float(np.sum(err * err))
        self.k = self.k.reshape(d, d)
        if mode == "adaptive" and np.sqrt(squared) > table_rtol * norm:
            raise ArithmeticError("storage error exceeds the requested table norm budget")
        self.stats = dict(
            occ=o,
            virtual=v,
            dimension=d,
            dense_K_MB=mem,
            storage_dtype=str(self.k.dtype),
            fp32_envelope_F=envelope,
            table_rtol=table_rtol if mode == "adaptive" else None,
            ov_MB=self.ov.nbytes / 1.0e6,
            gamma=gamma,
            budget_floor=floor,
            budget=budget,
            protected=bool(self.protect),
            scalar_shift=float(self.shift),
            K_F=norm,
            residual_K_F=residual_norm,
            storage_error_F=float(np.sqrt(squared)),
        )

    def __call__(self, z):
        x = np.asarray(z, dtype=np.float64).reshape(-1, self.o * self.v)
        j = (x @ self.ov.T) @ self.ov
        k = (x.astype(self.k.dtype, copy=False) @ self.k.T).astype(np.float64, copy=False)
        if self.protect:
            b = x.reshape(-1, self.o, self.v)
            k += (self.left @ b + b @ self.right).reshape(x.shape)
        if self.shift:
            k += self.shift * x
        return 2.0 * j - k


def roots(
    mf,
    *,
    mode="witness",
    layout="dense",
    nstates=3,
    tol=1.0e-6,
    cap_mb=384.0,
    validate=True,
    residual_limit=4.0e-6,
    table_rtol=3.0e-8,
):
    """Run native or projected singlet TDA, check roots against the native action.

    A fresh AO response is used for the external residual check. Returned X
    arrays have unit Euclidean norm and shape (nstates, nocc, nvir).

    mode="always" protects both traces without invoking a geometric score.
    layout="packed" picks balanced occupied groups or a doubly packed table.
    It accepts "witness", "always" or "fp32". layout="sector" requires
    "always" and a centered xy-planar inversion-symmetric molecule with
    real s,p,d spherical AOs. Its measured storage and projection error must
    satisfy table_rtol. All compact layouts require native validation.
    """
    if layout not in {"dense", "packed", "sector"}:
        raise ValueError("choose dense, packed or sector layout")
    if layout != "dense" and (not validate or mode == "native"):
        raise ValueError("compact layouts require projected response and native validation")
    if not (np.isfinite(tol) and tol > 0 and np.isfinite(residual_limit) and residual_limit > 0):
        raise ValueError("need positive finite solver and residual tolerances")
    if mode != "native" and (not np.isfinite(cap_mb) or cap_mb <= 0):
        raise ValueError("require a positive finite table cap")
    if (
        not mf.converged
        or mf.mol.spin
        or not 1 <= nstates <= np.count_nonzero(mf.mo_occ == 2) * np.count_nonzero(mf.mo_occ == 0)
    ):
        raise ValueError("invalid number of roots or reference")
    start = time.perf_counter()
    td = tdscf.TDA(mf)
    td.nstates, td.singlet, td.conv_tol = nstates, True, tol
    td.verbose, td.chkfile, td.max_cycle = 0, None, 80
    detail = {}
    if mode != "native":
        factory = PairResponse
        if layout == "packed":
            from .grouped import PackedResponse
            factory = PackedResponse
        elif layout == "sector":
            from .sectors import SectorResponse
            factory = SectorResponse
        response = factory(mf, mode=mode, cap_mb=cap_mb, table_rtol=table_rtol)
        detail = dict(response.stats)
        detail["requested_layout"] = layout
        detail["precompute_s"] = time.perf_counter() - start
        # Use a private copy for the grid-only part of PySCF's TDA action.
        # The actual mean field and the final AO residual check stay untouched.
        grid = mf.copy()

        def zero_jk(mol=None, dm=None, hermi=1, with_j=True, with_k=True, omega=None):
            if hermi != 0 or dm is None or dm.ndim != 3:
                raise ValueError("unexpected PySCF response path")
            return np.zeros_like(dm) if with_j else None, np.zeros_like(dm) if with_k else None

        grid.get_jk = zero_jk
        local = tdscf.TDA(grid)
        local.singlet = True

        def make_vind(mf=None):
            base, diag = local.gen_vind()

            def action(z):
                return base(z) + response(z)

            return action, diag

        td.gen_vind = make_vind
    energy, xy = td.kernel()
    if len(energy) != nstates or not np.all(td.converged) or not np.isfinite(energy).all():
        raise ArithmeticError("TDA did not converge")
    osc = td.oscillator_strength(gauge="length")
    x = np.stack([u for u, _ in xy]) * np.sqrt(2.0)
    elapsed = time.perf_counter() - start
    info = dict(
        mode=mode,
        xc=mf.xc,
        nstates=nstates,
        singlet=True,
        eV=(energy * nist.HARTREE2EV).tolist(),
        oscillator=osc.tolist(),
        solve_s=elapsed,
        tol=tol,
        **detail,
    )
    if validate:
        check = tdscf.TDA(mf)
        check.singlet = True
        native_action, _ = check.gen_vind()
        u = x.reshape(nstates, -1)
        residuals = np.linalg.norm(native_action(u) - energy[:, None] * u, axis=1)
        info.update(residual_Eh=residuals.tolist(), residual_limit=residual_limit)
        if not np.isfinite(residuals).all() or residuals.max() > residual_limit:
            raise ArithmeticError(f"native TDA residual too large {residuals}")
    info["total_s"] = time.perf_counter() - start
    return info, x
