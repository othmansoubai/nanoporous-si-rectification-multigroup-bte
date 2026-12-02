#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_fastsolve.py  --  Paper 6: the same linear systems as the frozen solver, solved with memory
                     linear in the number of phonon groups (Schur complement on the temperature)
=================================================================================================

WHY
    The frozen solver (p6_adjoint.Discretisation) factorises the whole Jacobian
        A = [[J11, J12], [J21, J22]],   unknowns x = [theta (nc*G*D), T - T0 (nc)],
    with one sparse LU. Its memory grows about 3x each time the number of groups G doubles
    (measured: G3 mesh 0.46 / 1.19 / 3.38 GB for G = 4 / 8 / 16), so G >= 32 on the production
    meshes needs tens of GB. But the structure of A is special:
      - J11 (transport + collision) couples cells and directions, but NEVER two groups: after
        reordering theta as (g, c, d) it is block diagonal with G blocks of size nc*D;
      - the groups meet only through the collision temperature: one unknown per cell (J12, J21,
        J22).
    So A x = b is solved exactly by block elimination:
        y  = J11^-1 f                                   (G independent sparse LU solves)
        S t = h - J21 y,   S = J22 - J21 J11^-1 J12     (nc x nc; GMRES, S applied matrix-free)
        a  = y - J11^-1 (J12 t)
    and A^T x = b the same way with the transposed blocks. Memory: G small factorisations.

WHAT IS FROZEN
    Nothing in the frozen code is changed. p6_adjoint calls scipy.sparse.linalg.splu on the full
    Jacobian in three places (factor, the Newton fallback, and nothing else); this module puts a
    thin stand-in for the module 'spla' inside p6_adjoint that returns a SchurSolver for the full
    Jacobian of the discretisation being solved and the ordinary splu for anything else. The
    residual, the Jacobian, the Newton/chord iteration, the second-order and adjoint formulas
    are the frozen ones, unchanged.

ACCURACY
    GMRES is run to a relative residual of 1e-13 on the Schur system, and every solve then
    checks the residual of the FULL system, ||A x - b|| / ||b||, and refines once (iterative
    refinement) if it exceeds 1e-12; a solve that still exceeds 1e-10 stops the run. The rules
    in p6_groups.py (F0) require this solver to give the archived R(G3) = +0.110267053 % within
    2e-9, the direct solver's R, k, kF, kR for 8 groups within 1e-9, and split invariance.

MEASURED (Claude, local, 2 cores; frozen direct solver in brackets)
    G3 mesh, 300 K, 30 nm: 4 groups 3.5 s / 0.16 GB (3.7 s / 0.49 GB), 8 groups 8 s / 0.23 GB
    (22 s / 1.2 GB), 16 groups 17 s / 0.35 GB (158 s / 3.4 GB); identical R to the last digit.
    G5c, 37 groups (log8): 213 s / 2.9 GB; G6c: 475 s / 5.6 GB.

Prepared with Claude for O. Soubai, 20 November 2026.
"""

import inspect
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as _spla

# SciPy >= 1.12 calls the relative tolerance of gmres 'rtol' (older versions: 'tol')
_GMRES_TOL = 'rtol' if 'rtol' in inspect.signature(_spla.gmres).parameters else 'tol'

GMRES_RTOL = 1e-13
FULL_RTOL = 1e-12
STATS = dict(solves=0, matvecs=0, refinements=0, factor_seconds=0.0, solve_seconds=0.0, worst_residual=0.0)


class SchurSolver:
    """Drop-in for the object returned by scipy.sparse.linalg.splu(A): provides solve(b, trans)."""

    def __init__(self, A, nc, G, D):
        t0 = time.monotonic()
        A = sp.csc_matrix(A)
        self.A, self.nc, self.G, self.D = A, nc, G, D
        N = nc * G * D
        self.N = N
        self.shape = A.shape
        # new theta order (g, c, d): new index g*(nc*D) + c*D + d  <-  old index (c*G + g)*D + d
        self.p = np.arange(N).reshape(nc, G, D).transpose(1, 0, 2).ravel()     # p[new] = old
        n = nc * D
        # off-diagonal blocks (small: one entry per theta unknown)
        self.J12 = sp.csr_matrix(A[:, N:])[self.p]
        Ar_T = sp.csr_matrix(A[N:, :])                       # nc rows: cheap
        self.J21 = sp.csr_matrix(Ar_T[:, :N][:, self.p])
        self.J22 = sp.csr_matrix(Ar_T[:, N:])
        del Ar_T
        # J11 must be block diagonal by group (the structure this solver relies on): the theta
        # rows of every group's columns must stay inside the group, which is checked block by block
        self.lu = []
        for g in range(G):
            cols = self.p[g * n:(g + 1) * n]
            sub = sp.csr_matrix(A[:, cols])                  # all rows, this group's columns
            inside = sub[cols]
            outside = sub[:N].nnz - inside.nnz
            if outside != 0:
                raise RuntimeError('J11 couples two groups: SchurSolver does not apply')
            self.lu.append(_spla.splu(sp.csc_matrix(inside)))
            del sub, inside
        self.n = n
        STATS['factor_seconds'] += time.monotonic() - t0

    # ---- block solves with J11 (or its transpose), new ordering
    def _j11(self, y, trans):
        out = np.empty_like(y)
        n = self.n
        for g, lu in enumerate(self.lu):
            out[g * n:(g + 1) * n] = lu.solve(y[g * n:(g + 1) * n], trans=trans)
        return out

    def _schur_op(self, trans):
        J12, J21, J22 = self.J12, self.J21, self.J22
        if trans == 'N':
            def mv(t):
                STATS['matvecs'] += 1
                return J22 @ t - J21 @ self._j11(J12 @ t, 'N')
        else:
            def mv(t):
                STATS['matvecs'] += 1
                return J22.T @ t - J12.T @ self._j11(J21.T @ t, 'T')
        return _spla.LinearOperator((self.nc, self.nc), matvec=mv, dtype=float)

    def _solve_once(self, b, trans):
        N = self.N
        f = b[:N][self.p]
        h = b[N:]
        S = self._schur_op(trans)
        if trans == 'N':
            y = self._j11(f, 'N')
            rhs = h - self.J21 @ y
        else:
            y = self._j11(f, 'T')
            rhs = h - self.J12.T @ y
        if np.linalg.norm(rhs) == 0.0:
            t = np.zeros(self.nc)
        else:
            t, info = _spla.gmres(S, rhs, atol=0.0, restart=200, maxiter=50, **{_GMRES_TOL: GMRES_RTOL})
            if info != 0:
                raise RuntimeError(f'GMRES did not converge (info = {info})')
        if trans == 'N':
            a = y - self._j11(self.J12 @ t, 'N')
        else:
            a = y - self._j11(self.J21.T @ t, 'T')
        x = np.empty(N + self.nc)
        x[self.p] = a
        x[N:] = t
        return x

    def solve(self, b, trans='N'):
        t0 = time.monotonic()
        b = np.asarray(b, float)
        if b.ndim != 1:
            raise ValueError('SchurSolver.solve takes one right-hand side')
        STATS['solves'] += 1
        Aop = self.A if trans == 'N' else self.A.T
        nb = float(np.linalg.norm(b))
        x = self._solve_once(b, trans)
        if nb > 0:
            res = float(np.linalg.norm(Aop @ x - b)) / nb
            if res > FULL_RTOL:                          # one step of iterative refinement
                STATS['refinements'] += 1
                x = x + self._solve_once(b - Aop @ x, trans)
                res = float(np.linalg.norm(Aop @ x - b)) / nb
            STATS['worst_residual'] = max(STATS['worst_residual'], res)
            if res > 1e-10:
                raise RuntimeError(f'full-system residual {res:.1e} after refinement')
        STATS['solve_seconds'] += time.monotonic() - t0
        return x


class _SplaStandIn:
    """Stands in for scipy.sparse.linalg inside p6_adjoint: splu of the full Jacobian of the
    discretisation registered in CONTEXT returns a SchurSolver; everything else is scipy's."""

    def __getattr__(self, name):
        return getattr(_spla, name)

    def splu(self, A, *args, **kw):
        d = CONTEXT.get('disc')
        if d is not None and A.shape == (d.N + d.nc, d.N + d.nc):
            return SchurSolver(A, d.nc, d.G, d.D)
        return _spla.splu(A, *args, **kw)


CONTEXT = {}


def install(pa_module):
    """Make p6_adjoint use the Schur solver for the full Jacobian (this process only)."""
    pa_module.spla = _SplaStandIn()


def uninstall(pa_module):
    pa_module.spla = _spla
