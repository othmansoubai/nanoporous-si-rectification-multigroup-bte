#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_adjoint.py  --  Paper 6, Stage 2a: exact steady (Newton) solutions, second-order
                   rectification, adjoint rectification-density maps and channel split
===========================================================================================

PURPOSE
-------
The frozen Paper 6 solver reaches its steady state by explicit pseudo-time marching
(tens of thousands of steps). With the face-local flux correction switched off
(FCT scale = 0, i.e. the plain upwind scheme) its fixed point is the solution of an
algebraic system that can be written down explicitly:

  R1[c,g,d] = -div_cgd(theta)/A_c - (theta_cgd - eq_g(T_c)) * L / Lambda_g(T_c) = 0
  R2[c]     = sum_g (C0_g v0_g / Lambda_g(T_c)) (mean_d theta_cgd - eq_g(T_c)) / S0 = 0

  c = cell, g = phonon group (4), d = direction (8); theta = energy coordinate (K),
  T_c = collision temperature, eq_g(T) = U_g(T)/C0_g, Lambda_g(T) = 2 kappa_g/(C_g v0_g);
  frozen upwind face fluxes, thermalising contacts, groupwise diffuse pore wall,
  periodic sides; S0 only scales the closure rows.

This script assembles that system as a sparse matrix problem and uses it three ways:

  1. NEWTON      exact discrete nonlinear steady state for each bias (seconds-minutes
                 instead of hours) -> kF, kR, R exactly as the marching solver defines them;
  2. 2ND ORDER   R = 200 delta I2 / I1 from one first-order and one second-order linear
                 solve with the 300 K Jacobian A (weakly nonlinear theory of the paper);
  3. ADJOINT     I2 = -psi^T F2 + J2_bc with A^T psi = j. The product -psi_c F2_c is the
                 RECTIFICATION DENSITY: where in the cell rectification is generated.

F2 is the EVEN part of the residual along the first-order path,
    F2 = [F(+eps x1; +eps) + F(-eps x1; -eps)] / (2 eps^2),
evaluated with the frozen material. Rectification only depends on this even part; with the
piecewise-linear material it automatically uses the average of the one-sided slopes at 300 K.

CHANNELS (all with the same Jacobian A, so they are exactly additive at second order):
  full          frozen silicon material
  lambda_only   equilibrium energy linear in T (constant heat capacity), Lambda_g(T) silicon
                -> the "mean-free-path channel"
  C_only        Lambda_g fixed at the 300 K value, heat capacities silicon
                -> the "heat-capacity (mismatch) channel"
  lambda_g1..4  mean-free-path channel of group g alone (coupled to the other groups
                through the shared collision temperature) -> tests the independent-channel
                superposition R ~ sum_g w_g alpha_g K(Kn_g) of the theory section.

SUBCOMMANDS
-----------
  selftest     checks A0-A7 below (about 1-2 minutes, ~2 GB RAM)
  maps         silicon: Newton R, second-order R, channel split, per-group MFP shares,
               density maps; for each requested mesh level (left and centred pores);
               upwind three-grid analysis if >= 3 levels. Figures + JSON + CSV.
  kernel       gray kernel K(Kn) = R/alpha on a dense Kn grid (G3, G4) by the second-order
               route, Newton spot checks, and the superposition test against the coupled
               silicon result. Optional overlay of the Stage 1 marching (FCT) points.

PRE-REGISTERED ACCEPTANCE (fixed 8 Nov 2026 before the selftest was run on the archive;
A2 uses the archived run's own contact mismatch as the yardstick, see the code)
  A0  analytic Jacobian = finite-difference Jacobian (relative 1e-8)
  A1  residual = frozen Phase 33 update with correction off, on the archived G3 upwind
      states (to 1e-10 of the transport scale)
  A2  Newton kF and kR = archived marching values within max(1e-6, 10 x archived contact
      mismatch) relative; Newton residual <= 1e-12 of the initial residual
  A2b chord iterations (one factorisation, used on fine meshes) = full Newton to 1e-10
  A3  |R_2nd - R_Newton| <= 5 % of R_Newton (difference is O(delta^2))
  A4  adjoint I2 = direct I2 (1e-8 relative); density + contact part = R (1e-10)
  A5  R_MFP + R_C = R_full and sum_g R_MFP,g = R_MFP (1e-6 relative)
  A6  eps = 0.01 K vs 0.1 K changes R_2nd by < 1e-4 relative
  A7  gray material without temperature dependence: |R| < 1e-10 %

Scheme note: everything here is the UPWIND discretisation (scale 0). The production
results use FCT scale 0.15. Both are consistent discretisations of the same equations and
must converge to the same limit under mesh refinement; the maps command reports the
upwind values per level so that the two mesh families can be compared.

Prepared with Claude for O. Soubai, 8 Nov 2026. Every number comes from running it.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# ----------------------------------------------------------------------------------------
# paths and frozen inputs
# ----------------------------------------------------------------------------------------
BASE = Path(__file__).resolve().parent
SRC = BASE / 'src'
ARCHIVE = BASE / 'archive'
WORK = BASE / 'work'
MATERIAL = BASE / 'inputs' / 'phase16_compact.zip'
sys.path.insert(0, str(SRC))

FROZEN_SHA256 = {
    'src/Paper6_Phase28_Gmsh_Linear_BTE.py':
        '5b8547c5c72c9e31e43b59f64755ebf7fcf4fcd48def9e5b3483fac313867f6d',
    'src/Paper6_Phase29_Unstructured_Reconstruction.py':
        '88a5932bda609e8e56d0797f5cb8e4e2938de30c408731a3ca7b7dbe55eb0c6b',
    'src/Paper6_Phase31_Local_FCT_Prototype.py':
        '10be41c33345581f226219a70bebe93ee20b550b4c07f16d193eec29b81fdf8f',
    'src/Paper6_Phase33_Temperature_Dependent_FCT.py':
        'b2fc47e70732e371f0587b35901368f6c9866331b309b9bfba2e884c26956544',
    'src/Paper6_Phase34_Asymmetric_Pore_Control.py':
        '5f22ffe0cbffdd231767f83ea7496d256526ba490c9b3b3cad961f272b065bb4',
    'src/Paper6_Phase36_Angular_Stability.py':
        'b7bfcda51fbbf34ac0c95427741cf55b3d6dce21e47bf759f13337e7aa9c1c95',
    'src/Paper6_Phase38_Direct_Gmsh_Research.py':
        'fdf406fd7b75ed552772a36ea0263d3f914044c50e311f13d39e7a40f7b2c6ef',
    'inputs/phase16_compact.zip':
        '7ea42f8578c6bcc2c74e77097d0eb0bd155257e245bc0bf8cb98912e5e4a8106',
}

T0 = 300.0            # reference temperature (K); eq_g(T0) = 0 by construction of Phase 33
DELTA = 20.0          # bias T_L - T_R of the production calculations (K)
ALPHA_GRAY = -0.10    # imposed fractional MFP change across the bias (same as Stage 1)
# gray-material constants: identical to p6_kernel.py so that the files are byte-identical
L_NM = 100.0
C_TOT = 1.625835e6
V0 = 4000.0
TKNOTS = (250, 275, 300, 325, 350)
CSV_NAME = 'four_group_physical_moments_2D_EXPLORATORY.csv'
CSV_HEADER = ('temperature_K,group,n_modes,C_J_m3K,collision_W_J_m3K_s,kappa_x_W_mK,'
              'tau_eff_ps,speed_eff_m_s,MFP_eff_nm,kappa_share,group_C_fraction,'
              'group_W_fraction,geometric_MFP_nm_diagnostic,zero_tau_mode_count')
# three-grid window (same as Stage 0)
P_MIN, P_MAX, GCI_SAFETY = 0.5, 3.0, 1.25


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def signed_R(kf, kr):
    """Signed rectification in percent, exactly as in the paper: 100 (kF - kR)/max."""
    return 100.0 * (kf - kr) / max(abs(kf), abs(kr))


# ========================================================================================
# 1. material with optional channel restriction
# ========================================================================================
class ChannelMaterial:
    """
    Wraps the frozen Phase 33 Material and returns eq_g(T) and Lambda_g(T).

    mode            equilibrium energy eq_g(T)     mean free path Lambda_g(T)
    'full'          frozen (piecewise quadratic)   frozen, all groups
    'lambda_only'   T - T0 (constant C)            frozen, all groups
    'C_only'        frozen                         Lambda_g(T0) for all groups
    'lambda_gK'     T - T0                         frozen for group K only (K = 1..4)

    The derivative of eq is exact (C_g(T)/C0_g, or 1); the derivative of Lambda is a central
    difference with step h (it is only used inside the Newton iteration and multiplies a
    term that vanishes at the 300 K base state, so it never enters A).
    """

    def __init__(self, base, mode='full', h=1e-4):
        self.base, self.mode, self.h = base, mode, h
        self.C0, self.v0, self.lam0 = base.C0, base.v0, base.lam0
        if mode in ('full', 'C_only'):
            self.eq_full = True
        elif mode == 'lambda_only' or mode.startswith('lambda_g'):
            self.eq_full = False
        else:
            raise ValueError(f'unknown channel mode {mode}')
        if mode in ('full', 'lambda_only'):
            self.lam_mask = np.ones(4, bool)
        elif mode == 'C_only':
            self.lam_mask = np.zeros(4, bool)
        else:
            k = int(mode[-1]) - 1
            self.lam_mask = np.arange(4) == k

    def eq_lam(self, T):
        T = np.asarray(T, float)
        eq, lam, _, _ = self.base.props(T)
        if not self.eq_full:
            eq = np.broadcast_to((T - T0)[..., None], np.shape(eq)).copy()
        lam = np.where(self.lam_mask, lam, self.lam0)
        return eq, lam

    def derivatives(self, T):
        T = np.asarray(T, float)
        _, _, C, _ = self.base.props(T)
        deq = C / self.C0 if self.eq_full else np.ones_like(C)
        _, lp = self.eq_lam(T + self.h)
        _, lm = self.eq_lam(T - self.h)
        return deq, (lp - lm) / (2 * self.h)


# ========================================================================================
# 2. discrete operator of the frozen upwind scheme
# ========================================================================================
class Discretisation:
    """
    Sparse form of the frozen upwind transport ('div' in Phase 33 advance), the closure,
    and the contact current. Unknowns: x = [theta (nc*G*D), T - T0 (nc)], with theta index
    (c*G + g)*D + d.
    """

    def __init__(self, nodes, tri, material_zip=MATERIAL, nd=8):
        import Paper6_Phase38_Direct_Gmsh_Research as p38
        self.mat_frozen, self.mesh = p38.make_model(str(material_zip), nodes, tri, nd=nd)
        m = self.mesh
        self.nc, self.G, self.D = m['nc'], 4, m['nd']
        self.N = self.nc * self.G * self.D
        self.area = m['geo']['area']
        self.centers = m['geo']['centers']
        self.L = m['L']
        self.h = math.sqrt(float(self.area.sum()) / self.nc)    # representative cell size
        self._area_rep = np.repeat(self.area, self.G * self.D)
        self._build_transport()
        self._build_current()

    def idx(self, c, g, d):
        return (np.asarray(c) * self.G + g) * self.D + d

    def _build_transport(self):
        """Tr such that div(theta) = Tr @ theta + contact_term(eqL, eqR)."""
        m, G, D = self.mesh, self.G, self.D
        rows, cols, vals = [], [], []
        fa, fb, dot, up = m['fa'], m['fb'], m['dot'], m['up']
        # interior faces: div[a] += dot*theta[up]; div[b] -= dot*theta[up]
        for d in range(D):
            u = up[:, d]
            for g in range(G):
                rows += [self.idx(fa, g, d), self.idx(fb, g, d)]
                cols += [self.idx(u, g, d), self.idx(u, g, d)]
                vals += [dot[:, d], -dot[:, d]]
        # contacts: outgoing directions use the cell value (incoming -> contact_term)
        self.contact = {}
        for side in ('left', 'right'):
            cell, sd = m['bd'][side]['cell'], m['bd'][side]['dot']
            self.contact[side] = (cell, sd)
            for d in range(D):
                out = sd[:, d] > 0
                for g in range(G):
                    rows.append(self.idx(cell[out], g, d))
                    cols.append(self.idx(cell[out], g, d))
                    vals.append(sd[out, d])
        # pore wall: outgoing uses the cell value; incoming uses the groupwise diffuse value
        # wallI_g = sum_d' theta_gd' max(dot_d',0)/D / cap,  cap = sum_d max(-dot_d,0)/D
        cell, sd = m['bd']['pore']['cell'], m['bd']['pore']['dot']
        outgoing, incoming = np.maximum(sd, 0), np.maximum(-sd, 0)
        cap = incoming.sum(axis=1) / D
        for d in range(D):
            out = sd[:, d] > 0
            inn = ~out
            for g in range(G):
                rows.append(self.idx(cell[out], g, d))
                cols.append(self.idx(cell[out], g, d))
                vals.append(sd[out, d])
                for dp in range(D):
                    rows.append(self.idx(cell[inn], g, d))
                    cols.append(self.idx(cell[inn], g, dp))
                    vals.append(sd[inn, d] * outgoing[inn, dp] / D / cap[inn])
        r = np.concatenate([np.ravel(a) for a in rows])
        c = np.concatenate([np.ravel(a) for a in cols])
        v = np.concatenate([np.ravel(a) for a in vals])
        self.Tr = sp.csr_matrix((v, (r, c)), shape=(self.N, self.N))

    def contact_term(self, eqL, eqR):
        """div contribution of the incoming (thermalised) contact intensities."""
        out = np.zeros((self.nc, self.G, self.D))
        for side, eqc in (('left', eqL), ('right', eqR)):
            cell, sd = self.contact[side]
            val = np.where(sd[:, None, :] < 0, sd[:, None, :] * eqc[None, :, None], 0.0)
            np.add.at(out, cell, val)
        return out.ravel()

    def _build_current(self):
        """
        Current functional I = 0.5 (J_left + J_right) * L, so that k = I/(TL - TR), exactly
        as Phase 33 current() + Phase 38 run_one. I = jvec @ x + jbc_L @ eqL + jbc_R @ eqR.
        """
        m = self.mesh
        self.jvec = np.zeros(self.N + self.nc)
        self.jbc = {}
        for side in ('left', 'right'):
            cell, sd = self.contact[side]
            length = np.linalg.norm(np.array([x[1] for x in m['geo']['boundaries'][side]]), axis=1)
            w = (m['C'][None, :, None] * m['v'][None, :, None] * m['dir'][:, 0][None, None, :]
                 * length[:, None, None] / m['nd']) * 0.5 * self.L          # (nb, G, D)
            outmask = (sd > 0)[:, None, :]
            ii = self.idx(cell[:, None, None], np.arange(self.G)[None, :, None],
                          np.arange(self.D)[None, None, :])
            np.add.at(self.jvec, np.broadcast_to(ii, w.shape).ravel(), np.where(outmask, w, 0.0).ravel())
            self.jbc[side] = np.where(~outmask, w, 0.0).sum(axis=(0, 2))    # multiplies eq_g

    def current(self, x, eqL, eqR):
        return float(self.jvec @ x + self.jbc['left'] @ eqL + self.jbc['right'] @ eqR)

    # ------------------------------------------------------------------------------------
    def residual(self, x, mat, TL, TR):
        """F(x) = [R1, R2] (see the module docstring)."""
        nc, G, D = self.nc, self.G, self.D
        th = x[:self.N].reshape(nc, G, D)
        T = T0 + x[self.N:]
        eq, lam = mat.eq_lam(T)
        eqL, _ = mat.eq_lam(np.array(TL))
        eqR, _ = mat.eq_lam(np.array(TR))
        div = (self.Tr @ x[:self.N] + self.contact_term(eqL, eqR)).reshape(nc, G, D)
        R1 = -div / self.area[:, None, None] - (th - eq[:, :, None]) * (self.L / lam[:, :, None])
        w = mat.C0[None, :] * mat.v0[None, :] / lam
        S0 = float(np.sum(mat.C0 * mat.v0 / mat.lam0))
        R2 = np.sum(w * (th.mean(axis=2) - eq), axis=1) / S0
        return np.concatenate([R1.ravel(), R2])

    def jacobian(self, x, mat, TL, TR):
        """Jacobian of residual() (exact except the Lambda slope, see ChannelMaterial)."""
        nc, G, D, N = self.nc, self.G, self.D, self.N
        th = x[:N].reshape(nc, G, D)
        T = T0 + x[N:]
        eq, lam = mat.eq_lam(T)
        deq, dlam = mat.derivatives(T)
        S0 = float(np.sum(mat.C0 * mat.v0 / mat.lam0))
        J11 = -(sp.diags(1.0 / self._area_rep) @ self.Tr) - sp.diags(np.repeat((self.L / lam).ravel(), D))
        dR1dT = (self.L / lam[:, :, None]) * deq[:, :, None] + \
            (th - eq[:, :, None]) * self.L * (dlam / lam ** 2)[:, :, None]
        rows = np.arange(N)
        J12 = sp.csr_matrix((dR1dT.ravel(), (rows, np.repeat(np.arange(nc), G * D))), shape=(N, nc))
        w = mat.C0[None, :] * mat.v0[None, :] / lam
        J21 = sp.csr_matrix((np.repeat((w / D / S0).ravel(), D), (np.repeat(np.arange(nc), G * D), rows)),
                            shape=(nc, N))
        dw = -mat.C0[None, :] * mat.v0[None, :] * dlam / lam ** 2
        J22 = sp.diags(np.sum(dw * (th.mean(axis=2) - eq) - w * deq, axis=1) / S0)
        return sp.bmat([[J11, J12], [J21, J22]], format='csc')

    # ------------------------------------------------------------------------------------
    def newton(self, mat, TL, TR, x0=None, rtol=1e-12, maxit=60, lu0=None, verbose=False):
        """
        Exact discrete steady state. Converged when max|F| <= rtol * max|F(0)|; the
        iteration also stops at the round-off floor (no further reduction).

        lu0 = None : full Newton (new LU factorisation at every iteration).
        lu0 = LU of the 300 K Jacobian : chord iterations x <- x - A0^-1 F(x) first. They
              re-use one factorisation and contract by roughly the relative change of
              Lambda across the bias (~0.1 per iteration), which is much cheaper on fine
              meshes; if the contraction is poor (> 0.5) the method switches to full Newton.
        Returns x, k = I/(TL - TR), and a dict with the residual history.
        """
        fref = float(np.max(np.abs(self.residual(np.zeros(self.N + self.nc), mat, TL, TR))))
        x = np.zeros(self.N + self.nc) if x0 is None else x0.copy()
        hist, mode, n_lu = [], ('chord' if lu0 is not None else 'newton'), 0
        for it in range(maxit):
            F = self.residual(x, mat, TL, TR)
            hist.append(float(np.max(np.abs(F))))
            if verbose:
                print(f'      {mode} {it}: max|F| = {hist[-1]:.3e}', flush=True)
            if hist[-1] <= rtol * fref:
                break
            if it >= 2 and hist[-1] > 0.5 * hist[-2] and hist[-1] <= 1e-9 * fref:
                break                                   # round-off floor reached
            if mode == 'chord' and it >= 2 and hist[-1] > 0.5 * hist[-2]:
                mode = 'newton'                         # poor contraction: switch
            if mode == 'chord':
                x = x + lu0.solve(-F)
            else:
                x = x + spla.splu(self.jacobian(x, mat, TL, TR)).solve(-F)
                n_lu += 1
        eqL, _ = mat.eq_lam(np.array(TL))
        eqR, _ = mat.eq_lam(np.array(TR))
        k = self.current(x, eqL, eqR) / (TL - TR)
        return x, k, dict(history=hist, fref=fref, converged=hist[-1] <= rtol * fref,
                          factorisations=n_lu, final_mode=mode)

    def factor(self, mat):
        """LU factorisation of the 300 K Jacobian (identical for every channel)."""
        return spla.splu(self.jacobian(np.zeros(self.N + self.nc), mat, T0, T0))

    def second_order(self, mat, delta=DELTA, eps=0.01, lu=None):
        """
        First-order response x1 (per kelvin of bias), even second-order source F2, the
        second-order current I2 by the direct and by the adjoint route, R = 200 delta I2/I1,
        and the rectification density per cell (in percent; sums with the contact part to R).
        """
        zero = np.zeros(self.N + self.nc)
        if lu is None:
            lu = self.factor(mat)
        TLp, TRp, TLm, TRm = T0 + 0.5 * eps, T0 - 0.5 * eps, T0 - 0.5 * eps, T0 + 0.5 * eps
        eqLp, _ = mat.eq_lam(np.array(TLp)); eqRp, _ = mat.eq_lam(np.array(TRp))
        eqLm, _ = mat.eq_lam(np.array(TLm)); eqRm, _ = mat.eq_lam(np.array(TRm))
        # --- first order: A x1 = -dF/d(delta); only the contact data depend on delta
        dFdd = (self.residual(zero, mat, TLp, TRp) - self.residual(zero, mat, TLm, TRm)) / (2 * eps)
        x1 = lu.solve(-dFdd)
        I1 = float(self.jvec @ x1 + (self.jbc['left'] @ (eqLp - eqLm) +
                                     self.jbc['right'] @ (eqRp - eqRm)) / (2 * eps))
        # --- even second-order source along the first-order path
        F2 = (self.residual(eps * x1, mat, TLp, TRp) + self.residual(-eps * x1, mat, TLm, TRm)) / (2 * eps ** 2)
        F2c = np.zeros_like(F2)                    # its contact-data part (theta rows only)
        F2c[:self.N] = -(self.contact_term(eqLp, eqRp) + self.contact_term(eqLm, eqRm)) / (2 * eps ** 2) / self._area_rep
        J2bc = float((self.jbc['left'] @ (eqLp + eqLm) + self.jbc['right'] @ (eqRp + eqRm)) / (2 * eps ** 2))
        # --- direct: A x2 = -F2 ; adjoint: A^T psi = j, I2 = -psi.F2 + J2bc
        x2 = lu.solve(-F2)
        I2_direct = float(self.jvec @ x2 + J2bc)
        psi = lu.solve(self.jvec, trans='T')
        contrib = -psi * F2
        contrib_bulk = -psi * (F2 - F2c)
        I2_adj = float(contrib.sum() + J2bc)
        fac = 200.0 * delta / I1
        density = (contrib_bulk[:self.N].reshape(self.nc, -1).sum(axis=1) + contrib_bulk[self.N:]) * fac
        contact_part = (float((-psi * F2c).sum()) + J2bc) * fac
        return dict(I1=I1, I2_direct=I2_direct, I2_adjoint=I2_adj, R=fac * I2_adj,
                    R_direct=fac * I2_direct, density=density, contact_part=contact_part,
                    x1=x1, psi=psi, lu=lu)

    # ------------------------------------------------------------------------------------
    def frozen_rhs(self, state, TL, TR):
        """Right-hand side of the frozen Phase 33 update with the correction off (scale 0)."""
        import Paper6_Phase36_Angular_Stability as p36
        m = self.mesh
        nxt, _ = p36.step_scaled(state, m, self.mat_frozen, TL, TR, scale=0.0, cfl=0.65)
        dt = 0.65 * m['dt_max']
        return (nxt - state) * m['L'] / (dt * m['v'][None, :, None])


# ========================================================================================
# 3. helpers
# ========================================================================================
def find_mesh(level, geom, mesh_root=None):
    """<mesh_root>/<level>/<geom>_mesh.npz if it exists, otherwise the archive copy."""
    for root in ([Path(mesh_root)] if mesh_root else []) + [ARCHIVE]:
        p = root / level / f'{geom}_mesh.npz'
        if p.exists():
            return p
    raise FileNotFoundError(f'no {geom}_mesh.npz for level {level} (looked in '
                            f'{mesh_root or "-"} and {ARCHIVE})')


def load_mesh(level, geom='left_direct', mesh_root=None):
    with np.load(find_mesh(level, geom, mesh_root), allow_pickle=False) as f:
        return f['nodes'].copy(), f['triangles'].copy()


def archived_state(level, geom, tag, bias):
    with np.load(ARCHIVE / level / f'{geom}_nd8_{tag}_{bias}_checkpoint.npz', allow_pickle=False) as f:
        return f['state'].copy()


def archived_result(level, geom, tag, bias):
    return json.loads((ARCHIVE / level / f'{geom}_nd8_{tag}_{bias}_result.json').read_text())


def state_to_x(disc, state, TL, TR):
    """Archived marching state -> unknown vector (frozen closure temperature)."""
    T, _, _, _ = disc.mat_frozen.temperature(state.mean(axis=2), TL, TR)
    return np.concatenate([state.ravel(), T - T0])


def gray_csv_text(kn, alpha):
    """Phase-16-format table, four IDENTICAL groups, constant C, linear Lambda(T).
    Byte-identical to p6_kernel.py so the Stage 1 and Stage 2a gray materials are the same."""
    lines = [CSV_HEADER]
    lam0 = kn * L_NM
    for T in TKNOTS:
        lam = lam0 * (1.0 + alpha * (T - 300.0) / DELTA)
        if lam <= 0:
            raise ValueError(f'Lambda({T} K) <= 0 for alpha={alpha}')
        C = C_TOT / 4.0
        k = 0.5 * C * V0 * lam * 1e-9
        tau = lam * 1e-9 / V0
        for g in (1, 2, 3, 4):
            row = (T, g, 0, C, C / tau, k, tau * 1e12, V0, lam, 0.25, 0.25, 0.25, lam, 0)
            lines.append(','.join(repr(float(x)) if isinstance(x, float) else str(x) for x in row))
    return '\n'.join(lines) + '\n'


def write_gray_zip(path, kn, alpha):
    data = gray_csv_text(kn, alpha).encode()
    info = zipfile.ZipInfo(CSV_NAME, date_time=(1980, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_STORED
    info.external_attr = 0o644 << 16
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as z:
        z.writestr(info, data)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.partial')
    tmp.write_bytes(buf.getvalue())
    os.replace(tmp, path)
    return path


def real_groups():
    """Kn_g, alpha_g (fractional MFP change 290 -> 310 K) and kappa_g(300 K) of silicon,
    from the frozen Material (identical definitions to p6_kernel.py)."""
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    m = Material(str(MATERIAL))
    lam300, lam290, lam310 = m.props(300.0)[1], m.props(290.0)[1], m.props(310.0)[1]
    return ([float(x) for x in lam300 / (L_NM * 1e-9)],
            [float(x) for x in (lam310 - lam290) / lam300],
            [float(x) for x in m.props(300.0)[3]])


def three_grid(phi, h):
    """Three-grid apparent order (fine, medium, coarse), same algorithm as Stage 0."""
    phi1, phi2, phi3 = phi
    h1, h2, h3 = h
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = phi2 - phi1, phi3 - phi2
    out = dict(r21=r21, r32=r32, eps21=e21, eps32=e32)
    if e21 == 0.0 or e32 == 0.0:
        out.update(s=0, p=None, phi_ext=None, gci_abs=None, passed=False, reason='zero increment')
        return out
    s = 1.0 if e32 / e21 > 0 else -1.0
    out['s'] = int(s)
    if s < 0:
        out.update(p=None, phi_ext=None, gci_abs=None, passed=False, reason='oscillatory')
        return out
    # signed fixed point (no outer absolute value): growing increments give p <= 0
    p, conv = 1.0, False
    for _ in range(500):
        p_new = (math.log(abs(e32 / e21)) + math.log((r21 ** p - s) / (r32 ** p - s))) / math.log(r21)
        if abs(p_new - p) < 1e-12:
            p, conv = p_new, True
            break
        p = p_new
    out['convergence_ratio'] = e21 / e32
    if not conv or p <= 0:
        out.update(p=None, p_signed=p if conv else None, phi_ext=None, gci_abs=None, passed=False,
                   reason='monotone divergence (increments grow under refinement)')
        return out
    rp = r21 ** p
    out.update(p=p, phi_ext=(rp * phi1 - phi2) / (rp - 1.0),
               gci_abs=GCI_SAFETY * abs(phi1 - phi2) / (rp - 1.0),
               passed=bool(P_MIN <= p <= P_MAX),
               reason='monotone, p inside window' if P_MIN <= p <= P_MAX else 'p outside window')
    return out


def check_frozen():
    bad = [r for r, e in FROZEN_SHA256.items() if sha256_file(BASE / r) != e]
    print(f'    {ok(not bad)}  {len(FROZEN_SHA256) - len(bad)}/{len(FROZEN_SHA256)} frozen files identical')
    return not bad


# ========================================================================================
# 4. selftest
# ========================================================================================
def cmd_selftest(args):
    print('=' * 78)
    print('SELFTEST p6_adjoint   python', sys.version.split()[0], ' numpy', np.__version__,
          ' scipy', __import__('scipy').__version__)
    print('=' * 78)
    print('\nT0  frozen sources and material')
    if not check_frozen():
        print('    -> STOP: a frozen file differs.')
        return 1
    all_ok = True
    t0 = time.monotonic()
    nodes, tri = load_mesh('G3', 'left_direct')
    disc = Discretisation(nodes, tri)
    mat = ChannelMaterial(disc.mat_frozen, 'full')
    print(f'\n    G3 left pore: {disc.nc} cells, {disc.N + disc.nc} unknowns  [{time.monotonic() - t0:.1f} s]')
    states = {b: archived_state('G3', 'left_direct', 'fct000', b) for b in ('forward', 'reverse')}
    biases = (('forward', 310.0, 290.0), ('reverse', 290.0, 310.0))

    # A0 Jacobian
    print('\nA0  analytic Jacobian vs central finite differences (archived forward state)')
    x = state_to_x(disc, states['forward'], 310.0, 290.0)
    A = disc.jacobian(x, mat, 310.0, 290.0)
    v = np.random.default_rng(2026).standard_normal(x.size)
    fd = (disc.residual(x + 1e-4 * v, mat, 310.0, 290.0) - disc.residual(x - 1e-4 * v, mat, 310.0, 290.0)) / 2e-4
    rel0 = float(np.max(np.abs(fd - A @ v)) / np.max(np.abs(fd)))
    all_ok &= rel0 < 1e-8
    print(f'    {ok(rel0 < 1e-8)}  max|FD - J v| / max|FD| = {rel0:.1e}')

    # A1 residual = frozen update
    print('\nA1  residual = frozen Phase 33 update with the flux correction off (archived G3 upwind states)')
    for bias, TL, TR in biases:
        st = states[bias]
        x = state_to_x(disc, st, TL, TR)
        F = disc.residual(x, mat, TL, TR)
        mine = F[:disc.N].reshape(st.shape)
        frozen = disc.frozen_rhs(st, TL, TR)
        scale = float(np.max(np.abs(disc.Tr @ st.ravel() / disc._area_rep)))
        err = float(np.max(np.abs(mine - frozen)))
        good = err <= 1e-10 * scale
        all_ok &= good
        print(f'    {ok(good)}  {bias:7s} max|mine - frozen| = {err:.2e}  (transport scale {scale:.2e}); '
              f'archived state: max|F1| {np.max(np.abs(frozen)):.1e}, max|F2 closure| {np.max(np.abs(F[disc.N:])):.1e}')

    # A2 Newton vs archived marching
    print('\nA2  Newton steady state vs archived marching result (G3 upwind)')
    ks = {}
    for bias, TL, TR in biases:
        t1 = time.monotonic()
        x, k, info = disc.newton(mat, TL, TR)
        rec = archived_result('G3', 'left_direct', 'fct000', bias)
        tol = max(1e-6, 10 * rec['contact_flux_mismatch'])
        rel = abs(k - rec['k_W_mK']) / rec['k_W_mK']
        good = rel <= tol and info['converged']
        all_ok &= good
        ks[bias] = k
        dth = float(np.max(np.abs(x[:disc.N] - states[bias].ravel())))
        print(f'    {ok(good)}  {bias:7s} k = {k:.10f}   archived {rec["k_W_mK"]:.10f}   rel.diff {rel:.1e} '
              f'(tolerance {tol:.1e})')
        print(f'          Newton iterations {len(info["history"]) - 1}, max|F| {info["history"][-1]:.1e} '
              f'(start {info["fref"]:.1e}); max|theta - archived| = {dth:.1e} K  [{time.monotonic() - t1:.1f} s]')
    R_newton = signed_R(ks['forward'], ks['reverse'])
    rf, rr = (archived_result('G3', 'left_direct', 'fct000', b)['k_W_mK'] for b in ('forward', 'reverse'))
    print(f'          R(Newton) = {R_newton:+.9f} %    R(archived marching) = {signed_R(rf, rr):+.9f} %')

    # A3/A4 second order
    print('\nA3  second-order R vs Newton     A4  adjoint = direct; density + contact part = R')
    t1 = time.monotonic()
    so = disc.second_order(mat)
    rel3 = abs(so['R'] - R_newton) / abs(R_newton)
    rel4 = abs(so['I2_adjoint'] - so['I2_direct']) / abs(so['I2_direct'])
    dsum = abs(so['density'].sum() + so['contact_part'] - so['R'])
    good3, good4 = rel3 <= 0.05, (rel4 < 1e-8 and dsum < 1e-10 * max(1.0, abs(so['R'])))
    all_ok &= good3 and good4
    print(f'    {ok(good3)}  R(2nd order) = {so["R"]:+.9f} %   R(Newton) = {R_newton:+.9f} %   '
          f'difference {100 * rel3:.2f} % of R  [{time.monotonic() - t1:.1f} s]')
    print(f'    {ok(good4)}  adjoint vs direct I2: rel {rel4:.1e};  density sum + contact part - R = {dsum:.1e}')
    kmean = 0.5 * (ks['forward'] + ks['reverse'])
    print(f'          linear-response k = {so["I1"]:.9f}  vs (kF + kR)/2 = {kmean:.9f}  '
          f'(rel {abs(so["I1"] - kmean) / kmean:.1e});  contact part of R = {so["contact_part"]:+.3e} %')

    # A5 channels
    print('\nA5  channels: MFP + heat capacity = full;  sum over groups of the MFP channel = MFP')
    lu = so['lu']
    Rl = disc.second_order(ChannelMaterial(disc.mat_frozen, 'lambda_only'), lu=lu)['R']
    Rc = disc.second_order(ChannelMaterial(disc.mat_frozen, 'C_only'), lu=lu)['R']
    Rg = [disc.second_order(ChannelMaterial(disc.mat_frozen, f'lambda_g{g}'), lu=lu)['R'] for g in (1, 2, 3, 4)]
    e5a = abs(Rl + Rc - so['R']) / abs(so['R'])
    e5b = abs(sum(Rg) - Rl) / abs(Rl)
    good5 = e5a < 1e-6 and e5b < 1e-6
    all_ok &= good5
    print(f'    {ok(good5)}  R_MFP = {Rl:+.9f} %   R_C = {Rc:+.9f} %   (sum - full)/full = {e5a:.1e}')
    print('          R_MFP by group: ' + '  '.join(f'g{g + 1} {Rg[g]:+.6f}' for g in range(4)) +
          f'   (sum - R_MFP)/R_MFP = {e5b:.1e}')

    # A6 eps
    print('\nA6  step of the even second difference: eps = 0.1 K vs 0.01 K')
    R01 = disc.second_order(mat, eps=0.1, lu=lu)['R']
    rel6 = abs(R01 - so['R']) / abs(so['R'])
    all_ok &= rel6 < 1e-4
    print(f'    {ok(rel6 < 1e-4)}  R(0.1) = {R01:+.12f} %   R(0.01) = {so["R"]:+.12f} %   rel {rel6:.1e}')

    # A2b chord iterations (used by maps/kernel on fine meshes) = full Newton
    print('\nA2b chord iterations with the 300 K factorisation (used by maps/kernel) = full Newton')
    for bias, TL, TR in biases:
        _, kc, ic = disc.newton(mat, TL, TR, x0=(TL - TR) * so['x1'], lu0=lu)
        relc = abs(kc - ks[bias]) / ks[bias]
        good = relc < 1e-10 and ic['converged']
        all_ok &= good
        print(f'    {ok(good)}  {bias:7s} k(chord) = {kc:.12f}  k(Newton) = {ks[bias]:.12f}  rel {relc:.1e}  '
              f'({len(ic["history"]) - 1} iterations, {ic["factorisations"]} new factorisations)')

    # A7 gray null
    print('\nA7  gray material without any temperature dependence (alpha = 0, constant C)')
    gz = write_gray_zip(WORK / 'selftest' / 'gray_kn0.3_a+0.00.zip', 0.3, 0.0)
    dg = Discretisation(nodes, tri, material_zip=gz)
    R0 = dg.second_order(ChannelMaterial(dg.mat_frozen, 'full'))['R']
    all_ok &= abs(R0) < 1e-10
    print(f'    {ok(abs(R0) < 1e-10)}  R = {R0:+.2e} %')

    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)',
          f'  [{time.monotonic() - t0:.0f} s]')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# 5. maps (silicon)
# ========================================================================================
def solve_silicon(level, geom, mesh_root):
    """All silicon quantities for one mesh: Newton pair, second order, channels, density."""
    t1 = time.monotonic()
    nodes, tri = load_mesh(level, geom, mesh_root)
    disc = Discretisation(nodes, tri)
    mat = ChannelMaterial(disc.mat_frozen, 'full')
    so = disc.second_order(mat)
    lu = so['lu']
    ch = {}
    for mode in ('lambda_only', 'C_only', 'lambda_g1', 'lambda_g2', 'lambda_g3', 'lambda_g4'):
        r = disc.second_order(ChannelMaterial(disc.mat_frozen, mode), lu=lu)
        ch[mode] = r
    _, kf, inf_f = disc.newton(mat, 310.0, 290.0, x0=DELTA * so['x1'], lu0=lu)
    _, kr, inf_r = disc.newton(mat, 290.0, 310.0, x0=-DELTA * so['x1'], lu0=lu)
    row = dict(level=level, geometry=geom, cells=int(disc.nc), h=disc.h,
               kF=kf, kR=kr, R_newton=signed_R(kf, kr), newton_converged=bool(inf_f['converged'] and inf_r['converged']),
               k_linear=so['I1'], R_2nd=so['R'], R_MFP=ch['lambda_only']['R'], R_C=ch['C_only']['R'],
               R_MFP_g1=ch['lambda_g1']['R'], R_MFP_g2=ch['lambda_g2']['R'],
               R_MFP_g3=ch['lambda_g3']['R'], R_MFP_g4=ch['lambda_g4']['R'],
               contact_part=so['contact_part'], contact_part_C=ch['C_only']['contact_part'],
               seconds=round(time.monotonic() - t1, 1))
    fields = dict(nodes=nodes, triangles=tri, area=disc.area, centers=disc.centers,
                  density=so['density'], density_MFP=ch['lambda_only']['density'],
                  density_C=ch['C_only']['density'])
    return row, fields


def cmd_maps(args):
    out = WORK / 'maps'
    out.mkdir(parents=True, exist_ok=True)
    print('=' * 78)
    print('MAPS  levels', ' '.join(args.levels), ' mesh root', args.mesh_root or '(archive)')
    print('=' * 78)
    if not check_frozen():
        return 1
    rows, store = [], {}
    for level in args.levels:
        for geom in ('left_direct', 'center_direct'):
            row, fields = solve_silicon(level, geom, args.mesh_root)
            rows.append(row)
            store[(level, geom)] = fields
            np.savez_compressed(out / f'fields_{level}_{geom}.npz', **fields)
            print(f'{level:4s} {geom:13s} cells {row["cells"]:6d}  R_Newton {row["R_newton"]:+.6f} %  '
                  f'R_2nd {row["R_2nd"]:+.6f} %  (MFP {row["R_MFP"]:+.6f}, C {row["R_C"]:+.6f}, '
                  f'contacts {row["contact_part"]:+.1e})  [{row["seconds"]} s]', flush=True)
            # write after every mesh so that an interruption keeps what is done
            (out / 'maps_summary.json').write_text(json.dumps(rows, indent=2))
    with open(out / 'maps_summary.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # per-group shares of the MFP channel (finest level, left pore)
    fin = [r for r in rows if r['geometry'] == 'left_direct'][-1]
    print(f'\nMFP channel by group ({fin["level"]}, left pore): ' + '  '.join(
        f'g{g} {100 * fin[f"R_MFP_g{g}"] / fin["R_MFP"]:6.1f} %' for g in (1, 2, 3, 4)) +
        f'   | MFP share of R {100 * fin["R_MFP"] / fin["R_2nd"]:.1f} %, heat-capacity share '
        f'{100 * fin["R_C"] / fin["R_2nd"]:.1f} %')

    # upwind three-grid analysis on the three finest left-pore levels
    left = sorted([r for r in rows if r['geometry'] == 'left_direct'], key=lambda r: r['h'])
    tg = {}
    if len(left) >= 3:
        print('\nUpwind three-grid analysis (left pore; fine, medium, coarse = '
              f'{left[0]["level"]}, {left[1]["level"]}, {left[2]["level"]})')
        for key in ('R_newton', 'R_2nd', 'R_MFP', 'R_C'):
            res = three_grid([left[i][key] for i in range(3)], [left[i]['h'] for i in range(3)])
            tg[key] = res
            if res['p'] is not None:
                print(f'    {key:8s} p = {res["p"]:.3f}  extrapolated {res["phi_ext"]:+.6f} %  '
                      f'GCI {res["gci_abs"]:.2e}  -> {res["reason"]}')
            else:
                print(f'    {key:8s} {res["reason"]}')
        (out / 'maps_three_grid.json').write_text(json.dumps(tg, indent=2))

    finest = left[0]['level']
    make_density_figure(store, finest, out)
    make_channel_figure(store, finest, out)
    print(f'\nWritten in {out}: maps_summary.json/.csv, fields_*.npz, '
          'Fig_density_map.pdf/.png, Fig_density_channels.pdf/.png' + (', maps_three_grid.json' if tg else ''))
    return 0


def _style():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 7.5, 'pdf.fonttype': 42,
                         'axes.linewidth': 0.7})
    return plt


def _map(ax, fields, values, norm, title):
    nodes, tri = fields['nodes'], fields['triangles']
    tp = ax.tripcolor(nodes[:, 0], nodes[:, 1], tri, facecolors=values, cmap='RdBu_r',
                      norm=norm, edgecolors='none', rasterized=True)
    ax.set_aspect('equal'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel('$x/L$'); ax.set_title(title, loc='left', fontsize=8)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    return tp


def _cumulative(fields, key='density', nb=200):
    """R(x) = sum of the cell densities with centre x_c < x (percent)."""
    xc, r = fields['centers'][:, 0], fields[key]
    order = np.argsort(xc)
    return xc[order], np.cumsum(r[order])


def make_density_figure(store, level, out):
    from matplotlib.colors import TwoSlopeNorm
    plt = _style()
    mm = 1 / 25.4
    fl, fc = store[(level, 'left_direct')], store[(level, 'center_direct')]
    dl, dc = fl['density'] / fl['area'], fc['density'] / fc['area']
    vmax = max(float(np.percentile(np.abs(dl), 99.0)), float(np.percentile(np.abs(dc), 99.0)))
    norm = TwoSlopeNorm(vcenter=0.0, vmin=-vmax, vmax=vmax)
    fig = plt.figure(figsize=(140 * mm, 52 * mm), layout='constrained')
    gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 0.06, 0.10, 1.45])
    a1, a2, cax, a3 = (fig.add_subplot(gs[0, i]) for i in (0, 1, 2, 4))
    _map(a1, fl, dl, norm, '(a) off-centre pore')
    tp = _map(a2, fc, dc, norm, '(b) centred pore')
    a1.set_ylabel('$y/L$'); a2.set_yticklabels([])
    cb = fig.colorbar(tp, cax=cax)
    cb.set_label('density (% per $L^2$)')
    for f, lab, ls in ((fl, 'off-centre', '-'), (fc, 'centred', '--')):
        x, c = _cumulative(f)
        a3.plot(x, c, ls, color='#1f4e79' if ls == '-' else '#b45309', lw=1.1,
                label=f'{lab}: {c[-1]:+.3f} %')
    a3.axhline(0, color='0.6', lw=0.5)
    a3.set_xlabel('$x/L$')
    a3.set_ylabel(r'cumulative $R(x)$ (%)')
    a3.set_title('(c) running sum', loc='left', fontsize=8)
    a3.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, 0.97), fontsize=6.8,
              handlelength=1.3, borderaxespad=0.2)
    a3.set_ylim(top=0.45)
    fig.savefig(out / 'Fig_density_map.pdf', dpi=600)
    fig.savefig(out / 'Fig_density_map.png', dpi=300)
    plt.close(fig)


def make_channel_figure(store, level, out):
    from matplotlib.colors import TwoSlopeNorm
    plt = _style()
    mm = 1 / 25.4
    fl = store[(level, 'left_direct')]
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 58 * mm), layout='constrained')
    for a, key, title in zip(ax, ('density_MFP', 'density_C'),
                             ('(a) mean-free-path channel', '(b) heat-capacity channel')):
        d = fl[key] / fl['area']
        vmax = float(np.percentile(np.abs(d), 99.0)) or 1.0
        tp = _map(a, fl, d, TwoSlopeNorm(vcenter=0.0, vmin=-vmax, vmax=vmax), title)
        a.set_ylabel('$y/L$')
        cb = fig.colorbar(tp, ax=a, shrink=0.9)
        cb.set_label('% per $L^2$')
    fig.savefig(out / 'Fig_density_channels.pdf', dpi=600)
    fig.savefig(out / 'Fig_density_channels.png', dpi=300)
    plt.close(fig)


# ========================================================================================
# 6. gray kernel K(Kn)
# ========================================================================================
def cmd_kernel(args):
    out = WORK / 'kernel'
    out.mkdir(parents=True, exist_ok=True)
    print('=' * 78)
    print('KERNEL  gray K(Kn) = R/alpha by the second-order route, alpha =', ALPHA_GRAY)
    print('=' * 78)
    if not check_frozen():
        return 1
    kn_g, alpha_g, kappa_g = real_groups()
    grid = []                     # dense log grid + the Stage 1 points + the exact silicon Kn_g
    for kn in [round(float(k), 6) for k in np.logspace(-1.5, 3.0, 28)] + \
            [0.05, 0.10, 0.30, 0.50, 2.0, 20.0, 1000.0] + kn_g:
        if all(abs(kn - g) > 1e-9 * max(1.0, kn) for g in grid):
            grid.append(kn)
    grid.sort()
    rows = []
    for level in args.levels:
        nodes, tri = load_mesh(level, 'left_direct', args.mesh_root)
        for kn in grid:
            t1 = time.monotonic()
            gz = write_gray_zip(WORK / 'kernel' / 'materials' / f'gray_kn{kn:.6g}_a{ALPHA_GRAY:+.2f}.zip',
                                kn, ALPHA_GRAY)
            d = Discretisation(nodes, tri, material_zip=gz)
            so = d.second_order(ChannelMaterial(d.mat_frozen, 'full'))
            kbulk = 0.5 * C_TOT * V0 * kn * L_NM * 1e-9
            hmax = math.sqrt(2.0 * float(d.area.max()))       # largest cell edge (units of L)
            row = dict(level=level, kn=kn, R_2nd=so['R'], K=so['R'] / ALPHA_GRAY,
                       S=so['I1'] / kbulk, k_linear=so['I1'], lam_over_hmax=kn / hmax,
                       resolved=bool(kn >= 2.0 * hmax), seconds=round(time.monotonic() - t1, 1))
            if level == args.levels[0] and any(abs(kn - c) < 1e-9 for c in args.newton_kn):
                m = ChannelMaterial(d.mat_frozen, 'full')
                _, kf, _ = d.newton(m, 310.0, 290.0, x0=DELTA * so['x1'], lu0=so['lu'])
                _, kr, _ = d.newton(m, 290.0, 310.0, x0=-DELTA * so['x1'], lu0=so['lu'])
                row.update(kF_newton=kf, kR_newton=kr, R_newton=signed_R(kf, kr),
                           K_newton=signed_R(kf, kr) / ALPHA_GRAY)
            rows.append(row)
            extra = f'   Newton K {row["K_newton"]:+.5f}' if 'K_newton' in row else ''
            flag = '' if row['resolved'] else '   * Lambda < 2 h_max: under-resolved, upwind not reliable'
            print(f'{level} Kn {kn:10.5g}  K {row["K"]:+.5f}  S {row["S"]:.5f}{extra}  [{row["seconds"]} s]{flag}',
                  flush=True)
            (out / 'kernel_adjoint.json').write_text(json.dumps(rows, indent=2))
    keys = ['level', 'kn', 'R_2nd', 'K', 'S', 'k_linear', 'lam_over_hmax', 'resolved',
            'R_newton', 'K_newton', 'seconds']
    with open(out / 'kernel_adjoint.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)

    # superposition test on the first level: independent channels vs coupled silicon
    lev = args.levels[0]
    need = [next(r for r in rows if r['level'] == lev and abs(r['kn'] - k) < 1e-12) for k in kn_g]
    w = [kappa_g[g] * need[g]['S'] for g in range(4)]
    contrib = [w[g] * alpha_g[g] * need[g]['K'] for g in range(4)]
    R_pred = sum(contrib) / sum(w)
    nodes, tri = load_mesh(lev, 'left_direct', args.mesh_root)
    ds = Discretisation(nodes, tri)
    so = ds.second_order(ChannelMaterial(ds.mat_frozen, 'full'))
    R_mfp = ds.second_order(ChannelMaterial(ds.mat_frozen, 'lambda_only'), lu=so['lu'])['R']
    R_g = [ds.second_order(ChannelMaterial(ds.mat_frozen, f'lambda_g{g}'), lu=so['lu'])['R'] for g in (1, 2, 3, 4)]
    print(f'\nSuperposition test ({lev}, upwind, second order)')
    for g in range(4):
        print(f'    group {g + 1}: Kn {kn_g[g]:8.4g}  alpha {alpha_g[g]:+.4f}  S {need[g]["S"]:.4f}  '
              f'K {need[g]["K"]:+.4f}   independent {contrib[g] / sum(w):+.6f} %   coupled {R_g[g]:+.6f} %')
    print(f'    R_pred (independent channels) = {R_pred:+.6f} %')
    print(f'    R_MFP (coupled, MFP channel)   = {R_mfp:+.6f} %   ratio pred/coupled {R_pred / R_mfp:.4f}')
    print(f'    R_full (coupled, both channels) = {so["R"]:+.6f} %   ratio pred/full    {R_pred / so["R"]:.4f}')
    summary = dict(level=lev, kn_g=kn_g, alpha_g=alpha_g, kappa_g=kappa_g,
                   independent=[c / sum(w) for c in contrib], coupled_by_group=R_g,
                   R_pred=R_pred, R_MFP_coupled=R_mfp, R_full_coupled=so['R'])
    (out / 'kernel_superposition.json').write_text(json.dumps(summary, indent=2))
    make_kernel_figure(rows, args, kn_g, out)
    print(f'\nWritten in {out}: kernel_adjoint.json/.csv, kernel_superposition.json, Fig_kernel_adjoint.pdf/.png')
    return 0


def make_kernel_figure(rows, args, kn_g, out):
    plt = _style()
    mm = 1 / 25.4
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 55 * mm), layout='constrained')
    colors = {args.levels[0]: '#1f4e79'}
    for i, lev in enumerate(args.levels):
        rr = sorted([r for r in rows if r['level'] == lev], key=lambda r: r['kn'])
        c = colors.get(lev, ['#047857', '#7c3aed', '#b45309'][i % 3])
        ax[0].plot([r['kn'] for r in rr], [r['K'] for r in rr], '-', color=c, lw=1.1, label=f'{lev} 2nd order')
        ax[1].plot([r['kn'] for r in rr], [r['S'] for r in rr], '-', color=c, lw=1.1, label=lev)
        nr = [r for r in rr if 'K_newton' in r]
        if nr:
            ax[0].plot([r['kn'] for r in nr], [r['K_newton'] for r in nr], 'o', mfc='none', mec=c, ms=4,
                       label=f'{lev} Newton')
    if args.stage1_csv and Path(args.stage1_csv).exists():
        with open(args.stage1_csv) as f:
            st = [r for r in csv.DictReader(f) if r.get('K') not in (None, '', 'None')
                  and r.get('mesh') == 'G3' and r.get('kind') == 'scan']
        ax[0].plot([float(r['kn']) for r in st], [float(r['K']) for r in st], 's', ms=3.5, color='#b45309',
                   label='G3 FCT 0.15 (Stage 1)')
    for k in kn_g:
        for a in ax:
            a.axvline(k, color='0.75', lw=0.5, ls=':')
    # shade the Kn range that is under-resolved even on the finest level shown
    hmax = {r['level']: r['kn'] / r['lam_over_hmax'] for r in rows}      # largest edge per level
    finest = min(hmax, key=hmax.get)
    if min(r['kn'] for r in rows) < 2.0 * hmax[finest]:
        for i, a in enumerate(ax):
            a.axvspan(min(r['kn'] for r in rows) * 0.9, 2.0 * hmax[finest], color='0.92', zorder=0, lw=0,
                      label=f'$\\Lambda < 2h_{{\\max}}$ on {finest}\n(under-resolved)' if i == 1 else None)
        ax[1].legend(frameon=False, fontsize=6.8, loc='upper right')
    ax[0].axhline(0, color='0.6', lw=0.5)
    for a in ax:
        a.set_xscale('log'); a.set_xlabel('Kn = $\\Lambda/L$')
    ax[0].set_ylabel('$K = R/\\alpha$ (%)')
    ax[1].set_ylabel('$S = \\kappa_{\\rm eff}/\\kappa_{\\rm bulk}$')
    ax[1].set_yscale('log')
    ax[0].set_title('(a) gray rectification kernel (upwind)', loc='left', fontsize=8)
    ax[1].set_title('(b) conductance suppression', loc='left', fontsize=8)
    ax[0].legend(frameon=False, fontsize=6.8, loc='lower right')
    fig.savefig(out / 'Fig_kernel_adjoint.pdf', dpi=600)
    fig.savefig(out / 'Fig_kernel_adjoint.png', dpi=300)
    plt.close(fig)


# ========================================================================================
def main():
    ap = argparse.ArgumentParser(description='Paper 6 Stage 2a: Newton, second order, adjoint maps, kernel.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('selftest')
    m = sub.add_parser('maps')
    m.add_argument('--levels', nargs='+', default=['G2', 'G3', 'G4'])
    m.add_argument('--mesh-root', default=None,
                   help='folder with <level>/<geom>_mesh.npz (e.g. the Stage 0 work/meshes); '
                        'levels not found there are taken from the archive')
    k = sub.add_parser('kernel')
    k.add_argument('--levels', nargs='+', default=['G3', 'G4'])
    k.add_argument('--mesh-root', default=None)
    k.add_argument('--newton-kn', nargs='*', type=float, default=[0.1, 0.3, 2.0, 20.0])
    k.add_argument('--stage1-csv', default=None, help='work/summary/kernel_table.csv of p6_kernel')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'maps': cmd_maps, 'kernel': cmd_kernel}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
