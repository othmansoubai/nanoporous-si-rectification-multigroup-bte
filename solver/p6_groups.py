#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_groups.py  --  Paper 6: is the silicon phonon spectrum resolved?  Four groups against
                  finer groupings, solved with the same discretisation (version 2)
=========================================================================================

WHY
    Every silicon result of Paper 6 so far uses four phonon groups, each carrying one quarter of
    the bulk conductivity (Phase 15/16 rule: modes sorted by mean free path |v| tau, cut at the
    quartiles of the cumulative conductivity). A referee will ask whether four groups are enough.
    Claude's local tests (20 November 2026, own rebuild of the mode tables, NOT thesis numbers)
    showed that they are not, and why:
      - with 8 / 16 / 32 conductivity-quantile groups, R at 300 K and 30 nm falls from 0.177 %
        to 0.138 / 0.110 / 0.098 % and kappa_eff from 20.3 to 16.7 / 14.8 / 13.9 W/mK (G5c);
      - the whole change comes from the FIRST quartile (shortest mean free paths). It holds 88 %
        of the heat capacity but 25 % of the conductivity, spread over 0.1-90 nm, and the
        reduction gives it one effective MFP (15.5 nm). Splitting the other quartiles changes
        nothing;
      - refining by conductivity quantiles converges slowly and not monotonically (with 256
        groups the first group still holds 33 % of the heat capacity);
      - groups made of equal bins in log(MFP) converge fast: 2 / 4 / 8 / 16 bins per decade give
        R = 0.1103 / 0.1062 / 0.1052 / 0.1050 % and kappa_eff = 14.04 / 13.53 / 13.39 / 13.36
        W/mK (G3, 300 K, 30 nm).
    This script makes these statements thesis numbers on the production meshes, under rules
    fixed before any run.

THE GROUPINGS (schemes)
    q4      the four-group model of the paper (frozen Phase 15/16 rule; rule N0 ties it to the
            temperature-map materials). Its results are the phase A values of the temperature map.
    q8, q16 the same rule with cuts at j/8, j/16 (the direct referee question: "more groups").
    log2, log4, log8, log16
            bins of equal width in log10(MFP), B = 2, 4, 8, 16 bins per decade, edges at
            10^(j/B) nm (j integer; the same edges at every temperature), MFP = |v| tau at T_m.
            Modes with zero conductivity are placed by the same edges. A bin whose share of
            kappa_x is below 1e-5 is merged into the next bin (the last one into the previous).
    In every scheme the group moments are the Phase 16 definitions (C, collision rate W,
    kappa_x, tau_eff = C/W, v_eff = sqrt(2 kappa_x/(C tau_eff)), Lambda = v_eff tau_eff) on the
    five temperature knots T_m - 50 ... T_m + 50, exactly as for the four groups.

THE SOLVER
    The equations, residual, Newton/chord iteration and second-order/adjoint formulas are the
    frozen ones. The full Jacobian is factorised group by group (p6_fastsolve.py: Schur
    complement on the collision temperature, GMRES), so the memory grows linearly with the
    number of groups. Rules F0 tie it to the frozen direct solver.

CASES (fixed 20 November 2026)
    T_m = 150, 300, 700 K; three sizes each:
        150 K: 30, 100, 300 nm     300 K: 10, 30, 100 nm     700 K: 5, 10, 30 nm
    reference design x_p = 0.35 L, r = 0.18 L, bias T_m +/- 10 K, mesh levels G5c and G6c,
    first-order two-level h -> 0 (rule E). Schemes q8, q16, log2, log4, log8, log16 at all nine
    points on both levels (108 runs); q4 = phase A.

RESOLUTION (rule E, restated for many groups)
    A level enters the h -> 0 value only if the groups with Lambda_g < 2 h_max L carry at most
    2 % of kappa_x ("unresolved share"). For q4 this is the old rule (group 1 carries 25 %).
    Groups below the mesh scale that carry heat capacity but almost no conductivity (the shortest
    log bins) are allowed: the local tests found the same G3 -> G5c change with and without them.

PRE-REGISTERED RULES (fixed 20 November 2026, before any production run)
    N0  (machine checks, must pass before anything is run)
        a  q4 grouping = the frozen rule (p6_tempmap.mode_groups), mode for mode, at 150/300/700 K;
        b  q4 table = the temperature-map table built on this machine, character for character;
           and = your archived Si_Tm<T>_tm.zip (written on Colab on 12 November): the columns the
           solver reads character for character, the four diagnostic fraction columns within
           1e-12 relative (their sums depend on the CPU's summation order: 1 ulp found locally);
        c  the N-generic material class with the q4 file = the frozen class (difference 0);
        d  the N-generic DIRECT solver: R(G3 archived, 100 nm) = +0.110267053 % within 2e-9;
        e  the FAST solver reproduces the phase A value at 300 K, 30 nm, G5c within 1e-5 relative.
    N1  q8, q16: each group carries 1/N of kappa_x within one mode; every scheme conserves the
        totals C and kappa_x of q4 within 1e-12; every group of every scheme has a kappa_x share
        >= 1e-5 and finite, positive moments.
    F0  (the fast solver)
        a  R(G3 archived, 100 nm, frozen material) = +0.110267053 % within 2e-9;
        b  fast = direct for q8 (G3 mesh, 300 K, 30 nm): R, k_linear, kF, kR within 1e-9 relative;
        c  split invariance: every group of the frozen material copied twice with C, W, kappa
           halved (the same physics with 8 groups) gives the same R within 1e-10 relative.
    NB  (is the spectrum resolved?) with h -> 0 values:
            |R_log16 / R_log8 - 1| <= 1 %  and  |k_log16 / k_log8 - 1| <= 1 %  at all nine points
        ->  "log8 is converged"; the converged values are the log8 values with the log8-log16
        difference as their spectral uncertainty. Otherwise the largest difference is reported
        and log16 is used.
    NQ  (the error of the four-group model) R_q4 / R_conv - 1 and k_q4 / k_conv - 1 at the nine
        points, R_conv and k_conv from rule NB. Reported, not judged.
    NG  (the original question) |R_q8 / R_q4 - 1| <= 5 % at all nine points -> "four groups
        suffice". Reported with q16 as well.
    Reported, not judged: the independent-channel estimate (command spectral) with every mode as
    its own channel, and its ratio to the coupled converged values (c_R, c_k).

USAGE (inside the p6_tempmap folder; p6_fastsolve.py and reference/ next to this script)
    on the machine with the mode tables (work/phononinfo, from p6_alma.py; Colab as on 12 Nov):
        python p6_groups.py selftest              # N0, N1, F0  (~3 min, < 2 GB)
        python p6_groups.py materials             # all schemes at 150, 300, 700 K (~1 min)
        python p6_groups.py spectral              # independent-channel map, all 12 T_m (~2 min)
    on the run machine (needs work/materials_groups, the meshes and work/tempmap/tm*_tm_G*.json):
        python p6_groups.py selftest --solver-only    # N0c-e, F0 (~2 min)
        python p6_groups.py run --part 1/4            # parallel processes: --part 1/4 ... 4/4
        python p6_groups.py summary                   # rules NB, NQ, NG; groups_summary.json/.csv
    Optional: --schemes log8 log16 (only these), --levels G5c (only this level).
    Cost per case measured locally (2 cores): q16 G5c 75 s / 1.2 GB; log8 G5c 150-215 s / 2.9 GB,
    log8 G6c 475 s / 5.6 GB; log16 about 2x log8 (G6c ~16 min, ~11 GB). All 108 runs: about 7-8 h
    of one process, so 4 processes (MARWAN job: 8 cores, 56 GB) finish in about 2-2.5 h.

Prepared with Claude for O. Soubai, 20 November 2026. Replaces version 1 of this script (never
run by Othman). Every number in the results comes from running it.
"""

import argparse
import hashlib
import io
import json
import math
import sys
import time
import zipfile
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_tempmap as tm                                              # noqa: E402
import p6_adjoint as pa                                              # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_fastsolve as fs                                            # noqa: E402
import Paper6_Phase28_Gmsh_Linear_BTE as p28                         # noqa: E402
import Paper6_Phase33_Temperature_Dependent_FCT as p33               # noqa: E402
import Paper6_Phase38_Direct_Gmsh_Research as p38                    # noqa: E402

FrozenMaterial = p33.Material                 # kept before any patch (rule N0c compares against it)

MATS_N = BASE / 'work' / 'materials_groups'
WORK_N = BASE / 'work' / 'groups'
TMS = [150, 300, 700]
CASES = {150: [30.0, 100.0, 300.0], 300: [10.0, 30.0, 100.0], 700: [5.0, 10.0, 30.0]}
LEVELS = ['G5c', 'G6c']
SCHEMES = ['q8', 'q16', 'log2', 'log4', 'log8', 'log16']          # run; q4 comes from phase A
ALL_SCHEMES = ['q4'] + SCHEMES
COST = {'q8': 1, 'q16': 2, 'log2': 0.5, 'log4': 3, 'log8': 6, 'log16': 12}   # relative, for --part
NB_LIMIT, NG_LIMIT, UNRESOLVED_LIMIT, SHARE_FLOOR = 0.01, 0.05, 0.02, 1e-5
KERNEL_FILE = BASE / 'reference' / 'kernel_adjoint_G5cG6c.csv'
KERNEL_MD5 = 'ee87b7bd0a107d3a8f5d067fb5972ea6'
R_G3_ARCHIVED = 0.110267053
TM_ALL, L_ALL = tm.TM_ALL, tm.L_ALL
L_FINE = np.logspace(math.log10(2.0), math.log10(2000.0), 241)


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. groupings
# ========================================================================================
def mode_moments(m):
    """kappa_x per mode and MFP = |v| tau (nm), as in p6_tempmap.mode_groups."""
    k = m['C'] * m['tau'] * m['v'][:, 0] ** 2
    mfp = np.linalg.norm(m['v'], axis=1) * m['tau'] * 1e9
    return k, mfp


def groups_quantile(m, N):
    """Phase 15/16 rule with cuts at j/N (for N = 4 line for line p6_tempmap.mode_groups).
    For large N two cuts can coincide or a segment can carry almost nothing (one mode carries up
    to ~2 % of kappa_x in the 32^3 table); such segments are merged (never for N <= 32)."""
    k, mfp = mode_moments(m)
    idx = np.flatnonzero((k > 0) & (mfp > 0))
    order = idx[np.argsort(mfp[idx], kind='mergesort')]
    cum = np.cumsum(k[order]) / k[order].sum()
    cuts = [int(np.searchsorted(cum, j / N, side='left')) + 1 for j in range(1, N)]
    cuts = sorted(set(c for c in cuts if 0 < c < len(order)))
    kk = k[order]
    while True:
        edges = [0, *cuts, len(order)]
        share = np.array([kk[a:b].sum() for a, b in zip(edges[:-1], edges[1:])]) / kk.sum()
        bad = np.flatnonzero(share < 1e-3 / N)
        if len(bad) == 0 or not cuts:
            break
        j = int(bad[0])
        cuts.pop(j - 1 if j > 0 else 0)
    groups = np.zeros(len(k), np.int64)
    for j, (a, b) in enumerate(zip(edges[:-1], edges[1:]), 1):
        groups[order[a:b]] = j
    thresholds = [float(mfp[order[c - 1]]) for c in cuts]
    inactive = groups == 0
    groups[inactive] = np.searchsorted(thresholds, mfp[inactive], side='right') + 1
    return groups, thresholds


def groups_logbins(m, B):
    """Equal bins in log10(MFP): edges 10^(j/B) nm; bins with < 1e-5 of kappa_x merged upward."""
    k, mfp = mode_moments(m)
    act = (k > 0) & (mfp > 0)
    lo, hi = np.log10(mfp[act].min()), np.log10(mfp[act].max())
    inner = list(10.0 ** (np.arange(math.floor(lo * B) + 1, math.ceil(hi * B)) / B))
    while True:
        grp = np.searchsorted(inner, mfp, side='right')
        share = np.bincount(grp, weights=k, minlength=len(inner) + 1) / k.sum()
        bad = np.flatnonzero(share < SHARE_FLOOR)
        if len(bad) == 0:
            break
        j = int(bad[0])
        inner.pop(j if j < len(inner) else j - 1)
    return (grp + 1).astype(np.int64), [float(x) for x in inner]


def groups_for(m, scheme):
    if scheme.startswith('q'):
        return groups_quantile(m, int(scheme[1:]))
    if scheme.startswith('log'):
        return groups_logbins(m, int(scheme[3:]))
    raise ValueError(f'unknown scheme {scheme}')


def group_rows_n(T_true, m, groups, N):
    """The Phase 16 rows (same definitions as p6_tempmap.group_rows) for groups 1..N."""
    C, tau, v = m['C'], m['tau'], m['v']
    kx = C * tau * v[:, 0] ** 2
    mfp = np.linalg.norm(v, axis=1) * tau * 1e9
    rows = []
    for g in range(1, N + 1):
        sel = groups == g
        pos = sel & (tau > 0)
        Cg = float(C[sel].sum())
        Wg = float((C[pos] / tau[pos]).sum())
        kg = float(kx[sel].sum())
        tau_eff = Cg / Wg
        v_eff = math.sqrt(2.0 * kg / (Cg * tau_eff))
        act = sel & (kx > 0) & (mfp > 0)
        geo = float(np.exp(np.average(np.log(mfp[act]), weights=kx[act])))
        rows.append(dict(temperature_K=T_true, group=g, n_modes=int(sel.sum()), C_J_m3K=Cg,
                         collision_W_J_m3K_s=Wg, kappa_x_W_mK=kg, tau_eff_ps=tau_eff * 1e12,
                         speed_eff_m_s=v_eff, MFP_eff_nm=v_eff * tau_eff * 1e9,
                         geometric_MFP_nm_diagnostic=geo,
                         zero_tau_mode_count=int((sel & (tau == 0)).sum())))
    kt, Ct, Wt = (sum(r[n] for r in rows) for n in ('kappa_x_W_mK', 'C_J_m3K', 'collision_W_J_m3K_s'))
    for r in rows:
        r.update(kappa_share=r['kappa_x_W_mK'] / kt, group_C_fraction=r['C_J_m3K'] / Ct,
                 group_W_fraction=r['collision_W_J_m3K_s'] / Wt)
    return rows


def reduce_table(Tm, scheme, folder=None):
    """Group rows of one scheme on the five knots T_m - 50 ... T_m + 50 (groups fixed at T_m)."""
    base = tm.read_modes(Tm, folder)
    groups, edges = groups_for(base, scheme)
    n = int(groups.max())
    rows = []
    for T in (Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50):
        m = tm.read_modes(T, folder)
        if not (np.array_equal(m['ids'], base['ids']) and np.array_equal(m['v'], base['v'])):
            raise ValueError(f'mode tables at {T} K and {Tm} K do not match')
        rows += group_rows_n(T, m, groups, n)
    return rows, edges, groups


def material_path(Tm, scheme):
    return MATS_N / f'Si_Tm{int(Tm)}_{scheme}.zip'


def write_material(Tm, scheme, folder=None):
    rows, edges, groups = reduce_table(Tm, scheme, folder)
    n = int(groups.max())
    out = material_path(Tm, scheme)
    out.parent.mkdir(parents=True, exist_ok=True)
    meta = dict(mean_temperature_K=Tm, scheme=scheme, groups=n,
                true_knots_K=[Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50], labels_K=[250, 275, 300, 325, 350],
                label_shift_K=300 - Tm, edges_nm=edges, mode_counts=[int((groups == g).sum()) for g in range(1, n + 1)])
    tmp = out.with_suffix('.tmp')
    with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr(zipfile.ZipInfo(tm.CSV_NAME, (2026, 11, 20, 0, 0, 0)), tm.csv_text(rows, 300 - Tm))
        z.writestr(zipfile.ZipInfo('p6_groups_metadata.json', (2026, 11, 20, 0, 0, 0)), json.dumps(meta, indent=2))
    tmp.replace(out)
    return out, rows


# ========================================================================================
# 2. N-generic copies of the three four-group places of the frozen code (this process only)
# ========================================================================================
def load_phase16_n(path):
    """p28.load_phase16 without the 'exactly four groups' test (groups must be 1..N)."""
    with zipfile.ZipFile(path) as z:
        data = np.genfromtxt(io.StringIO(z.read(tm.CSV_NAME).decode()), delimiter=',', names=True,
                             encoding='utf8')
    a = np.sort(data[data['temperature_K'] == 300], order='group')
    if list(a['group']) != list(range(1, len(a) + 1)):
        raise ValueError('groups must be numbered 1..N at 300 K')
    return {'C': np.asarray(a['C_J_m3K'], float), 'v': np.asarray(a['speed_eff_m_s'], float),
            'W': np.asarray(a['collision_W_J_m3K_s'], float),
            'lam': np.asarray(a['MFP_eff_nm'], float) * 1e-9, 'k': np.asarray(a['kappa_x_W_mK'], float)}


class MaterialN(FrozenMaterial):
    """The frozen Phase 33 material with np.zeros(4) replaced by np.zeros(N); props() and
    temperature() are inherited unchanged (they are written for any number of groups)."""

    def __init__(self, phase16):
        with zipfile.ZipFile(phase16) as z:
            rec = np.genfromtxt(io.StringIO(z.read(tm.CSV_NAME).decode()), delimiter=',', names=True)
        Ts = np.array(sorted(set(rec['temperature_K'])), float)
        rows = [np.sort(rec[rec['temperature_K'] == t], order='group') for t in Ts]
        self._set(Ts, np.stack([r['C_J_m3K'] for r in rows]), np.stack([r['kappa_x_W_mK'] for r in rows]),
                  np.array(rows[2]['speed_eff_m_s'], float))

    def _set(self, Ts, C, k, v0):
        self.Ts = np.asarray(Ts, float)
        assert np.array_equal(self.Ts, [250, 275, 300, 325, 350])
        self.C, self.k, self.v0 = C, k, v0
        self.C0 = np.array(self.C[2], float)
        parts = .5 * (self.C[1:] + self.C[:-1]) * np.diff(self.Ts)[:, None]
        cum = np.vstack([np.zeros(self.C.shape[1]), np.cumsum(parts, axis=0)])
        self.U_at_knots = cum - cum[2]
        self.lam0 = 2 * self.k[2] / (self.C0 * self.v0)


class MaterialRows(MaterialN):
    """MaterialN built from group rows in memory (rule S0c: equal to the file version)."""

    def __init__(self, rows):
        Ts = sorted({int(r['temperature_K']) for r in rows})
        by = [sorted([r for r in rows if int(r['temperature_K']) == T], key=lambda r: r['group']) for T in Ts]
        shift = 300 - Ts[2]
        self._set([T + shift for T in Ts],
                  np.stack([np.array([r['C_J_m3K'] for r in b], float) for b in by]),
                  np.stack([np.array([r['kappa_x_W_mK'] for r in b], float) for b in by]),
                  np.array([r['speed_eff_m_s'] for r in by[2]], float))


def _disc_init_n(self, nodes, tri, material_zip=pa.MATERIAL, nd=8):
    """p6_adjoint.Discretisation.__init__ with G = number of groups of the material (was 4)."""
    self.mat_frozen, self.mesh = p38.make_model(str(material_zip), nodes, tri, nd=nd)
    m = self.mesh
    self.nc, self.G, self.D = m['nc'], len(self.mat_frozen.lam0), m['nd']
    self.N = self.nc * self.G * self.D
    self.area = m['geo']['area']
    self.centers = m['geo']['centers']
    self.L = m['L']
    self.h = math.sqrt(float(self.area.sum()) / self.nc)
    self._area_rep = np.repeat(self.area, self.G * self.D)
    self._build_transport()
    self._build_current()


def _channel_init_n(self, base, mode='full', h=1e-4):
    """p6_adjoint.ChannelMaterial.__init__ with masks of length N (was 4); modes full,
    lambda_only, C_only (the per-group channels are not used here)."""
    self.base, self.mode, self.h = base, mode, h
    self.C0, self.v0, self.lam0 = base.C0, base.v0, base.lam0
    n = len(base.lam0)
    if mode in ('full', 'C_only'):
        self.eq_full = True
    elif mode == 'lambda_only':
        self.eq_full = False
    else:
        raise ValueError(f'channel mode {mode} not used in p6_groups')
    self.lam_mask = np.ones(n, bool) if mode in ('full', 'lambda_only') else np.zeros(n, bool)


def apply_patches():
    p28.load_phase16 = load_phase16_n
    p38.load_phase16 = load_phase16_n
    p38.Material = MaterialN
    p33.Material = MaterialN
    pa.Discretisation.__init__ = _disc_init_n
    pa.ChannelMaterial.__init__ = _channel_init_n


def solve_case(nodes, tri, L_nm, zip_path, solver='schur'):
    """Coupled solve (Newton pair, second order, MFP and heat-capacity channels) for any number
    of groups; solver 'schur' (p6_fastsolve) or 'direct' (the frozen sparse LU)."""
    disc = ps.ScaledDiscretisation(nodes, tri, L_nm, material_zip=zip_path)
    if solver == 'schur':
        fs.install(pa)
        fs.CONTEXT['disc'] = disc
    else:
        fs.uninstall(pa)
        fs.CONTEXT.pop('disc', None)
    for key in ('solves', 'matvecs', 'refinements'):
        fs.STATS[key] = 0
    fs.STATS['worst_residual'] = 0.0
    try:
        mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
        so = disc.second_order(mat)
        lu = so['lu']
        _, kf, inf_f = disc.newton(mat, 310.0, 290.0, x0=tm.DELTA * so['x1'], lu0=lu)
        _, kr, inf_r = disc.newton(mat, 290.0, 310.0, x0=-tm.DELTA * so['x1'], lu0=lu)
        m = disc.mat_frozen
        lam = m.lam0 * 1e9
        kap = m.k[2] / m.k[2].sum()
        hmax = ps.hmax_of(disc)
        unresolved = float(kap[lam < 2.0 * hmax * L_nm].sum())
        out = dict(L_nm=float(L_nm), groups=int(disc.G), cells=int(disc.nc), h=disc.h, hmax=hmax, solver=solver,
                   lam_nm=[float(x) for x in lam], kappa_share=[float(x) for x in kap],
                   C_share=[float(x) for x in m.C0 / m.C0.sum()],
                   unresolved_kappa_share=unresolved, resolved=bool(unresolved <= UNRESOLVED_LIMIT),
                   lam1_over_hmax=float(lam[0] / (hmax * L_nm)),
                   kF=kf, kR=kr, R=pa.signed_R(kf, kr), R_2nd=so['R'], k_linear=so['I1'],
                   converged=bool(inf_f['converged'] and inf_r['converged']),
                   newton_iterations=[len(inf_f['history']), len(inf_r['history'])],
                   newton_factorisations=[inf_f['factorisations'], inf_r['factorisations']])
        for mode in ('lambda_only', 'C_only'):
            out['R_' + mode] = disc.second_order(pa.ChannelMaterial(disc.mat_frozen, mode), lu=lu)['R']
        if solver == 'schur':
            out['schur'] = dict(solves=fs.STATS['solves'], matvecs=fs.STATS['matvecs'],
                                refinements=fs.STATS['refinements'], worst_residual=fs.STATS['worst_residual'])
    finally:
        fs.CONTEXT.pop('disc', None)
    return out


def split_material(src, k, dst):
    """Every group copied k times with C, W, kappa_x divided by k (same tau, v, MFP): the same
    physics written with k times more groups (rule F0c)."""
    with zipfile.ZipFile(src) as z:
        lines = z.read(tm.CSV_NAME).decode().strip().split('\n')
    head = lines[0].split(',')
    out = [lines[0]]
    for ln in lines[1:]:
        d = dict(zip(head, ln.split(',')))
        for j in range(k):
            e = dict(d, group=str((int(d['group']) - 1) * k + j + 1))
            for c in ('C_J_m3K', 'collision_W_J_m3K_s', 'kappa_x_W_mK'):
                e[c] = repr(float(d[c]) / k)
            out.append(','.join(e[c] for c in head))
    dst.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(dst, 'w') as z:
        z.writestr(tm.CSV_NAME, '\n'.join(out) + '\n')
    return dst


# ========================================================================================
# 3. independent-channel estimate (no solver)
# ========================================================================================
def group_rows_fast(T_true, m, groups, N):
    """C, W, kappa_x, v_eff, MFP_eff for groups 1..N with np.bincount (rule S0c ties it to
    group_rows_n); groups without modes do not occur (schemes merge them)."""
    C, tau, v = m['C'], m['tau'], m['v']
    kx = C * tau * v[:, 0] ** 2
    pos = tau > 0
    Cg = np.bincount(groups, weights=C, minlength=N + 1)[1:]
    Wg = np.bincount(groups[pos], weights=C[pos] / tau[pos], minlength=N + 1)[1:]
    kg = np.bincount(groups, weights=kx, minlength=N + 1)[1:]
    tau_eff = Cg / Wg
    v_eff = np.sqrt(2.0 * kg / (Cg * tau_eff))
    return [dict(temperature_K=T_true, group=g + 1, C_J_m3K=float(Cg[g]), collision_W_J_m3K_s=float(Wg[g]),
                 kappa_x_W_mK=float(kg[g]), speed_eff_m_s=float(v_eff[g]),
                 MFP_eff_nm=float(v_eff[g] * tau_eff[g] * 1e9)) for g in range(N)]


def scheme_material(Tm, scheme, folder=None, fast=True):
    base = tm.read_modes(Tm, folder)
    groups, _ = groups_for(base, scheme)
    n = int(groups.max())
    rows = []
    for T in (Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50):
        rows += (group_rows_fast if fast else group_rows_n)(T, tm.read_modes(T, folder), groups, n)
    return MaterialRows(rows)


def channels(mat):
    """Lambda_g (nm), alpha_g and kappa_g, definitions of p6_adjoint.real_groups."""
    lam300, lam290, lam310 = mat.props(300.0)[1], mat.props(290.0)[1], mat.props(310.0)[1]
    return lam300 * 1e9, (lam310 - lam290) / lam300, np.asarray(mat.props(300.0)[3], float)


def mode_channels(Tm, folder=None):
    """Every mode as its own channel, isotropised (the limit of a grouping whose groups hold
    complete symmetry stars): kappa_c = C tau |v|^2 / 3, v0_c = sqrt(2/3) |v|, Lambda_c(T) =
    2 kappa_c(T) / (C_c(T) v0_c) with C and kappa linear between the knots T_m - 25, T_m, T_m + 25
    (the interpolation of the material class)."""
    ms = {T: tm.read_modes(T, folder) for T in (Tm - 25, Tm, Tm + 25)}
    v2 = np.sum(ms[Tm]['v'] ** 2, axis=1)
    act = (ms[Tm]['C'] > 0) & (ms[Tm]['tau'] > 0) & (v2 > 0)
    kap = {T: (ms[T]['C'] * ms[T]['tau'] * v2 / 3)[act] for T in ms}
    C = {T: ms[T]['C'][act] for T in ms}
    v0 = np.sqrt(2 * v2[act] / 3)

    def lam(dT):
        T2 = Tm + 25 * int(np.sign(dT)) if dT else Tm
        f = abs(dT) / 25
        return 2 * (kap[Tm] + f * (kap[T2] - kap[Tm])) / ((C[Tm] + f * (C[T2] - C[Tm])) * v0)

    l0 = lam(0)
    return l0 * 1e9, (lam(10) - lam(-10)) / l0, kap[Tm]


def load_kernel(path=None):
    import csv
    path = Path(path or KERNEL_FILE)
    with open(path) as f:
        rows = list(csv.DictReader(f))
    lev = sorted({r['level'] for r in rows}, key=lambda s: (len(s), s))[-1]
    rr = sorted([r for r in rows if r['level'] == lev and r['resolved'] == 'True'], key=lambda r: float(r['kn']))
    return dict(level=lev, lk=np.log([float(r['kn']) for r in rr]), K=np.array([float(r['K']) for r in rr]),
                S=np.array([float(r['S']) for r in rr]))


def kernel_KS(kern, kn, small='linear'):
    """K(Kn), S(Kn): linear in log Kn inside the resolved table (as p6_sizemap); below it K -> 0,
    S -> 1 linearly in Kn (sensitivity: K constant); above it K, S ~ 1/Kn."""
    lk, K, S = kern['lk'], kern['K'], kern['S']
    kn = np.asarray(kn, float)
    x = np.log(kn)
    Kv, Sv = np.interp(x, lk, K), np.interp(x, lk, S)
    k0, k1 = math.exp(lk[0]), math.exp(lk[-1])
    lo, hi = kn < k0, kn > k1
    Kv = np.where(lo, K[0] * kn / k0 if small == 'linear' else K[0], Kv)
    Sv = np.where(lo, 1.0 - (1.0 - S[0]) * kn / k0, Sv)
    Kv = np.where(hi, K[-1] * k1 / kn, Kv)
    Sv = np.where(hi, S[-1] * k1 / kn, Sv)
    return Kv, Sv, lo, hi


def independent(kern, lam_nm, alpha, kappa, L_nm, small='linear'):
    """Independent-channel R (%) of the paper and conductance sum kappa_S = sum kappa S (W/mK)."""
    K, S, lo, _ = kernel_KS(kern, np.asarray(lam_nm) / L_nm, small)
    w = np.asarray(kappa) * S
    return float(np.sum(w * np.asarray(alpha) * K) / np.sum(w)), float(np.sum(w)), float(w[lo].sum() / w.sum())


def cmd_spectral(args):
    print('=' * 100)
    print('SPECTRAL (independent-channel) estimate for every scheme and for every mode   python', sys.version.split()[0])
    print('=' * 100)
    good = True
    md5 = hashlib.md5(KERNEL_FILE.read_bytes()).hexdigest() if KERNEL_FILE.exists() else None
    s0a = md5 == KERNEL_MD5
    good &= s0a
    print(f'S0a {ok(s0a)}  kernel table {KERNEL_FILE.name}: md5 {md5}')
    if not s0a:
        return 1
    kern = load_kernel()
    lam, alpha, kappa = channels(FrozenMaterial(str(pa.MATERIAL)))
    ref = ps.kernel_prediction(str(KERNEL_FILE), L_ALL)
    worst = max(abs(independent(kern, lam, alpha, kappa, L)[0] / v - 1) for L, v in ref['values'].items())
    s0b = len(ref['values']) >= 6 and worst <= 1e-12
    good &= s0b
    print(f'S0b {ok(s0b)}  frozen four-group material: p6_sizemap.kernel_prediction reproduced at '
          f'{len(ref["values"])} sizes (largest relative difference {worst:.1e})')
    wr, wm = 0.0, 0.0
    for scheme in ('q8', 'log8'):
        base = tm.read_modes(300, args.phonon)
        groups, _ = groups_for(base, scheme)
        n = int(groups.max())
        for T in (250, 275, 300, 325, 350):
            m = tm.read_modes(T, args.phonon)
            for x, y in zip(group_rows_fast(T, m, groups, n), group_rows_n(T, m, groups, n)):
                for key in ('C_J_m3K', 'collision_W_J_m3K_s', 'kappa_x_W_mK', 'MFP_eff_nm'):
                    wr = max(wr, abs(x[key] / y[key] - 1))
        p = material_path(300, scheme)
        if not p.exists():
            wm = float('inf')
            continue
        a, b = scheme_material(300, scheme, args.phonon, fast=False), MaterialN(str(p))
        for T in np.linspace(250.0, 350.0, 9):
            for x, y in zip(a.props(T), b.props(T)):
                wm = max(wm, float(np.max(np.abs(np.asarray(x) - np.asarray(y)))))
    s0c = wr <= 1e-12 and wm == 0.0
    good &= s0c
    print(f'S0c {ok(s0c)}  fast group sums = group_rows_n ({wr:.1e}); in-memory = written material ({wm:.1e}; run "materials" first)')
    wk = 0.0
    for Tm in TMS:
        l, a, k = mode_channels(Tm, args.phonon)
        kx = scheme_material(Tm, 'q4', args.phonon).props(300.0)[3].sum()
        wk = max(wk, abs(k.sum() / kx - 1))
    s0d = wk <= 1e-12
    good &= s0d
    print(f'S0d {ok(s0d)}  isotropised modes conserve kappa_x at 150/300/700 K (largest relative difference {wk:.1e})')
    if not good:
        print('\nRULE S0 FAILED - no spectral results written (send me the whole output)')
        return 1
    rows, peaks = [], []
    t0 = time.monotonic()
    for Tm in TM_ALL:
        if any(not tm.table_path(T, args.phonon).exists() for T in (Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50)):
            print(f'T_m = {Tm} K: mode tables missing - skipped')
            continue
        line = f'T_m = {Tm:3d} K'
        sets = [(s, channels(scheme_material(Tm, s, args.phonon))) for s in ALL_SCHEMES]
        sets.append(('modes', mode_channels(Tm, args.phonon)))
        for name, (lam, alpha, kappa) in sets:
            for L in L_ALL:
                R, kS, below = independent(kern, lam, alpha, kappa, L)
                Rc = independent(kern, lam, alpha, kappa, L, small='const')[0]
                rows.append(dict(Tm=Tm, scheme=name, channels=len(lam), L_nm=L, R_ind=R, R_ind_Kconst=Rc,
                                 kappa_S=kS, share_below_kernel=below))
            fine = np.array([independent(kern, lam, alpha, kappa, L)[0] for L in L_FINE])
            j = int(np.argmax(fine))
            peaks.append(dict(Tm=Tm, scheme=name, L_star_nm=float(L_FINE[j]), R_max=float(fine[j]),
                              interior=bool(0 < j < len(L_FINE) - 1)))
            if name in ('q4', 'log8', 'modes'):
                line += f'   {name}: R_max {fine[j]:.4f} % at {L_FINE[j]:6.1f} nm'
        print(line + f'   [{time.monotonic() - t0:.0f} s]', flush=True)
    WORK_N.mkdir(parents=True, exist_ok=True)
    (WORK_N / 'spectral_map.json').write_text(json.dumps(dict(kernel=dict(file=KERNEL_FILE.name, md5=md5,
                                                                           level=kern['level']), rows=rows, peaks=peaks), indent=2))
    for name, data in (('spectral_map.csv', rows), ('spectral_peaks.csv', peaks)):
        with open(WORK_N / name, 'w') as fh:
            fh.write(','.join(data[0]) + '\n')
            for r in data:
                fh.write(','.join(str(r[k]) for k in data[0]) + '\n')
    print(f'\nwritten: {WORK_N}/spectral_map.json, spectral_map.csv, spectral_peaks.csv')
    return 0


# ========================================================================================
# 4. selftest
# ========================================================================================
def cmd_selftest(args):
    print('=' * 90)
    print('SELFTEST p6_groups v2   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 90)
    print('\nT0  frozen sources')
    if not pa.check_frozen():
        return 1
    all_ok = True
    if not args.solver_only:
        need = sorted({T for Tm in TMS for T in (Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50)})
        miss = [T for T in need if not tm.table_path(T, args.phonon).exists()]
        if miss:
            print(f'    mode tables missing at {miss} K (run p6_alma.py sweep first)')
            return 1
        print('\nN0a q4 grouping = the frozen rule, mode for mode')
        for Tm in TMS:
            m = tm.read_modes(Tm, args.phonon)
            g4, th4 = groups_quantile(m, 4)
            gf, thf = tm.mode_groups(m)
            same = np.array_equal(g4, gf.astype(np.int64)) and th4 == thf
            all_ok &= same
            print(f'    {ok(same)}  T_m = {Tm} K: {int((g4 == gf).sum()):,} of {len(gf):,} modes identical')
        print('\nN0b q4 table = the temperature-map table (this machine: character for character; '
              'archived: solver columns identical, diagnostic fractions within 1e-12)')
        for Tm in TMS:
            rows4, _, _ = reduce_table(Tm, 'q4', args.phonon)
            txt4 = tm.csv_text(rows4, 300 - Tm)
            rowsf, _, _ = tm.reduce_table(Tm, 'tm', args.phonon)
            same = txt4 == tm.csv_text(rowsf, 300 - Tm)
            note = f'same code: {"identical" if same else "DIFFERENT"}'
            arch = tm.material_path(Tm, 'tm')
            if arch.exists():
                with zipfile.ZipFile(arch) as z:
                    good_arch, worst = compare_archived(z.read(tm.CSV_NAME).decode(), txt4)
                same &= good_arch
                note += (f'; archived {arch.name}: solver columns '
                         f'{"identical" if good_arch else "DIFFERENT"}, diagnostic fractions within {worst:.1e}')
            else:
                note += f'; archived {arch.name} not found (comparison skipped)'
            all_ok &= same
            print(f'    {ok(same)}  T_m = {Tm} K: {note}')
        print('\nN1  every scheme: totals conserved, every group >= 1e-5 of kappa_x, finite positive moments;'
              ' q8/q16: 1/N each')
        for Tm in TMS:
            m = tm.read_modes(Tm, args.phonon)
            kx = m['C'] * m['tau'] * m['v'][:, 0] ** 2
            one_mode = kx.max() / kx[kx > 0].sum()
            g4 = groups_quantile(m, 4)[0]
            tot4 = group_rows_n(Tm, m, g4, 4)
            line = []
            for scheme in SCHEMES:
                grp = groups_for(m, scheme)[0]
                n = int(grp.max())
                rows = group_rows_n(Tm, m, grp, n)
                share = np.array([r['kappa_share'] for r in rows])
                dk = abs(sum(r['kappa_x_W_mK'] for r in rows) / sum(r['kappa_x_W_mK'] for r in tot4) - 1)
                dC = abs(sum(r['C_J_m3K'] for r in rows) / sum(r['C_J_m3K'] for r in tot4) - 1)
                fin = all(np.isfinite([r[c] for r in rows for c in ('C_J_m3K', 'collision_W_J_m3K_s',
                                                                     'kappa_x_W_mK', 'MFP_eff_nm')]))
                pos = min(min(r['C_J_m3K'], r['collision_W_J_m3K_s'], r['MFP_eff_nm']) for r in rows) > 0
                good = dk <= 1e-12 and dC <= 1e-12 and share.min() >= SHARE_FLOOR and fin and pos
                if scheme.startswith('q'):
                    N = int(scheme[1:])
                    good &= bool(np.max(np.abs(share - 1 / N)) <= one_mode + 1e-15)
                all_ok &= good
                line.append(f'{scheme} {n} groups {ok(good)}')
            print(f'    T_m = {Tm} K: ' + ';  '.join(line))
        for Tm in TMS:
            write_material(Tm, 'q4', args.phonon)
        if not material_path(300, 'q8').exists():
            write_material(300, 'q8', args.phonon)
    return selftest_solver(all_ok)


DIAGNOSTIC_COLUMNS = ('kappa_share', 'group_C_fraction', 'group_W_fraction', 'geometric_MFP_nm_diagnostic')


def compare_archived(txt_arch, txt_new):
    """Rule N0b against the archived table: every column the solver reads must be identical
    character for character; the diagnostic fractions (sums whose rounding depends on the CPU)
    within 1e-12 relative. Returns (passed, largest relative difference of the diagnostics)."""
    la, lb = txt_arch.strip().splitlines(), txt_new.strip().splitlines()
    if len(la) != len(lb) or la[0] != lb[0]:
        return False, float('inf')
    head = la[0].split(',')
    worst = 0.0
    for x, y in zip(la[1:], lb[1:]):
        for h, u, v in zip(head, x.split(','), y.split(',')):
            if u == v:
                continue
            if h not in DIAGNOSTIC_COLUMNS:
                return False, float('inf')
            worst = max(worst, abs(float(u) / float(v) - 1))
    return worst <= 1e-12, worst


def selftest_solver(all_ok):
    """N0c, N0d, F0a-c, N0e: need the q4 (and 300 K q8) material files, meshes and phase A file."""
    apply_patches()
    print('\nN0c N-generic material class (q4 files) = frozen class')
    worst = 0.0
    for Tm in TMS:
        p = material_path(Tm, 'q4')
        if not p.exists():
            print(f'    FAIL  {p} not found (copy work/materials_groups from the machine with the mode tables)')
            return 1
        a, b = MaterialN(str(p)), FrozenMaterial(str(p))
        for T in np.linspace(250.0, 350.0, 9):
            for x, y in zip(a.props(T), b.props(T)):
                worst = max(worst, float(np.max(np.abs(np.asarray(x) - np.asarray(y)))))
        worst = max(worst, float(np.max(np.abs(a.lam0 - b.lam0))), float(np.max(np.abs(a.U_at_knots - b.U_at_knots))))
    n0c = worst == 0.0
    all_ok &= n0c
    print(f'    {ok(n0c)}  largest difference {worst:.1e} (must be 0)')
    nodes3, tri3 = pa.load_mesh('G3', 'left_direct')
    print('\nN0d N-generic DIRECT solver: R(G3 archived, 100 nm) = +0.110267053 %')
    t1 = time.monotonic()
    rd = solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='direct')
    n0d = abs(rd['R'] - R_G3_ARCHIVED) < 2e-9 and rd['converged'] and rd['groups'] == 4
    all_ok &= n0d
    print(f'    {ok(n0d)}  R = {rd["R"]:+.9f} %  [{time.monotonic() - t1:.0f} s]')
    print('\nF0a FAST solver: R(G3 archived, 100 nm) = +0.110267053 %')
    t1 = time.monotonic()
    rf = solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='schur')
    f0a = abs(rf['R'] - R_G3_ARCHIVED) < 2e-9 and rf['converged']
    all_ok &= f0a
    print(f'    {ok(f0a)}  R = {rf["R"]:+.9f} %  (direct {rd["R"]:+.9f} %; full-system residual '
          f'<= {rf["schur"]["worst_residual"]:.1e})  [{time.monotonic() - t1:.0f} s]')
    print('\nF0b fast = direct for q8 (G3 mesh of the reference design, 300 K, 30 nm)')
    p8 = material_path(300, 'q8')
    if not p8.exists():
        print(f'    FAIL  {p8} not found')
        all_ok = False
    else:
        import p6_design as pd
        nodes, tri = pd.mesh_design(0.35, 0.18, *tm.SPEC['G3'])
        t1 = time.monotonic()
        a = solve_case(nodes, tri, 30.0, p8, solver='direct')
        b = solve_case(nodes, tri, 30.0, p8, solver='schur')
        rel = max(abs(b[k] / a[k] - 1) for k in ('R', 'k_linear', 'kF', 'kR'))
        f0b = rel <= 1e-9 and a['converged'] and b['converged'] and a['groups'] == 8
        all_ok &= f0b
        print(f'    {ok(f0b)}  R direct {a["R"]:+.9f} %  fast {b["R"]:+.9f} %;  k_linear {a["k_linear"]:.6f} / '
              f'{b["k_linear"]:.6f} W/mK  (largest relative difference {rel:.1e})  [{time.monotonic() - t1:.0f} s]')
    print('\nF0c split invariance: frozen material written as 8 groups (each group twice, halves)')
    sp_zip = split_material(pa.MATERIAL, 2, WORK_N / 'selftest_split_x2.zip')
    t1 = time.monotonic()
    rs = solve_case(nodes3, tri3, 100.0, sp_zip, solver='schur')
    rel = abs(rs['R'] / rf['R'] - 1)
    f0c = rel <= 1e-10 and rs['groups'] == 8
    all_ok &= f0c
    print(f'    {ok(f0c)}  R = {rs["R"]:+.12f} %  (4 groups {rf["R"]:+.12f} %, relative {rel:.1e})  '
          f'[{time.monotonic() - t1:.0f} s]')
    print('\nN0e FAST solver, q4: phase A value at T_m = 300 K, L = 30 nm, G5c')
    f = tm.WORK / 'tm300_tm_G5c.json'
    if not f.exists():
        print(f'    FAIL  {f} not found (the phase A results of the temperature map must be in work/tempmap)')
        all_ok = False
    else:
        ref = next(x for x in json.loads(f.read_text()) if x['L_nm'] == 30.0)
        nodes, tri = tm.get_mesh('G5c')
        t1 = time.monotonic()
        r = solve_case(nodes, tri, 30.0, material_path(300, 'q4'), solver='schur')
        rel = abs(r['R'] / ref['R'] - 1)
        n0e = rel <= 1e-5 and r['converged']
        all_ok &= n0e
        print(f'    {ok(n0e)}  R = {r["R"]:+.9f} %  phase A {ref["R"]:+.9f} %  (relative {rel:.1e})  '
              f'[{time.monotonic() - t1:.0f} s]')
    print('\n' + '=' * 90)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 90)
    return 0 if all_ok else 1


# ========================================================================================
# 5. materials
# ========================================================================================
def cmd_materials(args):
    apply_patches()
    print('=' * 112)
    print('Silicon group models: q4 (the paper), q8, q16 (conductivity quantiles), logB (B bins per decade of MFP)')
    print('=' * 112)
    info = []
    for Tm in TMS:
        for scheme in ALL_SCHEMES:
            p, rows = write_material(Tm, scheme, args.phonon)
            m = MaterialN(str(p))
            lam = m.lam0 * 1e9
            C = m.C0 / m.C0.sum()
            kap = m.k[2] / m.k[2].sum()
            info.append(dict(Tm=Tm, scheme=scheme, groups=len(lam), lam_nm=[float(x) for x in lam],
                             C_share=[float(x) for x in C], kappa_share=[float(x) for x in kap],
                             kappa_bulk=float(m.k[2].sum()), file=p.name))
            print(f'T_m = {Tm} K  {scheme:>5}: {len(lam):3d} groups  kappa_bulk {m.k[2].sum():7.2f} W/mK  '
                  f'Lambda {lam.min():8.3f} - {lam.max():9.1f} nm  largest C share {C.max():.3f} '
                  f'(at Lambda = {lam[np.argmax(C)]:.2f} nm)', flush=True)
    (MATS_N / 'materials_groups_summary.json').write_text(json.dumps(info, indent=2))
    print(f'\nwritten: {MATS_N}/Si_Tm<T>_<scheme>.zip and materials_groups_summary.json')
    return 0


# ========================================================================================
# 6. run
# ========================================================================================
def case_list(schemes, levels):
    """All cases, the most expensive first (G6c before G5c, log16 first) so parallel parts end together."""
    cases = [(s, Tm, L, lev) for s in schemes for Tm in TMS for L in CASES[Tm] for lev in levels]
    return sorted(cases, key=lambda c: -(COST[c[0]] * (2.5 if c[3] == 'G6c' else 1.0)))


def res_path(scheme, Tm, L, level):
    return WORK_N / f'{scheme}_tm{Tm}_{level}_L{L:g}.json'


def cmd_run(args):
    apply_patches()
    WORK_N.mkdir(parents=True, exist_ok=True)
    i, P = (int(x) for x in args.part.split('/'))
    allc = case_list(args.schemes, args.levels)
    cases = [c for k, c in enumerate(allc) if k % P == i - 1]
    print(f'part {i}/{P}: {len(cases)} of {len(allc)} cases', flush=True)
    for scheme, Tm, L, level in cases:
        f = res_path(scheme, Tm, L, level)
        if f.exists() and not args.force:
            print(f'{scheme:>5} {level} T_m = {Tm} K  L = {L:g} nm: done - skipped', flush=True)
            continue
        zp = material_path(Tm, scheme)
        if not zp.exists():
            print(f'material {zp.name} missing: run "python p6_groups.py materials" first')
            return 1
        nodes, tri = tm.get_mesh(level)
        t1 = time.monotonic()
        r = solve_case(nodes, tri, L, zp, solver='schur')
        r.update(scheme=scheme, Tm=Tm, level=level, seconds=round(time.monotonic() - t1, 1))
        tmp = f.with_suffix('.tmp')
        tmp.write_text(json.dumps(r, indent=2))
        tmp.replace(f)
        print(f'{scheme:>5} {level} T_m = {Tm} K  L = {L:5g} nm  ({r["groups"]} groups)  R {r["R"]:+.6f} %  '
              f'k {r["k_linear"]:.4f} W/mK  (MFP {r["R_lambda_only"]:+.6f}, C {r["R_C_only"]:+.6f})  '
              f'unresolved {100 * r["unresolved_kappa_share"]:.2f} %  [{r["seconds"]} s]'
              + ('' if r['converged'] else '  NOT CONVERGED'), flush=True)
    return 0


# ========================================================================================
# 7. summary (rules NB, NQ, NG)
# ========================================================================================
def h0(values, key):
    """values: {level: result}. Rule E (two-level first order) on the levels that pass the
    resolution rule; returns (value, number of levels used)."""
    pts = [(r['h'], r[key]) for r in values.values()
           if r and r['converged'] and r['unresolved_kappa_share'] <= UNRESOLVED_LIMIT]
    v, _, n, _ = ps.extrapolate(pts)
    return v, n


def cmd_summary(args):
    res = {}
    for Tm in TMS:                                   # q4 = phase A of the temperature map
        for lev in LEVELS:
            f = tm.WORK / f'tm{Tm}_tm_{lev}.json'
            if f.exists():
                for r in json.loads(f.read_text()):
                    r = dict(r)
                    r['unresolved_kappa_share'] = 0.0 if r.get('resolved') else 1.0
                    res[('q4', Tm, r['L_nm'], lev)] = r
    for f in sorted(WORK_N.glob('*_tm*_G*_L*.json')):
        r = json.loads(f.read_text())
        res[(r['scheme'], r['Tm'], r['L_nm'], r['level'])] = r
    spec = {}
    fsp = WORK_N / 'spectral_map.json'
    if fsp.exists():
        for r in json.loads(fsp.read_text())['rows']:
            spec[(r['scheme'], r['Tm'], r['L_nm'])] = r
    fmt = lambda x, w=8, d=4: f'{x:{w}.{d}f}' if x is not None else f'{"-":>{w}}'
    pct = lambda x: f'{100 * x:+6.1f}%' if x is not None else f'{"-":>7}'
    rows = []
    for Tm in TMS:
        for L in CASES[Tm]:
            row = dict(Tm=Tm, L_nm=L, R={}, k={}, levels={})
            for s in ALL_SCHEMES:
                v = {lev: res.get((s, Tm, L, lev)) for lev in LEVELS}
                row['R'][s], n = h0(v, 'R')
                row['k'][s], _ = h0(v, 'k_linear')
                row['levels'][s] = n
            rows.append(row)
    for q in ('R', 'k'):
        unit = '%' if q == 'R' else 'W/mK'
        print('=' * 118)
        print(f'{"Rectification R" if q == "R" else "Linear conductivity k"} ({unit}), h -> 0 (G5c, G6c), reference design, '
              f'bias T_m +/- 10 K')
        print('=' * 118)
        print(f'{"T_m":>4} {"L":>5}  ' + ' '.join(f'{s:>8}' for s in ALL_SCHEMES))
        for r in rows:
            print(f'{r["Tm"]:4d} {r["L_nm"]:5g}  ' + ' '.join(fmt(r[q][s], 8, 5 if q == 'R' else 3) for s in ALL_SCHEMES))
        print()
    # ---- rule NB
    dR = [abs(r['R']['log16'] / r['R']['log8'] - 1) for r in rows if r['R']['log16'] and r['R']['log8']]
    dk = [abs(r['k']['log16'] / r['k']['log8'] - 1) for r in rows if r['k']['log16'] and r['k']['log8']]
    complete = len(dR) == 9 and len(dk) == 9
    if complete:
        nb = max(dR) <= NB_LIMIT and max(dk) <= NB_LIMIT
        conv = 'log8' if nb else 'log16'
        print(f'Rule NB: largest |R_log16/R_log8 - 1| = {100 * max(dR):.2f} %, |k_log16/k_log8 - 1| = '
              f'{100 * max(dk):.2f} %  (limit {100 * NB_LIMIT:.0f} %)  ->  '
              + ('LOG8 IS CONVERGED' if nb else 'not converged at log8: log16 used, difference reported'))
    else:
        conv = None
        print(f'Rule NB: not evaluated yet ({len(dR)} of 9 points complete)')
    # ---- rule NQ and NG
    print(f'\nRule NQ (four-group error, reported) and rule NG (q8 against q4, limit {100 * NG_LIMIT:.0f} %):')
    print(f'{"T_m":>4} {"L":>5}  {"R_conv":>9} {"R_q4/R_conv-1":>14} {"k_conv":>8} {"k_q4/k_conv-1":>14}   '
          f'{"R_q8/R_q4-1":>12} {"R_q16/R_q4-1":>13}   {"c_R":>6} {"c_k":>6}')
    worst_ng = 0.0
    ng_complete = True
    for r in rows:
        Rc = r['R'].get(conv) if conv else None
        kc = r['k'].get(conv) if conv else None
        eR = r['R']['q4'] / Rc - 1 if (Rc and r['R']['q4']) else None
        ek = r['k']['q4'] / kc - 1 if (kc and r['k']['q4']) else None
        g8 = r['R']['q8'] / r['R']['q4'] - 1 if (r['R']['q8'] and r['R']['q4']) else None
        g16 = r['R']['q16'] / r['R']['q4'] - 1 if (r['R']['q16'] and r['R']['q4']) else None
        if g8 is None:
            ng_complete = False
        else:
            worst_ng = max(worst_ng, abs(g8))
        sm = spec.get(('modes', r['Tm'], r['L_nm']))
        cR = Rc / sm['R_ind'] if (sm and Rc) else None
        ck = kc / sm['kappa_S'] if (sm and kc) else None
        r.update(converged_scheme=conv, R_conv=Rc, k_conv=kc, q4_error_R=eR, q4_error_k=ek,
                 R_spectral_unc=(abs(r['R']['log16'] / r['R']['log8'] - 1) if (r['R']['log16'] and r['R']['log8']) else None),
                 q8_vs_q4=g8, q16_vs_q4=g16, c_R=cR, c_k=ck)
        print(f'{r["Tm"]:4d} {r["L_nm"]:5g}  {fmt(Rc, 9, 5)} {pct(eR):>14} {fmt(kc, 8, 3)} {pct(ek):>14}   '
              f'{pct(g8):>12} {pct(g16):>13}   {fmt(cR, 6, 3)} {fmt(ck, 6, 3)}')
    if ng_complete:
        print(f'Rule NG: largest |R_q8/R_q4 - 1| = {100 * worst_ng:.1f} %  ->  '
              + ('FOUR GROUPS SUFFICE within 5 %' if worst_ng <= NG_LIMIT else 'four groups do NOT suffice'))
    WORK_N.mkdir(parents=True, exist_ok=True)
    (WORK_N / 'groups_summary.json').write_text(json.dumps(dict(
        rows=rows, converged_scheme=conv, NB_limit=NB_LIMIT, NG_limit=NG_LIMIT,
        unresolved_limit=UNRESOLVED_LIMIT, worst_NG=worst_ng if ng_complete else None), indent=2))
    with open(WORK_N / 'groups_summary.csv', 'w') as fh:
        fh.write('Tm_K,L_nm,' + ','.join(f'R_{s}' for s in ALL_SCHEMES) + ',' + ','.join(f'k_{s}' for s in ALL_SCHEMES) +
                 ',R_conv,k_conv,q4_error_R,q4_error_k,q8_vs_q4,q16_vs_q4,c_R,c_k\n')
        for r in rows:
            fh.write(f'{r["Tm"]},{r["L_nm"]},' + ','.join(str(r['R'][s]) for s in ALL_SCHEMES) + ',' +
                     ','.join(str(r['k'][s]) for s in ALL_SCHEMES) + ',' +
                     ','.join(str(r[k]) for k in ('R_conv', 'k_conv', 'q4_error_R', 'q4_error_k', 'q8_vs_q4',
                                                   'q16_vs_q4', 'c_R', 'c_k')) + '\n')
    print(f'\nwritten: {WORK_N}/groups_summary.json and groups_summary.csv')
    return 0


def main():
    ap = argparse.ArgumentParser(description='Paper 6: phonon-spectrum resolution test of the silicon model.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('selftest', 'materials', 'spectral', 'run', 'summary'):
        p = sub.add_parser(name)
        p.add_argument('--phonon', default=None, help='folder of the mode tables (default work/phononinfo)')
        if name == 'selftest':
            p.add_argument('--solver-only', action='store_true',
                           help='only N0c-e and F0 (no mode tables needed; needs work/materials_groups)')
        if name == 'run':
            p.add_argument('--part', default='1/1', help='i/P: this process runs every P-th case')
            p.add_argument('--schemes', nargs='+', default=SCHEMES, choices=SCHEMES)
            p.add_argument('--levels', nargs='+', default=LEVELS, choices=LEVELS)
            p.add_argument('--force', action='store_true')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'materials': cmd_materials, 'spectral': cmd_spectral, 'run': cmd_run,
            'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
