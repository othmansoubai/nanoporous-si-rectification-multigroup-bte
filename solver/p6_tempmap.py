#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_tempmap.py  --  Paper 6, Stage 2b (part 2): rectification versus mean temperature
====================================================================================

QUESTION
--------
All Paper 6 results so far are for a mean temperature of 300 K (bias 310/290 K). How does the
rectification R of the single off-centre pore change with the mean temperature T_m, and does
the size that maximises R follow the phonon mean free path? Together with the size scan this
gives the silicon map R(L, T_m) announced in the paper plan (idea C).

METHOD
------
1. Phonon data. p6_alma.py writes the AlmaBTE mode tables (32^3 grid, 196,608 modes) at
   100 ... 750 K in steps of 25 K.
2. Four-group model at T_m. The Phase 15/16 procedure is applied unchanged with T_m in the
   place of 300 K:
     - modes are sorted by mean free path |v| tau at T_m and cut into four groups carrying one
       quarter of the bulk conductivity each (inactive modes are placed by the thresholds);
     - with this fixed assignment, the group heat capacity C_g, collision weight W_g = sum C/tau
       and conductivity kappa_g = sum C tau v_x^2 are summed at the five knots T_m - 50,
       T_m - 25, T_m, T_m + 25, T_m + 50 K; tau_eff = C/W, v_eff from kappa = C v^2 tau / 2.
   At T_m = 300 K this is exactly the frozen material of the paper (checked: rules M1-M3).
3. Relabelling. The frozen solver classes are written for knots 250 ... 350 K around 300 K.
   The model depends on temperature only through differences from the middle knot, and the
   tables are interpolated linearly in T, so the table for T_m is stored with the labels
   T - T_m + 300. The frozen sources and all Stage 2 tools then run UNCHANGED, with
   "310/290 K" meaning T_m + 10 / T_m - 10 K. Rule M4 checks the direction of the shift.
4. Solver. The exact steady solver of p6_adjoint/p6_sizemap (frozen upwind scheme, coupled
   four groups, Newton pair and second-order formula), on the G5c, G6c and G7c meshes of the
   reference design (pore centre 0.35 L, radius 0.18 L), extrapolated to h -> 0 at first order
   exactly as in the size scan, so the T_m = 300 K row must reproduce the size-scan table.

PRE-REGISTERED RULES (fixed 12 Nov 2026, before any run at a temperature other than 300 K)
  M1  the grouping rule applied to the 300 K table reproduces the archived Phase 16 mode
      assignment exactly (0 of 196,608 modes differ).
  M2  the reduction reproduces every number of the archived Phase 16 table to 1e-12 relative.
  M3  the material written for T_m = 300 K is the frozen material (C, kappa, v to 1e-12) and
      gives R = +0.110267053 % on G3 at L = 100 nm (|difference| < 2e-9 pp).
  M4  for every T_m, the relabelled material evaluated by the frozen class at the labels
      300 + s (s = -40, -10, 0, +10, +40 K) equals an independent piecewise-linear evaluation
      of the true table at T_m + s (1e-12 relative). A material that fails is not written.
  G   main model: quartile groups at T_m (the procedure above). Sensitivity: the frozen 300 K
      mode assignment kept at T_m = 150, 500 and 700 K, at L = 20, 50, 100 and 200 nm, on G5c
      and G6c. Reported: largest |difference| of R relative to the main model over the resolved
      sizes, both extrapolated from the same mesh levels. "Insensitive to the grouping" if it
      is <= 10 %; otherwise both are reported as a model uncertainty.
  E   h -> 0: rule E of the size scan, unchanged: first-order least-squares fit R = R_inf + a h
      over the levels (G5c, G6c, G7c) that resolve group 1 (Lambda_1(T_m) >= 2 h_max L); three
      levels give a standard error, two levels a two-point value, fewer = unresolved. A level
      that does not resolve group 1 is not run. The mesh-noise floor (0.5 % of R) is added in
      quadrature; for a two-level value the uncertainty is the mesh noise of the two values
      propagated through the extrapolation. Sizes are run only inside the window 0.4 <= L / Lambda_1(T_m) <= 25, which
      contains the maximum of R at every temperature (the 300 K size scan peaks at
      L / Lambda_1 = 1.9).
  X   consistency: the T_m = 300 K values equal the size-scan values of Stage 2b part 1 on
      every level (same meshes, same material): |difference| < 2e-6 pp, checked in the summary
      against the numbers printed in the header of this script.
  U   scaling test (reported, no pass/fail): if one curve describes all temperatures,
      R / |alpha_1| plotted against L / Lambda_1(T_m) is the same for every T_m
      (alpha_1 = fractional change of the group-1 mean free path over the 20 K bias).
      Reported: the peak value R_max / |alpha_1| and the peak position L* / Lambda_1 for each
      T_m, and their spread. "One master curve" if both spreads are <= 10 %.
  V   validity notes, always printed: the phonon data are third-order (three-phonon + isotope)
      rates from 0 K force constants, without four-phonon scattering; cells below ~20 nm are
      outside the range where bulk phonon properties can be trusted.

SUBCOMMANDS
  selftest    M1-M3 (need the tables at 250 ... 350 K) and solver checks       (~2 min)
  materials   write the relabelled materials for the requested T_m (M4 inside) (~1 min)
  meshes      generate and check the G5c, G6c, G7c meshes once, before parallel runs
  run         temperature x size scan for the requested levels; resumable; one results file
              per T_m, grouping and level -> run different T_m in parallel processes
  summary     tables (rules E, G, U), JSON/CSV and Fig_tempmap (140 mm, 300 dpi)

Nothing outside this folder is touched. Prepared with Claude for O. Soubai, 12 Nov 2026.
Every number comes from running it.
"""

import argparse
import csv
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
import p6_adjoint as pa                                       # noqa: E402
import p6_sizemap as ps                                       # noqa: E402

PHON = BASE / 'work' / 'phononinfo'       # Si_32_32_32_<T>K.phononinfo (from p6_alma.py)
MATS = BASE / 'work' / 'materials'        # relabelled four-group materials
WORK = BASE / 'work' / 'tempmap'          # results
REF = BASE / 'reference' / 'phase16_reference.zip'            # archived Phase 16 files
GRID = 32
NMODES = 6 * GRID ** 3
CSV_NAME = 'four_group_physical_moments_2D_EXPLORATORY.csv'   # name read by the frozen classes
COLUMNS = ['temperature_K', 'group', 'n_modes', 'C_J_m3K', 'collision_W_J_m3K_s', 'kappa_x_W_mK',
           'tau_eff_ps', 'speed_eff_m_s', 'MFP_eff_nm', 'kappa_share', 'group_C_fraction',
           'group_W_fraction', 'geometric_MFP_nm_diagnostic', 'zero_tau_mode_count']
TM_ALL = [150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700]
TM_SENS = [150, 500, 700]                 # rule G
L_ALL = [5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0]
L_WINDOW = (0.4, 25.0)                    # rule E: sizes run only for 0.4 <= L/Lambda_1(T_m) <= 25
LEVELS = ['G5c', 'G6c', 'G7c']
# Stage 2b part 1 (size scan, 11 Nov 2026, Othman's run): R (%) at T_m = 300 K, for rule X
SIZE_SCAN_300K = {
    'G5c': {10: 0.135256, 20: 0.171888, 30: 0.177384, 50: 0.162796, 70: 0.143388, 100: 0.120295,
            150: 0.097611, 200: 0.086037},
    'G6c': {10: 0.135385, 20: 0.172387, 30: 0.178148, 50: 0.163792, 70: 0.144461, 100: 0.121468,
            150: 0.098992, 200: 0.087667, 300: 0.077391},
    'G7c': {10: 0.134641, 20: 0.172087, 30: 0.178296, 50: 0.164506, 70: 0.145510, 100: 0.122889,
            150: 0.100949, 200: 0.090134, 300: 0.080875}}
REFERENCE = (0.35, 0.18)                  # pore centre and radius of the paper (units of L)
DELTA = pa.DELTA                          # 20 K bias: T_m + 10 / T_m - 10
MESH_NOISE = 0.005                        # rule E: 0.5 % of R
# triangles of the reference-design meshes in Stage 0 (the same Gmsh recipe must give the same meshes)
STAGE0_TRIANGLES = {'G5c': 9875, 'G6c': 19995, 'G7c': 38782}


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. mode tables and the four-group reduction (Phase 15/16 procedure)
# ========================================================================================
_modes = {}


def table_path(T, folder=None):
    return Path(folder or PHON) / f'Si_{GRID}_{GRID}_{GRID}_{int(T)}K.phononinfo'


def read_modes(T, folder=None):
    """One AlmaBTE mode table: columns nq, nbranch, q (3), omega, C, tau, vx, vy, vz."""
    key = (int(T), str(folder or PHON))
    if key not in _modes:
        p = table_path(T, folder)
        if not p.exists():
            raise FileNotFoundError(f'mode table missing: {p}  (run p6_alma.py sweep)')
        d = np.loadtxt(p, delimiter=',', skiprows=1)
        if d.shape != (NMODES, 11):
            raise ValueError(f'{p.name}: unexpected shape {d.shape}')
        _modes[key] = dict(ids=d[:, :2].astype(np.int64), C=d[:, 6].copy(), tau=d[:, 7].copy(),
                           v=d[:, 8:11].copy())
    return _modes[key]


def mode_groups(m):
    """
    Phase 15 rule (fixed_quartile_groups) and Phase 16 completion, at the temperature of m.
    Active modes (kappa_x > 0 and MFP > 0) are sorted by MFP = |v| tau with a stable sort and
    cut where the cumulative conductivity first reaches 1/4, 1/2 and 3/4. The thresholds are
    the MFP of the last mode of groups 1-3; inactive modes are placed by these thresholds.
    Returns (group number 1..4 of every mode, thresholds in nm).
    """
    k = m['C'] * m['tau'] * m['v'][:, 0] ** 2
    mfp = np.linalg.norm(m['v'], axis=1) * m['tau'] * 1e9
    idx = np.flatnonzero((k > 0) & (mfp > 0))
    order = idx[np.argsort(mfp[idx], kind='mergesort')]
    cum = np.cumsum(k[order]) / k[order].sum()
    cuts = [int(np.searchsorted(cum, j / 4, side='left')) + 1 for j in (1, 2, 3)]
    edges = [0, *cuts, len(order)]
    groups = np.zeros(len(k), np.int8)
    for j, (a, b) in enumerate(zip(edges[:-1], edges[1:]), 1):
        groups[order[a:b]] = j
    thresholds = [float(mfp[order[c - 1]]) for c in cuts]
    inactive = groups == 0
    groups[inactive] = np.searchsorted(thresholds, mfp[inactive], side='right') + 1
    return groups, thresholds


def group_rows(T_true, m, groups):
    """The four rows of the Phase 16 table at one temperature (same definitions, same order)."""
    C, tau, v = m['C'], m['tau'], m['v']
    kx = C * tau * v[:, 0] ** 2
    mfp = np.linalg.norm(v, axis=1) * tau * 1e9
    rows = []
    for g in (1, 2, 3, 4):
        sel = groups == g
        pos = sel & (tau > 0)
        Cg = float(C[sel].sum())
        Wg = float((C[pos] / tau[pos]).sum())
        kg = float(kx[sel].sum())
        tau_eff = Cg / Wg
        v_eff = math.sqrt(2.0 * kg / (Cg * tau_eff))           # kappa = C v^2 tau / 2 (2D model)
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


def reduce_table(Tm, grouping='tm', folder=None):
    """Four-group table at the five knots around Tm. grouping: 'tm' (quartiles at Tm, main
    model) or 'f300' (the frozen 300 K assignment). Returns (rows, thresholds, groups)."""
    knots = [Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50]
    base = read_modes(Tm if grouping == 'tm' else 300, folder)
    groups, thresholds = mode_groups(base)
    rows = []
    for T in knots:
        m = read_modes(T, folder)
        # the same modes in the same order, with the same (temperature-independent) velocities
        if not (np.array_equal(m['ids'], base['ids']) and np.array_equal(m['v'], base['v'])):
            raise ValueError(f'mode tables at {T} K and {Tm if grouping == "tm" else 300} K do not match')
        rows += group_rows(T, m, groups)
    return rows, thresholds, groups


def trapezoid(y, x):
    """Trapezoidal rule (written out: the numpy name changed between versions)."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def csv_text(rows, shift):
    """Phase-16-format CSV with the temperature labels shifted by 'shift' (= 300 - T_m)."""
    lines = [','.join(COLUMNS)]
    for r in rows:
        vals = dict(r, temperature_K=int(r['temperature_K'] + shift))
        lines.append(','.join(repr(float(vals[c])) if isinstance(vals[c], float) else str(vals[c])
                              for c in COLUMNS))
    return '\n'.join(lines) + '\n'


def material_path(Tm, grouping='tm'):
    return MATS / f'Si_Tm{int(Tm)}_{grouping}.zip'


def write_material(Tm, grouping='tm', folder=None):
    """Write the relabelled material for Tm; returns (path, info). Applies rule M4."""
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    rows, thresholds, groups = reduce_table(Tm, grouping, folder)
    out = material_path(Tm, grouping)
    out.parent.mkdir(parents=True, exist_ok=True)
    meta = dict(mean_temperature_K=Tm, grouping=grouping,
                true_knots_K=[Tm - 50, Tm - 25, Tm, Tm + 25, Tm + 50],
                labels_K=[250, 275, 300, 325, 350], label_shift_K=300 - Tm,
                mfp_thresholds_nm=thresholds, mode_counts=[int((groups == g).sum()) for g in (1, 2, 3, 4)],
                note='labels = true temperature - T_m + 300; bias 310/290 means T_m+10 / T_m-10')
    tmp = out.with_suffix('.tmp')
    with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as z:      # fixed dates: reproducible file
        z.writestr(zipfile.ZipInfo(CSV_NAME, (2026, 11, 12, 0, 0, 0)), csv_text(rows, 300 - Tm))
        z.writestr(zipfile.ZipInfo('p6_tempmap_metadata.json', (2026, 11, 12, 0, 0, 0)),
                   json.dumps(meta, indent=2))
    # ---- rule M4: frozen class on the relabelled file  vs  independent evaluation of the true table
    mat = Material(str(tmp))
    Tk = np.array(meta['true_knots_K'], float)
    Ck = np.array([[r['C_J_m3K'] for r in rows if r['temperature_K'] == T] for T in Tk])
    kk = np.array([[r['kappa_x_W_mK'] for r in rows if r['temperature_K'] == T] for T in Tk])
    v0 = np.array([r['speed_eff_m_s'] for r in rows if r['temperature_K'] == Tm])
    worst = 0.0
    for s in (-40.0, -10.0, 0.0, 10.0, 40.0):
        eq, lam, C, k = mat.props(300.0 + s)
        Ci = np.array([np.interp(Tm + s, Tk, Ck[:, g]) for g in range(4)])
        ki = np.array([np.interp(Tm + s, Tk, kk[:, g]) for g in range(4)])
        # energy from T_m to T_m + s: exact integral of the piecewise-linear heat capacity
        grid = np.unique(np.concatenate([[Tm, Tm + s], Tk[(Tk > min(Tm, Tm + s)) & (Tk < max(Tm, Tm + s))]]))
        Ug = np.array([trapezoid(np.interp(grid, Tk, Ck[:, g]), grid) for g in range(4)]) * (1 if s >= 0 else -1)
        eqi = Ug / Ck[2]
        lami = 2 * ki / (Ci * v0)
        for a, b in ((C, Ci), (k, ki), (lam, lami)):
            worst = max(worst, float(np.max(np.abs(a - b) / np.abs(b))))
        worst = max(worst, float(np.max(np.abs(eq - eqi)) / max(abs(s), 1.0)))
    m4 = worst <= 1e-12
    if not m4:
        tmp.unlink()
        raise RuntimeError(f'rule M4 FAILED for T_m = {Tm} K (largest difference {worst:.2e}); not written')
    tmp.replace(out)
    lam0 = mat.lam0 * 1e9
    alpha = (mat.props(310.0)[1] - mat.props(290.0)[1]) / mat.lam0
    kap = mat.props(300.0)[3]
    info = dict(Tm=Tm, grouping=grouping, lam_nm=[float(x) for x in lam0], alpha=[float(x) for x in alpha],
                kappa=[float(x) for x in kap], kappa_bulk=float(kap.sum()), thresholds_nm=thresholds,
                C_tot=float(mat.props(300.0)[2].sum()), M4_worst=worst, file=out.name)
    return out, info


def material_info(path):
    """Lambda_g (nm), alpha_g (20 K bias) and kappa_g at the middle knot, from the frozen class."""
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    m = Material(str(path))
    return ([float(x) for x in m.lam0 * 1e9],
            [float(x) for x in (m.props(310.0)[1] - m.props(290.0)[1]) / m.lam0],
            [float(x) for x in m.props(300.0)[3]])


# ========================================================================================
# 2. solver for one case
# ========================================================================================
SPEC = {'G3': (0.010, 0.05), 'G4': (0.007, 0.035), 'G5c': (0.005, 0.025), 'G6c': (0.0035, 0.0175),
        'G7c': (0.0025, 0.0125), 'G8c': (0.00175, 0.00875)}      # (wall size, far size), Stage 0 family


def get_mesh(level, design=REFERENCE):
    """Mesh of the design on one level: the frozen Gmsh recipe of Stage 0 (p6_design.mesh_design,
    identical to the frozen mesh_direct for r = 0.18), generated once and then cached."""
    import p6_design as pd
    x, r = design
    out = BASE / 'work' / 'meshes' / 'design' / level / f'x{x:.2f}_r{r:.2f}_mesh.npz'
    if out.exists():
        with np.load(out, allow_pickle=False) as f:
            return f['nodes'].copy(), f['triangles'].copy()
    hw, hf = SPEC[level]
    nodes, tri = pd.mesh_design(x, r, hw, hf)
    good, info = pd.check_design_mesh(nodes, tri, x, r)
    if not good:
        raise RuntimeError(f'mesh refused: level {level}, x = {x}, r = {r}: {info}')
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.stem + '_tmp.npz')
    np.savez_compressed(tmp, nodes=nodes, triangles=tri)
    tmp.replace(out)                                     # atomic: safe if two runs start together
    return nodes, tri


def hmax_mesh(nodes, tri):
    p = nodes[tri]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) -
                        (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    return math.sqrt(2.0 * float(area.max()))


def solve_case(nodes, tri, L_nm, zip_path, channels=True):
    """Coupled solve at one size with one material: Newton pair, second order, channel split."""
    disc = ps.ScaledDiscretisation(nodes, tri, L_nm, material_zip=zip_path)
    mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
    so = disc.second_order(mat)
    lu = so['lu']
    _, kf, inf_f = disc.newton(mat, 310.0, 290.0, x0=DELTA * so['x1'], lu0=lu)
    _, kr, inf_r = disc.newton(mat, 290.0, 310.0, x0=-DELTA * so['x1'], lu0=lu)
    lam, alpha, kappa = material_info(zip_path)
    hmax = ps.hmax_of(disc)
    out = dict(L_nm=float(L_nm), cells=int(disc.nc), h=disc.h, hmax=hmax,
               kn=[l / L_nm for l in lam], lam1_over_hmax=lam[0] / (hmax * L_nm),
               resolved=bool(lam[0] >= 2.0 * hmax * L_nm),
               kF=kf, kR=kr, R=pa.signed_R(kf, kr), R_2nd=so['R'], k_linear=so['I1'],
               S=so['I1'] / float(sum(kappa)), contact_part=so['contact_part'],
               converged=bool(inf_f['converged'] and inf_r['converged']))
    if channels:
        for mode in ps.CHANNELS:
            out['R_' + mode] = disc.second_order(pa.ChannelMaterial(disc.mat_frozen, mode), lu=lu)['R']
    del disc, so, lu
    return out


# ========================================================================================
# 3. selftest
# ========================================================================================
def load_reference():
    with zipfile.ZipFile(REF) as z:
        asg = np.loadtxt(io.StringIO(z.read('mode_group_assignment.csv').decode()), delimiter=',',
                         skiprows=1, dtype=np.int64)
        table = list(csv.DictReader(io.StringIO(z.read(CSV_NAME).decode())))
    return asg, table


def cmd_selftest(args):
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    print('=' * 78)
    print('SELFTEST p6_tempmap   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 78)
    print('\nT0  frozen sources and material')
    if not pa.check_frozen():
        return 1
    all_ok = True
    have = all(table_path(T, args.phonon).exists() for T in (250, 275, 300, 325, 350))
    if not have:
        print(f'\nThe mode tables at 250 ... 350 K are not in {args.phonon or PHON}.')
        print('Run Cell 2 of the README first (p6_alma.py). M1-M3 need them.')
        return 1
    asg, table = load_reference()

    print('\nM1  grouping rule at 300 K reproduces the archived Phase 16 mode assignment')
    m300 = read_modes(300, args.phonon)
    groups, th = mode_groups(m300)
    same_ids = np.array_equal(m300['ids'], asg[:, :2])
    nbad = int((groups != asg[:, 2]).sum())
    m1 = same_ids and nbad == 0
    all_ok &= m1
    print(f'    {ok(m1)}  {NMODES - nbad:,} of {NMODES:,} modes identical; thresholds '
          + ', '.join(f'{t:.4f}' for t in th) + ' nm (archived 90.1758, 377.0987, 4129.9474)')

    print('\nM2  reduction reproduces the archived Phase 16 table (20 rows, 12 numeric columns)')
    rows, _, _ = reduce_table(300, 'tm', args.phonon)
    worst, where = 0.0, ''
    for r, a in zip(rows, table):
        assert int(a['temperature_K']) == r['temperature_K'] and int(a['group']) == r['group']
        for c in COLUMNS[2:]:
            ref = float(a[c])
            d = abs(float(r[c]) - ref) / abs(ref) if ref else abs(float(r[c]))
            if d > worst:
                worst, where = d, f'{c} at {a["temperature_K"]} K group {a["group"]}'
    m2 = worst <= 1e-12
    all_ok &= m2
    print(f'    {ok(m2)}  largest relative difference {worst:.2e} ({where})')

    print('\nM3  the material written for T_m = 300 K is the frozen material')
    path, info = write_material(300, 'tm', args.phonon)
    a, b = Material(str(path)), Material(str(pa.MATERIAL))
    dmat = max(float(np.max(np.abs(x - y) / np.abs(y))) for x, y in ((a.C, b.C), (a.k, b.k), (a.v0, b.v0)))
    nodes, tri = pa.load_mesh('G3', 'left_direct')
    r = solve_case(nodes, tri, 100.0, path, channels=False)
    m3 = dmat <= 1e-12 and abs(r['R'] - 0.110267053) < 2e-9 and r['converged']
    all_ok &= m3
    print(f'    {ok(m3)}  C, kappa, v: largest relative difference {dmat:.2e};  '
          f'R(G3, 100 nm) = {r["R"]:+.9f} %  (Stage 2a +0.110267053 %)')
    print(f'    M4 (inside): relabel check, largest difference {info["M4_worst"]:.1e}')

    print('\nT5  relabelling is a pure shift (synthetic check, no new data needed)')
    # the 300 K table written as if it belonged to T_m = 300 K with knots 250..350 is unchanged;
    # a table whose knots are the SAME numbers but declared 100 K higher must give the same file
    txt_a = csv_text(rows, 0)
    txt_b = csv_text([dict(q, temperature_K=q['temperature_K'] + 100) for q in rows], -100)
    t5 = txt_a == txt_b
    all_ok &= t5
    print(f'    {ok(t5)}  shifted table gives the identical material file')

    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# 4. materials
# ========================================================================================
def cmd_materials(args):
    MATS.mkdir(parents=True, exist_ok=True)
    infos = []
    print('=' * 100)
    print('Four-group silicon model at each mean temperature (quartile groups at T_m = main model)')
    print('=' * 100)
    print(f'{"T_m":>5s} {"grouping":>8s} {"kappa_bulk":>10s}  {"Lambda_g (nm)":^38s}  {"alpha_g (20 K bias)":^34s}')
    jobs = [(Tm, 'tm') for Tm in args.Tm] + [(Tm, 'f300') for Tm in args.sens if Tm in args.Tm]
    for Tm, grouping in jobs:
        try:
            _, info = write_material(Tm, grouping, args.phonon)
        except FileNotFoundError as exc:
            print(f'{Tm:5d} {grouping:>8s}  skipped: {exc}')
            continue
        infos.append(info)
        print(f'{Tm:5d} {grouping:>8s} {info["kappa_bulk"]:10.2f}  '
              + ' '.join(f'{x:9.1f}' for x in info['lam_nm']) + '   '
              + ' '.join(f'{x:+8.4f}' for x in info['alpha']), flush=True)
    (MATS / 'materials_summary.json').write_text(json.dumps(infos, indent=2))
    print(f'\nRule M4 passed for every material written ({len(infos)} files in {MATS}).')
    print('kappa_bulk is the model value (three-phonon + isotope, 32^3 grid); measured silicon: about')
    print('410 W/mK at 150 K, 148 at 300 K, 80 at 450 K, 62 at 600 K (for the Discussion, rule V).')
    return 0


def cmd_meshes(args):
    """Generate (once) and check the meshes, before parallel runs start."""
    design = tuple(args.design)
    good = True
    for level in args.levels:
        t1 = time.monotonic()
        nodes, tri = get_mesh(level, design)
        line = f'{level}: {len(tri)} triangles, h_max = {hmax_mesh(nodes, tri):.5f} L  [{time.monotonic() - t1:.1f} s]'
        if design == REFERENCE and level in STAGE0_TRIANGLES:
            same = len(tri) == STAGE0_TRIANGLES[level]
            good &= same
            line += f'   Stage 0 mesh had {STAGE0_TRIANGLES[level]} triangles -> {ok(same)}'
        print(line, flush=True)
    print('MESHES', 'READY' if good else 'DIFFERENT FROM STAGE 0 (send me this output before running)')
    return 0 if good else 1


# ========================================================================================
# 5. run
# ========================================================================================
def res_path(Tm, grouping, level, design=REFERENCE):
    tag = '' if tuple(design) == REFERENCE else f'_x{design[0]:.2f}_r{design[1]:.2f}'
    return WORK / f'tm{int(Tm)}_{grouping}_{level}{tag}.json'


def cmd_run(args):
    WORK.mkdir(parents=True, exist_ok=True)
    if not pa.check_frozen():
        return 1
    design = tuple(args.design)
    for level in args.levels:
        nodes, tri = get_mesh(level, design)
        hmax = hmax_mesh(nodes, tri)
        for Tm in args.Tm:
            zp = material_path(Tm, args.grouping)
            if not zp.exists():
                print(f'{level} T_m = {Tm} K: material {zp.name} missing (run "materials") - skipped', flush=True)
                continue
            lam, _, _ = material_info(zp)
            f = res_path(Tm, args.grouping, level, design)
            rows = json.loads(f.read_text()) if f.exists() else []
            done = {r['L_nm'] for r in rows}
            for L_nm in args.L:
                if float(L_nm) in done and not args.force:
                    print(f'{level} T_m = {Tm:4d} K  L = {L_nm:5g} nm: already done - skipped', flush=True)
                    continue
                if not (L_WINDOW[0] <= L_nm / lam[0] <= L_WINDOW[1]) and not args.unresolved:
                    continue                                 # outside the size window of rule E
                if lam[0] < 2.0 * hmax * L_nm and not args.unresolved:
                    print(f'{level} T_m = {Tm:4d} K  L = {L_nm:5g} nm: group 1 not resolved on this mesh '
                          f'(Lambda_1/h_max = {lam[0] / (hmax * L_nm):.2f} < 2) - not run (rule E)', flush=True)
                    continue
                t1 = time.monotonic()
                r = solve_case(nodes, tri, float(L_nm), zp)
                r.update(Tm=Tm, grouping=args.grouping, level=level, design=list(design),
                         seconds=round(time.monotonic() - t1, 1))
                rows = [x for x in rows if x['L_nm'] != float(L_nm)] + [r]
                f.write_text(json.dumps(sorted(rows, key=lambda x: x['L_nm']), indent=2))
                print(f'{level} T_m = {Tm:4d} K  L = {L_nm:5g} nm  R {r["R"]:+.6f} %  (2nd order {r["R_2nd"]:+.6f}, '
                      f'MFP {r["R_lambda_only"]:+.6f}, C {r["R_C_only"]:+.6f})  S {r["S"]:.4f}  '
                      f'Lambda1/hmax {r["lam1_over_hmax"]:.2f}  [{r["seconds"]} s]'
                      + ('' if r['converged'] else '   NOT CONVERGED'), flush=True)
    print(f'\nWritten: {WORK}/tm<T_m>_<grouping>_<level>.json   Next: python p6_tempmap.py summary')
    return 0


# ========================================================================================
# 6. summary
# ========================================================================================
def load_results(grouping, design=REFERENCE):
    out = {}
    tag = '' if tuple(design) == REFERENCE else f'_x{design[0]:.2f}_r{design[1]:.2f}'
    for p in sorted(WORK.glob(f'tm*_{grouping}_G*{tag}.json')):
        if tag == '' and '_x' in p.stem:
            continue
        for r in json.loads(p.read_text()):
            out[(r['Tm'], r['L_nm'], r['level'])] = r
    return out


def h_to_zero(res, Tm, L, levels, full=False):
    """Rule E (the size-scan rule): first-order fit over the resolved levels.
    Returns R_inf (or None); with full=True returns (R_inf, error, number of levels)."""
    pts = [(r['h'], r['R']) for r in (res.get((Tm, L, lev)) for lev in levels)
           if r is not None and r['resolved'] and r['converged']]
    Rinf, se, n, _ = ps.extrapolate(pts)
    if Rinf is None:
        return (None, None, n) if full else None
    if n == 2:                                   # two levels: the mesh noise of both values is amplified
        (h2, _), (h1, _) = sorted(pts)           # h2 finer, h1 coarser
        c = h2 / (h1 - h2)
        err = MESH_NOISE * abs(Rinf) * math.hypot(1 + c, c)
    else:
        err = math.hypot(se or 0.0, MESH_NOISE * abs(Rinf))
    return (Rinf, err, n) if full else Rinf


def peak(Ls, Rs):
    """Maximum of R(L) from a parabola through the three points around the largest value,
    in ln L. Returns (L*, R_max) or None if the largest value is at an end of the range."""
    i = int(np.argmax(Rs))
    if i == 0 or i == len(Rs) - 1:
        return None
    x = np.log(Ls[i - 1:i + 2])
    c = np.polyfit(x, Rs[i - 1:i + 2], 2)
    if c[0] >= 0:
        return None
    xs = -c[1] / (2 * c[0])
    return float(np.exp(xs)), float(np.polyval(c, xs))


def cmd_summary(args):
    design = tuple(args.design)
    levels = args.levels
    res = load_results('tm', design)
    if not res:
        print('no results yet')
        return 1
    Tms = sorted({k[0] for k in res})
    Ls = sorted({k[1] for k in res})
    minfo = {Tm: material_info(material_path(Tm, 'tm')) for Tm in Tms}
    print('=' * 104)
    print(f'R (%) versus mean temperature and cell size: silicon, pore centre {design[0]} L, radius {design[1]} L, '
          f'bias T_m +/- 10 K')
    print(f'h -> 0 from {", ".join(levels)} (rule E); "-" = outside the size window, not resolved or not run')
    print('=' * 104)
    print(f'{"T_m (K)":>8s} ' + ' '.join(f'{L:>8g}' for L in Ls) + '   nm')
    Rinf = {}
    for Tm in Tms:
        cells = []
        for L in Ls:
            v = h_to_zero(res, Tm, L, levels)
            Rinf[(Tm, L)] = v
            cells.append(f'{v:8.4f}' if v is not None else f'{"-":>8s}')
        print(f'{Tm:8d} ' + ' '.join(cells))
    errs = [h_to_zero(res, Tm, L, levels, full=True) for Tm in Tms for L in Ls]
    rel = [e[1] / abs(e[0]) for e in errs if e[0]]
    if rel:
        print(f'uncertainty of the h -> 0 values (fit error and mesh-noise floor): median '
              f'{100 * float(np.median(rel)):.1f} % of R, largest {100 * max(rel):.1f} %; '
              f'{sum(1 for e in errs if e[2] == 2)} two-level values')
    fine = levels[-1]
    print(f'\nFinest level alone ({fine}), for comparison:')
    for Tm in Tms:
        print(f'{Tm:8d} ' + ' '.join(f'{res[(Tm, L, fine)]["R"]:8.4f}' if (Tm, L, fine) in res else f'{"-":>8s}'
                                    for L in Ls))

    # ---- rule X: the 300 K row against the size scan
    verdict_X = None
    if 300 in Tms and tuple(design) == REFERENCE:
        diffs = [abs(res[(300, float(L), lev)]['R'] - R) for lev, tab in SIZE_SCAN_300K.items()
                 for L, R in tab.items() if (300, float(L), lev) in res]
        if diffs:
            verdict_X = bool(max(diffs) < 2e-6)
            print(f'\nX   T_m = 300 K against the size scan of Stage 2b part 1: {len(diffs)} values compared, '
                  f'largest |difference| {max(diffs):.1e} pp  ->  {ok(verdict_X)}')

    # ---- peak and scaling (rule U)
    print('\n' + '=' * 104)
    print('Peak of R(L) at each temperature and scaling with the group-1 mean free path (rule U)')
    print('=' * 104)
    print(f'{"T_m":>5s} {"Lambda_1":>9s} {"alpha_1":>9s} {"kappa_bulk":>10s} {"L* (nm)":>8s} {"R_max (%)":>10s} '
          f'{"L*/Lambda_1":>12s} {"R_max/|alpha_1|":>16s} {"R_max per K":>12s}')
    rows_out, scal = [], []
    for Tm in Tms:
        lam, alpha, kappa = minfo[Tm]
        pts = [(L, Rinf[(Tm, L)]) for L in Ls if Rinf[(Tm, L)] is not None]
        pk = peak(np.array([p[0] for p in pts]), np.array([p[1] for p in pts])) if len(pts) >= 3 else None
        if pk:
            scal.append((Tm, pk[0] / lam[0], pk[1] / abs(alpha[0])))
            print(f'{Tm:5d} {lam[0]:9.2f} {alpha[0]:+9.4f} {sum(kappa):10.2f} {pk[0]:8.1f} {pk[1]:10.4f} '
                  f'{pk[0] / lam[0]:12.3f} {pk[1] / abs(alpha[0]):16.4f} {pk[1] / DELTA:12.5f}')
        else:
            print(f'{Tm:5d} {lam[0]:9.2f} {alpha[0]:+9.4f} {sum(kappa):10.2f}   peak outside the resolved sizes')
        rows_out.append(dict(Tm=Tm, lam_nm=lam, alpha=alpha, kappa=kappa, peak_L_nm=pk[0] if pk else None,
                             R_max=pk[1] if pk else None,
                             R_inf={f'{L:g}': Rinf[(Tm, L)] for L in Ls}))
    verdict_U = None
    if len(scal) >= 3:
        xs, ys = np.array([s[1] for s in scal]), np.array([s[2] for s in scal])
        sx, sy = (xs.max() - xs.min()) / xs.mean(), (ys.max() - ys.min()) / ys.mean()
        verdict_U = bool(sx <= 0.10 and sy <= 0.10)
        print(f'\nU   L*/Lambda_1 = {xs.mean():.3f} (spread {100 * sx:.1f} %);  R_max/|alpha_1| = {ys.mean():.4f} % '
              f'(spread {100 * sy:.1f} %)  ->  ' + ('ONE MASTER CURVE (both spreads <= 10 %)' if verdict_U else
                                                    'NOT one master curve within 10 %: report the dependence'))
        print('    alpha_1 = Lambda_1(T_m + 10)/Lambda_1(T_m - 10) - 1; for another bias, R scales with the bias '
              '(rule B, Stage 2b part 1).')

    # ---- channels and groups at the size nearest to the peak
    print('\n' + '=' * 104)
    print(f'Channels and group shares on {fine} at the size nearest to the peak of each temperature')
    print('=' * 104)
    print(f'{"T_m":>5s} {"L (nm)":>7s} {"MFP %":>7s} {"C %":>6s}   {"groups 1..4 (% of the MFP channel)":^36s}  {"S":>7s}')
    for Tm in Tms:
        cand = [(res[(Tm, L, fine)]['R'], L) for L in Ls if (Tm, L, fine) in res and res[(Tm, L, fine)]['resolved']]
        if not cand:
            continue
        L = max(cand)[1]
        r = res[(Tm, L, fine)]
        print(f'{Tm:5d} {L:7g} {100 * r["R_lambda_only"] / r["R_2nd"]:7.1f} {100 * r["R_C_only"] / r["R_2nd"]:6.1f}   '
              + ' '.join(f'{100 * r[f"R_lambda_g{g}"] / r["R_lambda_only"]:8.1f}' for g in (1, 2, 3, 4))
              + f'  {r["S"]:7.4f}')

    # ---- rule G: grouping sensitivity
    sens = load_results('f300', design)
    verdict_G = None
    if sens:
        print('\n' + '=' * 104)
        print('G   sensitivity to the grouping: frozen 300 K mode assignment instead of quartiles at T_m')
        print('=' * 104)
        worst = 0.0
        lev_s = [lev for lev in levels if any(k[2] == lev for k in sens)]     # like with like
        print(f'    both models extrapolated from the same levels: {", ".join(lev_s)}')
        for Tm in sorted({k[0] for k in sens}):
            line = []
            for L in Ls:
                a, b = h_to_zero(sens, Tm, L, lev_s), h_to_zero(res, Tm, L, lev_s)
                if a is None or b is None:
                    continue
                d = 100 * (a - b) / b
                worst = max(worst, abs(d))
                line.append(f'{L:g} nm: {a:.4f} ({d:+.1f} %)')
            print(f'    T_m = {Tm} K:  ' + ';  '.join(line))
        verdict_G = bool(worst <= 10.0)
        print(f'    largest difference {worst:.1f} %  ->  ' +
              ('INSENSITIVE to the grouping (<= 10 %)' if verdict_G else 'SENSITIVE: report both as model uncertainty'))

    print('\nV   validity: three-phonon + isotope rates from 0 K force constants (no four-phonon scattering);')
    print('    cells below about 20 nm are outside the range where bulk phonon properties can be trusted.')
    out = dict(design=list(design), levels=levels, temperatures=rows_out, rule_U=verdict_U, rule_G=verdict_G,
               rule_X=verdict_X)
    (WORK / 'tempmap_summary.json').write_text(json.dumps(out, indent=2))
    with open(WORK / 'tempmap_table.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['Tm_K', 'L_nm', 'R_inf_percent', 'error', 'levels_used'] + [f'R_{lev}' for lev in levels]
                   + ['S_finest', 'Kn1'])
        for Tm in Tms:
            for L in Ls:
                rr = [res.get((Tm, L, lev)) for lev in levels]
                if not any(rr):
                    continue
                v, e, n = h_to_zero(res, Tm, L, levels, full=True)
                last = [r for r in rr if r][-1]
                w.writerow([Tm, L, v, e, n] + [r['R'] if r else '' for r in rr] + [last['S'], minfo[Tm][0][0] / L])
    make_figure(Tms, Ls, Rinf, minfo, WORK)
    print(f'\nWritten in {WORK}: tempmap_summary.json, tempmap_table.csv, Fig_tempmap.pdf/.png')
    return 0


def make_figure(Tms, Ls, Rinf, minfo, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 6.4, 'pdf.fonttype': 42})
    mm = 1 / 25.4
    fig, ax = plt.subplots(1, 3, figsize=(140 * mm, 52 * mm), layout='constrained')
    cmap = plt.get_cmap('plasma')
    col = {Tm: cmap(0.9 * i / max(1, len(Tms) - 1)) for i, Tm in enumerate(Tms)}
    for Tm in Tms:                                           # (a) R(L) for each temperature
        pts = [(L, Rinf[(Tm, L)]) for L in Ls if Rinf[(Tm, L)] is not None]
        if pts:
            ax[0].semilogx([p[0] for p in pts], [p[1] for p in pts], 'o-', ms=2.2, lw=0.9, color=col[Tm],
                           label=f'{Tm} K')
    ax[0].set_xlabel('cell size $L$ (nm)')
    ax[0].set_ylabel('$R$ (%)')
    ax[0].set_title('(a) size dependence', loc='left', fontsize=8)
    ax[0].legend(frameon=False, ncol=2, title='$T_m$', title_fontsize=6.4, handlelength=1.2, columnspacing=0.8)
    for L, mk in ((30.0, 's'), (100.0, 'o'), (300.0, '^')):  # (b) R(T_m) at fixed sizes
        pts = [(Tm, Rinf[(Tm, L)]) for Tm in Tms if Rinf.get((Tm, L)) is not None]
        if pts:
            ax[1].plot([p[0] for p in pts], [p[1] for p in pts], mk + '-', ms=2.6, lw=0.9, label=f'$L$ = {L:g} nm')
    ax[1].set_xlabel('mean temperature $T_m$ (K)')
    ax[1].set_ylabel('$R$ (%)')
    ax[1].set_title('(b) temperature dependence', loc='left', fontsize=8)
    ax[1].legend(frameon=False)
    for Tm in Tms:                                           # (c) scaling test
        lam, alpha, _ = minfo[Tm]
        pts = [(L / lam[0], Rinf[(Tm, L)] / abs(alpha[0])) for L in Ls if Rinf[(Tm, L)] is not None]
        if pts:
            ax[2].semilogx([p[0] for p in pts], [p[1] for p in pts], 'o-', ms=2.2, lw=0.9, color=col[Tm])
    ax[2].set_xlabel('$L/\\Lambda_1(T_m)$')
    ax[2].set_ylabel('$R/|\\alpha_1|$ (%)')
    ax[2].set_title('(c) scaling test', loc='left', fontsize=8)
    for a in ax:
        a.axhline(0, color='0.7', lw=0.5)
    fig.savefig(out / 'Fig_tempmap.pdf', dpi=600)
    fig.savefig(out / 'Fig_tempmap.png', dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description='Paper 6 Stage 2b part 2: rectification versus mean temperature.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('selftest')
    s.add_argument('--phonon', default=None, help='folder with the mode tables (default work/phononinfo)')
    m = sub.add_parser('materials')
    m.add_argument('--Tm', nargs='+', type=int, default=TM_ALL)
    m.add_argument('--sens', nargs='*', type=int, default=TM_SENS, help='T_m for the grouping sensitivity (rule G)')
    m.add_argument('--phonon', default=None)
    r = sub.add_parser('run')
    r.add_argument('--Tm', nargs='+', type=int, default=TM_ALL)
    r.add_argument('--L', nargs='+', type=float, default=L_ALL)
    r.add_argument('--levels', nargs='+', default=LEVELS)
    r.add_argument('--grouping', choices=['tm', 'f300'], default='tm')
    r.add_argument('--design', nargs=2, type=float, default=list(REFERENCE))
    r.add_argument('--unresolved', action='store_true', help='also run cases that fail the resolution rule')
    r.add_argument('--force', action='store_true')
    g = sub.add_parser('meshes')
    g.add_argument('--levels', nargs='+', default=LEVELS)
    g.add_argument('--design', nargs=2, type=float, default=list(REFERENCE))
    u = sub.add_parser('summary')
    u.add_argument('--levels', nargs='+', default=LEVELS)
    u.add_argument('--design', nargs=2, type=float, default=list(REFERENCE))
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'materials': cmd_materials, 'meshes': cmd_meshes, 'run': cmd_run,
            'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
