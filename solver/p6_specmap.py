#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_specmap.py  --  Paper 6: the silicon rectification map R(T_m, L) recomputed with the
                   converged phonon spectrum (Sections 4.4-4.5 of the paper)
=====================================================================================

WHY
    The temperature map of the paper (p6_tempmap, phases A and B) uses four phonon groups.
    p6_groups.py (v2) tests whether that is enough and fixes, by its rule NB, the converged
    grouping: log8 (8 bins per decade of mean free path) or, if log8 is not converged, log16.
    This script recomputes the map with THAT grouping, on the same cell (pore centre 0.35 L,
    radius 0.18 L), the same bias (T_m +/- 10 K), the same meshes and the same h -> 0 rule, so
    the paper can report converged numbers and the four-group values as the comparison.

WHAT IT COMPUTES (all fixed 22 November 2026, before any run)
    stage map   T_m = 150, 200, ..., 700 K (12 values) x L = 5, 7, 10, 15, 20, 30, 50, 70, 100,
                150, 200, 300, 500, 700 nm, on G5c and G6c. A (T_m, L) point is run only if it
                is resolved on BOTH levels: the groups with Lambda_g < 2 h_max L carry at most
                2 % of kappa_x (rule E of p6_groups). The grid extends to 700 nm because with the
                converged spectrum the maximum moves to larger cells (Claude's independent-
                channel estimate: ~400 nm at 150 K, ~120 nm at 300 K, ~40 nm at 700 K).
                In Claude's check about 124 points are resolved (248 runs).
    stage peak  for each T_m, the grid size with the largest two-level R_inf and its two
                neighbours are rerun on G7c (three-level h -> 0 at the maximum, as phase B did
                for the whole map). If the largest value is at the end of the resolved range, the
                maximum is "not bracketed" and no G7c run is made for that T_m.
    stage bias  bias law at T_m = 300 K, L = 100 nm, G6c (the size scan's point):
                delta = 5, 10, 20, 40, 60, 80, 90 K, one discretisation, one second order.

RULES (pre-registered)
    C0  machine check of the fast solver: R(G3 archived, 100 nm, frozen material) =
        +0.110267053 % within 2e-9, and split invariance (4 groups written as 8) within 1e-10.
    C1  the grouping is the one chosen by rule NB of p6_groups (read from
        work/groups/groups_summary.json). A different grouping can be forced with --scheme for
        tests; every output then says so.
    C2  the material of every T_m exists and conserves the totals of the four-group table of the
        temperature map (work/materials/Si_Tm<T>_tm.zip): C and kappa_x at all five knots within
        1e-12 relative (this ties it to the same AlmaBTE tables); every group carries >= 1e-5 of
        kappa_x; all moments finite and positive.
    C3  meshes G5c / G6c / G7c have 9875 / 19995 / 38782 triangles (the Stage 0 meshes).
    E   h -> 0 exactly as the temperature map (p6_tempmap.h_to_zero: first-order fit over the
        resolved levels, mesh-noise term 0.5 %); peak from the parabola in ln L through the three
        grid points around the largest R_inf (p6_tempmap.peak).
    Q   (reported, not judged) the four-group comparison like for like: R_inf and k_inf of the
        converged map and of phase A (both two-level G5c/G6c) at every common point, as ratios.
    U'  (master curve) the four-group map collapsed with L*/Lambda_1 and R_max/|alpha_1|. For the
        converged map the candidates are fixed now:
            lengths:  Lambda_1 (four-group), Lambda_25 and Lambda_50 (the MFPs below which 25 %
                      and 50 % of kappa_x lie, from the converged groups, log-interpolated);
            amplitude: |alpha_1| (four-group) and |alpha_bar| = |sum kappa_g alpha_g / sum kappa_g|.
        Spread = max/min - 1 over the T_m with a bracketed maximum. The pair with the smallest
        spreads is reported; it is called a master curve only if both spreads are <= 10 %.
        Otherwise the paper reports R_max(T_m) and L*(T_m) directly.
    B   bias law: (R/delta)/(R/delta at 20 K); "second-order regime" = deltas within 5 %.

USAGE (in ~/paper6/p6_tempmap, after p6_groups v2 has run and its summary exists)
    python p6_specmap.py check                      # C0-C3 and the list of resolved points (~1 min)
    python p6_specmap.py run --stage map  --part 1/4    # parallel: --part 1/4 ... 4/4
    python p6_specmap.py run --stage peak --part 1/4    # after the map is complete
    python p6_specmap.py run --stage bias               # one process
    python p6_specmap.py summary                    # map, peaks, comparison, rules U' and B
    If the log8 / log16 materials of all 12 T_m are missing (only 150/300/700 K were made by
    p6_groups), make them where the mode tables are (Colab, Cell 3 of the p6_groups README):
        python p6_specmap.py materials              # needs work/phononinfo (27 AlmaBTE tables)
    Cost (log8, 2 threads per process): G5c ~2.5-3.5 min / 2.9 GB, G6c ~6-8 min / 5.6 GB,
    G7c ~20 min / ~11 GB per case. Map ~23 h of one process (~6 h with 4), peak ~3.5 h with 4,
    bias ~25 min. log16 (if rule NB chooses it) about twice as long.

Prepared with Claude for O. Soubai, 22 November 2026. Every number in the results comes from
running it. Nothing in the frozen code is changed (it uses p6_groups.py and p6_fastsolve.py).
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_groups as g                                                # noqa: E402
import p6_tempmap as tm                                              # noqa: E402
import p6_adjoint as pa                                              # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_fastsolve as fs                                            # noqa: E402

WORK_S = BASE / 'work' / 'specmap'
TM_ALL = list(tm.TM_ALL)
L_GRID = [5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0, 500.0, 700.0]
MAP_LEVELS = ['G5c', 'G6c']
PEAK_LEVEL = 'G7c'
TRIANGLES = {'G5c': 9875, 'G6c': 19995, 'G7c': 38782}
BIAS_POINT = (300, 100.0, 'G6c')
DELTAS = [5.0, 10.0, 20.0, 40.0, 60.0, 80.0, 90.0]
UNRESOLVED_LIMIT = g.UNRESOLVED_LIMIT        # 2 % of kappa_x
U_LIMIT = 0.10
B_LIMIT = 0.05
COST_LEVEL = {'G5c': 1.0, 'G6c': 2.4, 'G7c': 6.0}


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. inputs: grouping, materials, meshes, resolved points
# ========================================================================================
def chosen_scheme(args):
    """Rule C1: the grouping of rule NB (p6_groups summary); --scheme overrides for tests."""
    f = g.WORK_N / 'groups_summary.json'
    nb = json.loads(f.read_text()).get('converged_scheme') if f.exists() else None
    if args.scheme:
        return args.scheme, nb, args.scheme != nb
    return nb, nb, False


def scheme_or_stop(args):
    scheme, nb, forced = chosen_scheme(args)
    if scheme is None:
        print('Rule C1: the grouping is not known yet - run p6_groups.py (v2) first; its summary '
              '(work/groups/groups_summary.json) must report rule NB.')
        return None, None
    note = (f'grouping {scheme} FORCED with --scheme (rule NB says: {nb})' if forced
            else f'grouping {scheme} (chosen by rule NB of p6_groups)')
    return scheme, note


def mesh_info(level):
    nodes, tri = tm.get_mesh(level)
    return nodes, tri, float(tm.hmax_mesh(nodes, tri))


def unresolved_share(mat, L_nm, hmax):
    """kappa_x share of the groups with Lambda_g < 2 h_max L (rule E of p6_groups)."""
    lam = mat.lam0 * 1e9
    kap = mat.k[2] / mat.k[2].sum()
    return float(kap[lam < 2.0 * hmax * L_nm].sum())


def map_points(scheme):
    """(T_m, L) points resolved on both map levels, and the shares (for the check printout)."""
    hm = {lev: mesh_info(lev)[2] for lev in MAP_LEVELS}
    pts, table = [], {}
    for Tm in TM_ALL:
        p = g.material_path(Tm, scheme)
        if not p.exists():
            continue
        m = g.MaterialN(str(p))
        for L in L_GRID:
            sh = {lev: unresolved_share(m, L, hm[lev]) for lev in MAP_LEVELS}
            table[(Tm, L)] = sh
            if max(sh.values()) <= UNRESOLVED_LIMIT:
                pts.append((Tm, L))
    return pts, table


def check_material(Tm, scheme):
    """Rule C2 for one T_m. Returns (passed, message)."""
    p = g.material_path(Tm, scheme)
    q4 = tm.material_path(Tm, 'tm')
    if not p.exists():
        return False, f'{p.name} missing'
    if not q4.exists():
        return False, f'four-group table {q4.name} missing'
    a, b = g.MaterialN(str(p)), g.MaterialN(str(q4))
    dC = float(np.max(np.abs(a.C.sum(axis=1) / b.C.sum(axis=1) - 1)))
    dk = float(np.max(np.abs(a.k.sum(axis=1) / b.k.sum(axis=1) - 1)))
    share = a.k[2] / a.k[2].sum()
    fin = bool(np.all(np.isfinite(a.C)) and np.all(np.isfinite(a.k)) and np.all(np.isfinite(a.lam0)))
    pos = bool(np.all(a.C > 0) and np.all(a.k > 0) and np.all(a.lam0 > 0))
    good = dC <= 1e-12 and dk <= 1e-12 and share.min() >= g.SHARE_FLOOR and fin and pos
    return good, (f'{len(a.lam0)} groups; totals vs four-group table: C {dC:.1e}, kappa_x {dk:.1e}; '
                  f'smallest share {share.min():.1e}')


def cmd_materials(args):
    """Write the log8 and log16 materials of all 12 T_m (needs the AlmaBTE mode tables)."""
    miss = [T for T in range(100, 751, 25) if not tm.table_path(T, args.phonon).exists()]
    if miss:
        print(f'mode tables missing at {miss} K: run "python p6_alma.py all" first (Colab)')
        return 1
    for Tm in TM_ALL:
        for s in ('log8', 'log16'):
            p, _ = g.write_material(Tm, s, args.phonon)
            print(f'written {p.name}', flush=True)
    return 0


def cmd_check(args):
    print('=' * 100)
    print('CHECK p6_specmap   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 100)
    scheme, note = scheme_or_stop(args)
    if scheme is None:
        return 1
    print(f'C1  {note}')
    all_ok = True
    print('\nC0  frozen sources and fast-solver machine check')
    if not pa.check_frozen():
        return 1
    g.apply_patches()
    nodes3, tri3 = pa.load_mesh('G3', 'left_direct')
    r = g.solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='schur')
    c0a = abs(r['R'] - g.R_G3_ARCHIVED) < 2e-9 and r['converged']
    WORK_S.mkdir(parents=True, exist_ok=True)
    sp = g.split_material(pa.MATERIAL, 2, WORK_S / 'check_split_x2.zip')
    r2 = g.solve_case(nodes3, tri3, 100.0, sp, solver='schur')
    c0b = abs(r2['R'] / r['R'] - 1) <= 1e-10 and r2['groups'] == 8
    all_ok &= c0a and c0b
    print(f'    {ok(c0a)}  R(G3 archived) = {r["R"]:+.9f} %   {ok(c0b)}  split x2: {r2["R"]:+.12f} %')
    print(f'\nC2  materials ({scheme}) of the 12 mean temperatures')
    for Tm in TM_ALL:
        good, msg = check_material(Tm, scheme)
        all_ok &= good
        print(f'    {ok(good)}  T_m = {Tm} K: {msg}')
    print('\nC3  meshes')
    for lev, n in TRIANGLES.items():
        try:
            nodes, tri, hm = mesh_info(lev)
            good = len(tri) == n
            print(f'    {ok(good)}  {lev}: {len(tri)} triangles (expected {n}), h_max = {hm:.5f} L')
        except Exception as e:                                 # noqa: BLE001
            good = False
            print(f'    FAIL  {lev}: {e}')
        all_ok &= good
    if all_ok:
        pts, table = map_points(scheme)
        print(f'\nResolved map points (unresolved kappa share <= {100 * UNRESOLVED_LIMIT:.0f} % on G5c and G6c): '
              f'{len(pts)} points, {2 * len(pts)} runs')
        print(f'{"T_m":>5} ' + ' '.join(f'{L:>6g}' for L in L_GRID))
        for Tm in TM_ALL:
            print(f'{Tm:5d} ' + ' '.join(f'{"   run" if (Tm, L) in pts else "     -":>6}' for L in L_GRID))
    print('\n' + '=' * 100)
    print('CHECK', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 100)
    return 0 if all_ok else 1


# ========================================================================================
# 2. runs
# ========================================================================================
def res_path(scheme, Tm, L, level):
    return WORK_S / f'{scheme}_tm{Tm}_{level}_L{L:g}.json'


def load_results(scheme):
    out = {}
    for f in sorted(WORK_S.glob(f'{scheme}_tm*_G*_L*.json')):
        r = json.loads(f.read_text())
        out[(r['Tm'], r['L_nm'], r['level'])] = r
    return out


def two_level(res, Tm, L, levels=MAP_LEVELS):
    return tm.h_to_zero(res, Tm, L, levels)


def peak_cases(scheme, res, pts):
    """Stage peak: for every T_m, the grid size with the largest two-level R_inf and its two
    neighbours (among the resolved sizes), unless the largest value is at an end."""
    cases, info = [], {}
    for Tm in TM_ALL:
        Ls = [L for (t, L) in pts if t == Tm]
        vals = [(L, two_level(res, Tm, L)) for L in Ls]
        if not vals or any(v is None for _, v in vals):
            info[Tm] = 'map incomplete'
            continue
        i = int(np.argmax([v for _, v in vals]))
        if i == 0 or i == len(vals) - 1:
            info[Tm] = f'maximum at the end of the resolved range (L = {vals[i][0]:g} nm): not bracketed'
            continue
        for L, _ in vals[i - 1:i + 2]:
            cases.append((Tm, L, PEAK_LEVEL))
        info[Tm] = f'G7c at L = {", ".join(f"{L:g}" for L, _ in vals[i - 1:i + 2])} nm'
    return cases, info


def run_one(scheme, Tm, L, level, force=False):
    f = res_path(scheme, Tm, L, level)
    if f.exists() and not force:
        print(f'{level} T_m = {Tm} K  L = {L:g} nm: done - skipped', flush=True)
        return
    nodes, tri = tm.get_mesh(level)
    t1 = time.monotonic()
    r = g.solve_case(nodes, tri, L, g.material_path(Tm, scheme), solver='schur')
    r.update(scheme=scheme, Tm=Tm, level=level, seconds=round(time.monotonic() - t1, 1))
    tmp = f.with_suffix('.tmp')
    tmp.write_text(json.dumps(r, indent=2))
    tmp.replace(f)
    print(f'{level} T_m = {Tm:3d} K  L = {L:5g} nm  ({r["groups"]} groups)  R {r["R"]:+.6f} %  '
          f'k {r["k_linear"]:.4f} W/mK  (MFP {r["R_lambda_only"]:+.6f}, C {r["R_C_only"]:+.6f})  '
          f'unresolved {100 * r["unresolved_kappa_share"]:.2f} %  [{r["seconds"]} s]'
          + ('' if r['converged'] else '  NOT CONVERGED'), flush=True)


def run_bias(scheme, force=False):
    Tm, L, level = BIAS_POINT
    f = WORK_S / f'{scheme}_bias_tm{Tm}_{level}_L{L:g}.json'
    if f.exists() and not force:
        print('bias scan: done - skipped')
        return
    nodes, tri = tm.get_mesh(level)
    disc = ps.ScaledDiscretisation(nodes, tri, L, material_zip=g.material_path(Tm, scheme))
    fs.install(pa)
    fs.CONTEXT['disc'] = disc
    rows = []
    try:
        mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
        so = disc.second_order(mat)
        for d in DELTAS:
            t1 = time.monotonic()
            TL, TR = pa.T0 + d / 2.0, pa.T0 - d / 2.0
            _, kf, i1 = disc.newton(mat, TL, TR, x0=d * so['x1'], lu0=so['lu'])
            _, kr, i2 = disc.newton(mat, TR, TL, x0=-d * so['x1'], lu0=so['lu'])
            R = pa.signed_R(kf, kr)
            rows.append(dict(level=level, delta=d, TH=TL, TC=TR, kF=kf, kR=kr, R=R,
                             R_second_order=so['R'] * d / pa.DELTA,
                             converged=bool(i1['converged'] and i2['converged'])))
            print(f'bias {level} delta = {d:5.1f} K  R = {R:+.6f} %  second-order law '
                  f'{so["R"] * d / pa.DELTA:+.6f} %  [{time.monotonic() - t1:.0f} s]', flush=True)
    finally:
        fs.CONTEXT.pop('disc', None)
    f.write_text(json.dumps(dict(scheme=scheme, Tm=Tm, L_nm=L, rows=rows), indent=2))


def cmd_run(args):
    scheme, note = scheme_or_stop(args)
    if scheme is None:
        return 1
    g.apply_patches()
    WORK_S.mkdir(parents=True, exist_ok=True)
    print(f'{note}; stage {args.stage}', flush=True)
    if args.stage == 'bias':
        run_bias(scheme, args.force)
        return 0
    pts, _ = map_points(scheme)
    if args.stage == 'map':
        cases = [(Tm, L, lev) for (Tm, L) in pts for lev in MAP_LEVELS]
    else:
        cases, info = peak_cases(scheme, load_results(scheme), pts)
        for Tm in TM_ALL:
            print(f'   T_m = {Tm} K: {info.get(Tm, "-")}')
    cases.sort(key=lambda c: -COST_LEVEL[c[2]])
    i, P = (int(x) for x in args.part.split('/'))
    mine = [c for k, c in enumerate(cases) if k % P == i - 1]
    print(f'part {i}/{P}: {len(mine)} of {len(cases)} cases', flush=True)
    for Tm, L, lev in mine:
        run_one(scheme, Tm, L, lev, args.force)
    return 0


# ========================================================================================
# 3. summary
# ========================================================================================
def h0_key(res, Tm, L, levels, key):
    """p6_tempmap.h_to_zero for another quantity (k_linear)."""
    sub = {}
    for lev in levels:
        r = res.get((Tm, L, lev))
        if r is not None:
            q = dict(r)
            q['R'] = r[key]
            sub[(Tm, L, lev)] = q
    return tm.h_to_zero(sub, Tm, L, levels)


def spectral_scales(Tm, scheme):
    """Candidate scales of rule U': Lambda_1 and alpha_1 of the four-group table; Lambda_25,
    Lambda_50 and alpha_bar of the converged groups (groups sorted by Lambda, cumulative kappa
    share at each group's centre, interpolated linearly in ln Lambda)."""
    m4 = g.MaterialN(str(tm.material_path(Tm, 'tm')))
    lam4, a4, _ = g.channels(m4)
    m = g.MaterialN(str(g.material_path(Tm, scheme)))
    lam, a, k = g.channels(m)
    o = np.argsort(lam)
    share = k[o] / k.sum()
    cmid = np.cumsum(share) - share / 2
    q = lambda f: float(np.exp(np.interp(f, cmid, np.log(lam[o]))))
    return dict(Lambda_1=float(lam4[0]), alpha_1=float(a4[0]), Lambda_25=q(0.25), Lambda_50=q(0.5),
                alpha_bar=float(np.sum(k * a) / k.sum()))


def cmd_summary(args):
    scheme, note = scheme_or_stop(args)
    if scheme is None:
        return 1
    res = load_results(scheme)
    if not res:
        print('no results yet')
        return 1
    resA = tm.load_results('tm')                         # four-group phase A (G5c, G6c)
    pts, _ = map_points(scheme)
    levels_all = MAP_LEVELS + [PEAK_LEVEL]
    out = dict(scheme=scheme, note=note, L_grid=L_GRID, T_m=TM_ALL, points=[list(p) for p in pts],
               R_inf={}, R_err={}, R_levels={}, R_2level={}, k_inf={}, R_q4={}, k_q4={}, peaks={}, peaks_q4={})
    print('=' * 120)
    print(f'R (%) of the reference cell with the converged spectrum - {note}')
    print('h -> 0 (rule E): G5c + G6c, and G7c where stage peak ran; "-" = not resolved / not run')
    print('=' * 120)
    print(f'{"T_m":>5} ' + ' '.join(f'{L:>7g}' for L in L_GRID) + '   nm')
    for Tm in TM_ALL:
        cells = []
        for L in L_GRID:
            v, err, n = tm.h_to_zero(res, Tm, L, levels_all, full=True) if (Tm, L) in pts else (None, None, 0)
            key = f'{Tm}_{L:g}'
            if v is not None:
                out['R_inf'][key], out['R_err'][key], out['R_levels'][key] = v, err, n
                out['R_2level'][key] = two_level(res, Tm, L)
                out['k_inf'][key] = h0_key(res, Tm, L, levels_all, 'k_linear')
                out['R_q4'][key] = tm.h_to_zero(resA, Tm, L, MAP_LEVELS)
                out['k_q4'][key] = h0_key(resA, Tm, L, MAP_LEVELS, 'k_linear')
            cells.append(f'{v:7.4f}' if v is not None else f'{"-":>7}')
        print(f'{Tm:5d} ' + ' '.join(cells))
    # ---- peaks, both models (two-level values for the like-for-like comparison)
    print('\nMaxima (parabola in ln L through the three grid points around the largest R_inf):')
    print(f'{"T_m":>5}  {"L* (nm)":>8} {"R_max (%)":>9} {"levels":>6}   {"q4: L*":>7} {"R_max":>7}   '
          f'{"ratio R_max":>11} {"ratio L*":>8}   {"per K":>8}')
    for Tm in TM_ALL:
        Ls = [L for L in L_GRID if f'{Tm}_{L:g}' in out['R_inf']]
        R = [out['R_inf'][f'{Tm}_{L:g}'] for L in Ls]
        pk = tm.peak(np.array(Ls), np.array(R)) if len(Ls) >= 3 else None
        LsA = [L for L in L_GRID if out['R_q4'].get(f'{Tm}_{L:g}') is not None]
        RA = [out['R_q4'][f'{Tm}_{L:g}'] for L in LsA]
        pkA = tm.peak(np.array(LsA), np.array(RA)) if len(LsA) >= 3 else None
        if pk:
            nlev = max(out['R_levels'][f'{Tm}_{L:g}'] for L in Ls)
            out['peaks'][str(Tm)] = dict(L_star=pk[0], R_max=pk[1], per_K=pk[1] / pa.DELTA, levels=nlev)
        if pkA:
            out['peaks_q4'][str(Tm)] = dict(L_star=pkA[0], R_max=pkA[1])
        s = (f'{pk[0]:8.1f} {pk[1]:9.4f} {nlev:6d}' if pk else f'{"not bracketed":>25}')
        sA = f'{pkA[0]:7.1f} {pkA[1]:7.4f}' if pkA else f'{"-":>15}'
        rat = f'{pk[1] / pkA[1]:11.3f} {pk[0] / pkA[0]:8.2f}' if (pk and pkA) else f'{"-":>20}'
        print(f'{Tm:5d}  {s}   {sA}   {rat}   ' + (f'{pk[1] / pa.DELTA:8.5f}' if pk else ''))
    # ---- rule Q: like-for-like ratios at all common points
    rq = [out['R_2level'][k] / out['R_q4'][k] for k in out['R_2level'] if out['R_q4'].get(k) and out['R_2level'][k]]
    kq = [out['k_inf'][k] / out['k_q4'][k] for k in out['k_inf'] if out['k_q4'].get(k) and out['k_inf'][k]]
    if rq:
        print(f'\nRule Q (four-group comparison, two-level both): R_conv / R_q4 = {min(rq):.3f} ... {max(rq):.3f} '
              f'over {len(rq)} points;  k_conv / k_q4 = {min(kq):.3f} ... {max(kq):.3f}')
        out['Q'] = dict(R_ratio_range=[min(rq), max(rq)], k_ratio_range=[min(kq), max(kq)], n=len(rq))
    # ---- rule U'
    sc = {Tm: spectral_scales(Tm, scheme) for Tm in TM_ALL}
    out['scales'] = {str(t): v for t, v in sc.items()}
    br = [Tm for Tm in TM_ALL if str(Tm) in out['peaks']]
    if len(br) >= 3:
        print(f"\nRule U' (master curve, spread over the {len(br)} bracketed T_m; limit {100 * U_LIMIT:.0f} %):")
        spreads = {}
        for lk in ('Lambda_1', 'Lambda_25', 'Lambda_50'):
            v = [out['peaks'][str(t)]['L_star'] / sc[t][lk] for t in br]
            spreads[lk] = (max(v) / min(v) - 1, float(np.mean(v)))
            print(f'    L* / {lk:9s}: mean {np.mean(v):7.3f}   spread {100 * spreads[lk][0]:6.1f} %')
        for ak in ('alpha_1', 'alpha_bar'):
            v = [out['peaks'][str(t)]['R_max'] / abs(sc[t][ak]) for t in br]
            spreads[ak] = (max(v) / min(v) - 1, float(np.mean(v)))
            print(f'    R_max / |{ak:9s}|: mean {np.mean(v):7.3f}   spread {100 * spreads[ak][0]:6.1f} %')
        bl = min(('Lambda_1', 'Lambda_25', 'Lambda_50'), key=lambda x: spreads[x][0])
        ba = min(('alpha_1', 'alpha_bar'), key=lambda x: spreads[x][0])
        master = spreads[bl][0] <= U_LIMIT and spreads[ba][0] <= U_LIMIT
        print(f"Rule U': best pair L* = {spreads[bl][1]:.3f} {bl}, R_max = {spreads[ba][1]:.3f} |{ba}| %  ->  "
              + ('ONE MASTER CURVE' if master else 'no single-parameter collapse within 10 %: report R_max(T_m), L*(T_m)'))
        out['U'] = dict(spreads={k: v[0] for k, v in spreads.items()}, means={k: v[1] for k, v in spreads.items()},
                        best=[bl, ba], master_curve=master)
    # ---- channels at the maxima (finest level available at the grid point nearest L*)
    print('\nChannels at the grid point nearest the maximum (finest level run there): MFP / heat capacity')
    out['channels'] = {}
    for Tm in br:
        Ls = [L for L in L_GRID if f'{Tm}_{L:g}' in out['R_inf']]
        Ln = min(Ls, key=lambda L: abs(math.log(L / out['peaks'][str(Tm)]['L_star'])))
        r = next((res[(Tm, Ln, lev)] for lev in reversed(levels_all) if (Tm, Ln, lev) in res), None)
        if r and r['R_2nd']:
            fm, fc = r['R_lambda_only'] / r['R_2nd'], r['R_C_only'] / r['R_2nd']
            out['channels'][str(Tm)] = dict(L=Ln, level=r['level'], MFP=fm, C=fc)
            print(f'    T_m = {Tm} K, L = {Ln:g} nm ({r["level"]}): MFP {100 * fm:5.1f} %, C {100 * fc:5.1f} %')
    # ---- rule B
    fb = WORK_S / f'{scheme}_bias_tm{BIAS_POINT[0]}_{BIAS_POINT[2]}_L{BIAS_POINT[1]:g}.json'
    if fb.exists():
        b = json.loads(fb.read_text())['rows']
        ref = next(x for x in b if abs(x['delta'] - 20.0) < 1e-9)
        print(f'\nRule B  bias law at T_m = 300 K, L = 100 nm ({BIAS_POINT[2]}): (R/delta) / (R/delta at 20 K)')
        regime = []
        for x in b:
            q = (x['R'] / x['delta']) / (ref['R'] / ref['delta'])
            x['ratio'] = q
            if abs(q - 1) <= B_LIMIT:
                regime.append(x['delta'])
            print(f'    delta = {x["delta"]:5.1f} K   R = {x["R"]:+.6f} %   ratio {q:.4f}')
        print(f'    second-order regime (within 5 %): delta = {", ".join(f"{d:g}" for d in regime)} K')
        out['bias'] = dict(rows=b, second_order_regime=regime)
    not_conv = [k for k, r in res.items() if not r['converged']]
    out['not_converged'] = [list(k) for k in not_conv]
    print(f'\nruns: {len(res)} ({len(not_conv)} not converged)')
    (WORK_S / 'specmap_summary.json').write_text(json.dumps(out, indent=2))
    with open(WORK_S / 'specmap_map.csv', 'w') as fh:
        fh.write('T_m_K,L_nm,R_inf,R_err,levels,R_2level,k_inf,R_q4_2level,k_q4_2level\n')
        for Tm in TM_ALL:
            for L in L_GRID:
                k = f'{Tm}_{L:g}'
                if k in out['R_inf']:
                    fh.write(f'{Tm},{L:g},{out["R_inf"][k]},{out["R_err"][k]},{out["R_levels"][k]},'
                             f'{out["R_2level"][k]},{out["k_inf"][k]},{out["R_q4"][k]},{out["k_q4"][k]}\n')
    print(f'written: {WORK_S}/specmap_summary.json and specmap_map.csv')
    return 0


def main():
    ap = argparse.ArgumentParser(description='Paper 6: rectification map with the converged phonon spectrum.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('check', 'materials', 'run', 'summary'):
        p = sub.add_parser(name)
        p.add_argument('--scheme', default=None, choices=['log8', 'log16'],
                       help='force a grouping (tests only; the default is the result of rule NB)')
        p.add_argument('--phonon', default=None, help='folder of the mode tables (materials only)')
        if name == 'run':
            p.add_argument('--stage', required=True, choices=['map', 'peak', 'bias'])
            p.add_argument('--part', default='1/1')
            p.add_argument('--force', action='store_true')
    a = ap.parse_args()
    return {'check': cmd_check, 'materials': cmd_materials, 'run': cmd_run, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
