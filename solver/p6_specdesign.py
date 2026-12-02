#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_specdesign.py  --  Paper 6: the single-pore design scan (Section 4.6) and the rectification
                      density maps (Section 4.3) with the converged phonon spectrum
=========================================================================================

WHY
    Sections 4.3 and 4.6 of the paper were computed with four phonon groups (Stage 2a maps,
    Stage 3 design scan). p6_groups.py (rule NB) fixes the converged grouping (log8 or log16);
    p6_specmap.py recomputes the temperature map with it. This script recomputes the other two
    results the paper reports, at 300 K (bias 310/290 K), with the converged grouping AND with
    the four-group model on the SAME meshes, so the comparison is like for like.

WHAT IT COMPUTES (fixed 23 November 2026, before any run)
    stage scan    the Stage 3 grid: pore radius r = 0.10 ... 0.30 L, pore centre x_p = 0.15 ...
                  0.50 L with a gap x_p - r >= 0.04 L to the hot contact (35 designs), at
                  L = 30 and 100 nm, mesh G6c sizing (p6_design.design_mesh), with q4 and with
                  the converged grouping (140 runs).
    stage verify  for each L, the three designs with the largest converged R and the reference
                  design (x_p = 0.35, r = 0.18), on G7c sizing, both groupings; two-point h -> 0
                  (G6c -> G7c, first order, as in Stage 3).
    stage maps    reference design and its centred control (x_p = 0.50, r = 0.18), L = 100 nm,
                  G6c, both groupings: the second-order R, the rectification density per cell,
                  its MFP and heat-capacity channels, and the MFP channel split by decades of
                  the group mean free path (for q4: by group).

RULES (pre-registered)
    C0  machine check of the fast solver: R(G3 archived, 100 nm, frozen material) =
        +0.110267053 % within 2e-9.
    C1  the grouping is the one chosen by rule NB of p6_groups (--scheme only for tests).
    S1  symmetry: every centred design (x_p = 0.50) gives |R| <= 0.002 % (both groupings).
    S2  (reported) design law of Stage 3: for each radius, R is fitted as s(r) (0.5 - x_p) by
        least squares; the largest relative residual is reported, with the slopes s(r).
    S3  (reported) the grid maximum and its ratio to the reference design, both groupings;
        the ratio converged / four-group for every design.
    M1  the density sums to R: |sum of the cell densities + contact part - R| <= 1e-9 |R|.
    M2  the channels add up: |R_MFP + R_C - R| <= 1e-6 |R| and |sum of the decade (group)
        parts - R_MFP| <= 1e-6 |R_MFP| (second order is linear in the MFP derivatives).
    M3  the centred control gives |R| <= 0.002 %.

USAGE (in the p6_tempmap folder where p6_groups and p6_specmap have run)
    python p6_specdesign.py check                       # C0, C1, materials, meshes
    python p6_specdesign.py run --stage scan --part 1/4     # parallel parts
    python p6_specdesign.py run --stage verify --part 1/4   # after the scan
    python p6_specdesign.py run --stage maps                # one process
    python p6_specdesign.py summary
    Cost (log8, 2 threads per process): G6c ~6-8 min / 5.6 GB, G7c ~20 min / ~13 GB, q4 a few
    minutes; scan ~11 h of one process (~3 h with 4), verify ~1 h with 4, maps ~30 min.

Prepared with Claude for O. Soubai, 23 November 2026. Uses p6_groups.py (v2), p6_fastsolve.py,
p6_design.py (meshes) and p6_specmap.py (grouping choice); the frozen code is not changed.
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
import p6_adjoint as pa                                              # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_fastsolve as fs                                            # noqa: E402
import p6_design as pd                                               # noqa: E402

WORK_D = BASE / 'work' / 'specdesign'
LS = [30.0, 100.0]
TM = 300
REF = pd.REFERENCE                       # (0.35, 0.18)
CENTRED = (0.50, 0.18)
SCAN_LEVEL, VERIFY_LEVEL = 'G6c', 'G7c'
TOP = 3
COST = {('q4', 'G6c'): 1, ('conv', 'G6c'): 6, ('q4', 'G7c'): 3, ('conv', 'G7c'): 16}


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. grouping, materials, cases
# ========================================================================================
def chosen_scheme(args):
    """Rule C1: grouping of rule NB of p6_groups (work/groups/groups_summary.json)."""
    f = g.WORK_N / 'groups_summary.json'
    nb = json.loads(f.read_text()).get('converged_scheme') if f.exists() else None
    if args.scheme:
        return args.scheme, (f'grouping {args.scheme} FORCED with --scheme (rule NB says: {nb})'
                             if args.scheme != nb else f'grouping {nb} (rule NB)')
    if nb is None:
        return None, 'rule NB of p6_groups not available: run p6_groups first'
    return nb, f'grouping {nb} (chosen by rule NB of p6_groups)'


def material(scheme):
    return g.material_path(TM, scheme)


def tag(x, r):
    return f'x{x:.2f}_r{r:.2f}'


def res_path(stage, model, L, x, r):
    return WORK_D / stage / f'{model}_L{L:g}_{tag(x, r)}.json'


def load_stage(stage):
    out = {}
    for f in sorted((WORK_D / stage).glob('*.json')):
        q = json.loads(f.read_text())
        out[(q['model'], q['L_nm'], round(q['x_p'], 2), round(q['r'], 2))] = q
    return out


def scan_cases():
    return [(model, L, x, r) for model in ('q4', 'conv') for L in LS for x, r in pd.grid()]


def verify_cases(scan):
    """The TOP designs with the largest converged R at each L, plus the reference design."""
    cases = []
    for L in LS:
        conv = [q for k, q in scan.items() if k[0] == 'conv' and k[1] == L]
        if len(conv) < len(pd.grid()):
            continue
        best = sorted(conv, key=lambda q: -q['R'])[:TOP]
        designs = [(round(q['x_p'], 2), round(q['r'], 2)) for q in best]
        if (round(REF[0], 2), round(REF[1], 2)) not in designs:
            designs.append((round(REF[0], 2), round(REF[1], 2)))
        cases += [(model, L, x, r) for model in ('q4', 'conv') for x, r in designs]
    return cases


# ========================================================================================
# 2. solves
# ========================================================================================
def solve_design(model, scheme, L, x, r, level):
    nodes, tri = pd.design_mesh(level, x, r)
    zp = material('q4' if model == 'q4' else scheme)
    t1 = time.monotonic()
    q = g.solve_case(nodes, tri, L, zp, solver='schur')
    q.update(model=model, scheme='q4' if model == 'q4' else scheme, L_nm=L, x_p=x, r=r, level=level,
             triangles=int(len(tri)), seconds=round(time.monotonic() - t1, 1))
    return q


def solve_maps(model, scheme, x, r, L=100.0, level=SCAN_LEVEL):
    """Second order with the density per cell, MFP and heat-capacity channels, and the MFP
    channel split by decades of Lambda_g (q4: by group); one factorisation for all."""
    nodes, tri = pd.design_mesh(level, x, r)
    zp = material('q4' if model == 'q4' else scheme)
    disc = ps.ScaledDiscretisation(nodes, tri, L, material_zip=zp)
    fs.install(pa)
    fs.CONTEXT['disc'] = disc
    try:
        base = disc.mat_frozen
        so = disc.second_order(pa.ChannelMaterial(base, 'full'))
        lu = so['lu']
        lo = disc.second_order(pa.ChannelMaterial(base, 'lambda_only'), lu=lu)
        co = disc.second_order(pa.ChannelMaterial(base, 'C_only'), lu=lu)
        lam = base.lam0 * 1e9
        if model == 'q4':
            bands = [(f'group {k + 1}', np.arange(len(lam)) == k) for k in range(len(lam))]
        else:
            k0, k1 = int(math.floor(math.log10(lam.min()))), int(math.ceil(math.log10(lam.max())))
            bands = [(f'{10.0 ** k:g}-{10.0 ** (k + 1):g} nm', (lam >= 10.0 ** k) & (lam < 10.0 ** (k + 1)))
                     for k in range(k0, k1)]
            bands = [b for b in bands if b[1].any()]
        parts = []
        for name, mask in bands:
            m = pa.ChannelMaterial(base, 'lambda_only')
            m.lam_mask = mask                                  # MFP channel of these groups only
            rb = disc.second_order(m, lu=lu)['R']
            kap = float((base.k[2] * mask).sum() / base.k[2].sum())
            parts.append(dict(band=name, groups=int(mask.sum()), kappa_share=kap, R=rb))
        xc = disc.centers[:, 0]
        row = dict(model=model, scheme='q4' if model == 'q4' else scheme, x_p=x, r=r, L_nm=L, level=level,
                   cells=int(disc.nc), groups=int(disc.G), R=so['R'], R_MFP=lo['R'], R_C=co['R'],
                   contact_part=so['contact_part'], density_sum=float(so['density'].sum()),
                   hot_half=float(so['density'][xc < 0.5].sum()), cold_half=float(so['density'][xc >= 0.5].sum()),
                   bands=parts, k_linear=so['I1'])
        fields = dict(nodes=nodes, triangles=tri, area=disc.area, centers=disc.centers, density=so['density'],
                      density_MFP=lo['density'], density_C=co['density'])
    finally:
        fs.CONTEXT.pop('disc', None)
    return row, fields


# ========================================================================================
# 3. commands
# ========================================================================================
def cmd_check(args):
    print('=' * 96)
    print('CHECK p6_specdesign   python', sys.version.split()[0])
    print('=' * 96)
    scheme, note = chosen_scheme(args)
    print(f'C1  {note}')
    if scheme is None:
        return 1
    if not pa.check_frozen():
        return 1
    g.apply_patches()
    nodes3, tri3 = pa.load_mesh('G3', 'left_direct')
    r = g.solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='schur')
    c0 = abs(r['R'] - g.R_G3_ARCHIVED) < 2e-9 and r['converged']
    print(f'C0  {ok(c0)}  R(G3 archived) = {r["R"]:+.9f} %')
    mats = all(material(s).exists() for s in ('q4', scheme))
    print(f'    {ok(mats)}  materials {material("q4").name}, {material(scheme).name}')
    nodes, tri = pd.design_mesh(SCAN_LEVEL, *REF)
    good_mesh, info = pd.check_design_mesh(nodes, tri, *REF)
    print(f'    {ok(good_mesh)}  reference design mesh {SCAN_LEVEL}: {info}')
    all_ok = c0 and mats and good_mesh
    print(f'\n{len(scan_cases())} scan runs (35 designs x 2 sizes x 2 groupings), then verify and maps')
    print('CHECK', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    return 0 if all_ok else 1


def cmd_run(args):
    scheme, note = chosen_scheme(args)
    if scheme is None:
        print(note)
        return 1
    g.apply_patches()
    print(f'{note}; stage {args.stage}', flush=True)
    if args.stage == 'maps':
        out = WORK_D / 'maps'
        out.mkdir(parents=True, exist_ok=True)
        for model in ('q4', 'conv'):
            for x, r in (REF, CENTRED):
                f = out / f'{model}_{tag(x, r)}.json'
                if f.exists() and not args.force:
                    print(f'maps {model} {tag(x, r)}: done - skipped')
                    continue
                t1 = time.monotonic()
                row, fields = solve_maps(model, scheme, x, r)
                row['seconds'] = round(time.monotonic() - t1, 1)
                np.savez_compressed(out / f'fields_{model}_{tag(x, r)}.npz', **fields)
                f.write_text(json.dumps(row, indent=2))
                print(f'maps {model:4s} {tag(x, r)} ({row["groups"]} groups): R {row["R"]:+.6f} %  MFP {row["R_MFP"]:+.6f}  '
                      f'C {row["R_C"]:+.6f}  hot half {row["hot_half"]:+.4f}  cold half {row["cold_half"]:+.4f}  '
                      f'[{row["seconds"]} s]', flush=True)
        return 0
    if args.stage == 'scan':
        cases = scan_cases()
        level = SCAN_LEVEL
    else:
        cases = verify_cases(load_stage('scan'))
        level = VERIFY_LEVEL
        if not cases:
            print('the scan is not complete yet')
            return 1
    cases.sort(key=lambda c: -COST[(c[0], level)])
    i, P = (int(v) for v in args.part.split('/'))
    mine = [c for k, c in enumerate(cases) if k % P == i - 1]
    print(f'part {i}/{P}: {len(mine)} of {len(cases)} cases', flush=True)
    (WORK_D / args.stage).mkdir(parents=True, exist_ok=True)
    for model, L, x, r in mine:
        f = res_path(args.stage, model, L, x, r)
        if f.exists() and not args.force:
            print(f'{args.stage} {model} L = {L:g} {tag(x, r)}: done - skipped', flush=True)
            continue
        q = solve_design(model, scheme, L, x, r, level)
        tmp = f.with_suffix('.tmp')
        tmp.write_text(json.dumps(q, indent=2))
        tmp.replace(f)
        print(f'{args.stage} {model:4s} {level} L = {L:5g} nm {tag(x, r)}  ({q["groups"]} groups)  R {q["R"]:+.6f} %  '
              f'k {q["k_linear"]:.4f} W/mK  [{q["seconds"]} s]' + ('' if q['converged'] else '  NOT CONVERGED'),
              flush=True)
    return 0


def cmd_summary(args):
    scheme, note = chosen_scheme(args)
    if scheme is None:
        print(note)
        return 1
    scan, ver = load_stage('scan'), load_stage('verify')
    out = dict(scheme=scheme, note=note, scan={}, verify={}, maps={})
    allS1 = True
    for L in LS:
        for model in ('q4', 'conv'):
            sub = {(k[2], k[3]): q for k, q in scan.items() if k[0] == model and k[1] == L}
            if not sub:
                continue
            name = 'four groups (q4)' if model == 'q4' else f'converged ({scheme})'
            print('=' * 100)
            print(f'R (%) at L = {L:g} nm, 310/290 K, G6c sizing, {name} (rows r/L, columns x_p/L)')
            print('=' * 100)
            print(f'{"r":>6s} ' + ' '.join(f'{x:>9.2f}' for x in pd.CENTRES))
            for r in pd.RADII:
                print(f'{r:6.2f} ' + ' '.join(f'{sub[(round(x, 2), round(r, 2))]["R"]:+9.5f}'
                                              if (round(x, 2), round(r, 2)) in sub else f'{"":>9s}' for x in pd.CENTRES))
            ctrl = [q for (x, r), q in sub.items() if abs(x - 0.5) < 1e-9]
            s1 = all(abs(q['R']) <= 0.002 for q in ctrl)
            allS1 &= s1
            # S2: R = s(r) (0.5 - x_p), least squares through the origin, per radius
            slopes, worst = {}, 0.0
            for r in pd.RADII:
                pts = [(0.5 - x, q['R']) for (x, rr), q in sub.items() if abs(rr - r) < 1e-9 and x < 0.5 - 1e-9]
                if len(pts) >= 2:
                    u = np.array([p[0] for p in pts])
                    v = np.array([p[1] for p in pts])
                    s = float(u @ v / (u @ u))
                    slopes[r] = s
                    worst = max(worst, float(np.max(np.abs(v - s * u) / np.abs(v))))
            best = max(sub.values(), key=lambda q: q['R'])
            ref = sub.get((round(REF[0], 2), round(REF[1], 2)))
            print(f'S1 {ok(s1)}  centred controls: ' + ', '.join(f'r={q["r"]:.2f}: {q["R"]:+.5f}' for q in ctrl))
            print('S2  slopes s(r) (% per unit 0.5 - x_p): ' + ', '.join(f'{r:.2f}: {s:.3f}' for r, s in slopes.items())
                  + f'   largest relative residual {100 * worst:.1f} %')
            print(f'S3  grid maximum R = {best["R"]:+.5f} % at x_p = {best["x_p"]:.2f}, r = {best["r"]:.2f}'
                  + (f';  reference {ref["R"]:+.5f} %  -> best / reference {best["R"] / ref["R"]:.2f}' if ref else ''))
            out['scan'][f'{model}_L{L:g}'] = dict(slopes={f'{r:.2f}': s for r, s in slopes.items()}, law_residual=worst,
                                                 best=dict(x_p=best['x_p'], r=best['r'], R=best['R']),
                                                 reference=ref['R'] if ref else None, S1=s1)
        both = [(k, q, scan.get(('q4',) + k[1:])) for k, q in scan.items() if k[0] == 'conv' and k[1] == L]
        rat = [q['R'] / q4['R'] for k, q, q4 in both if q4 and abs(k[2] - 0.5) > 1e-9 and q4['R']]
        if rat:
            print(f'\nS3  converged / four-group R over the {len(rat)} off-centre designs at L = {L:g} nm: '
                  f'{min(rat):.3f} ... {max(rat):.3f} (median {np.median(rat):.3f})\n')
            out['scan'][f'ratio_L{L:g}'] = dict(min=min(rat), max=max(rat), median=float(np.median(rat)))
    if ver:
        print('Verification (G7c sizing), two-point h -> 0 from G6c and G7c:')
        for k, q7 in sorted(ver.items()):
            q6 = scan.get(k)
            if not q6:
                continue
            Rinf = q7['R'] + (q7['R'] - q6['R']) * q7['h'] / (q6['h'] - q7['h'])
            key = f'{k[0]}_L{k[1]:g}_{tag(k[2], k[3])}'
            out['verify'][key] = dict(R_G6c=q6['R'], R_G7c=q7['R'], R_inf=Rinf,
                                      MFP_share=q7['R_lambda_only'] / q7['R_2nd'], C_share=q7['R_C_only'] / q7['R_2nd'])
            ref = ' (reference)' if (k[2], k[3]) == (round(REF[0], 2), round(REF[1], 2)) else ''
            print(f'    {k[0]:4s} L = {k[1]:5g} nm  x_p {k[2]:.2f}  r {k[3]:.2f}:  G6c {q6["R"]:+.5f}  G7c {q7["R"]:+.5f}  '
                  f'-> {Rinf:+.5f} %   MFP {100 * q7["R_lambda_only"] / q7["R_2nd"]:.1f} %  '
                  f'C {100 * q7["R_C_only"] / q7["R_2nd"]:.1f} %{ref}')
    mp = WORK_D / 'maps'
    if mp.exists():
        print('\nDensity maps (L = 100 nm, G6c):')
        for f in sorted(mp.glob('*_x*.json')):
            q = json.loads(f.read_text())
            m1 = abs(q['density_sum'] + q['contact_part'] - q['R']) <= 1e-9 * max(abs(q['R']), 1e-12) or abs(q['R']) < 1e-9
            m2a = abs(q['R_MFP'] + q['R_C'] - q['R']) <= 1e-6 * max(abs(q['R']), 1e-12) or abs(q['R']) < 1e-9
            sb = sum(b['R'] for b in q['bands'])
            m2b = abs(sb - q['R_MFP']) <= 1e-6 * max(abs(q['R_MFP']), 1e-12) or abs(q['R_MFP']) < 1e-9
            centred = abs(q['x_p'] - 0.5) < 1e-9
            m3 = (abs(q['R']) <= 0.002) if centred else True
            print(f'  {q["model"]:4s} {tag(q["x_p"], q["r"])}: R {q["R"]:+.6f} %  MFP {q["R_MFP"]:+.6f}  C {q["R_C"]:+.6f}  '
                  f'hot half {q["hot_half"]:+.4f}  cold half {q["cold_half"]:+.4f}   M1 {ok(m1)}  M2 {ok(m2a and m2b)}'
                  + (f'  M3 {ok(m3)}' if centred else ''))
            if not centred and abs(q['R_MFP']) > 0:
                print('        MFP channel by ' + ('group' if q['model'] == 'q4' else 'decade of Lambda_g') + ': ' +
                      ', '.join(f'{b["band"]} {100 * b["R"] / q["R_MFP"]:.1f} % (kappa {100 * b["kappa_share"]:.0f} %)'
                                for b in q['bands']))
            out['maps'][f'{q["model"]}_{tag(q["x_p"], q["r"])}'] = dict(q, M1=m1, M2=m2a and m2b, M3=m3)
    print(f'\nS1 overall: {ok(allS1)}')
    WORK_D.mkdir(parents=True, exist_ok=True)
    (WORK_D / 'specdesign_summary.json').write_text(json.dumps(out, indent=2))
    print(f'written: {WORK_D}/specdesign_summary.json')
    return 0


def main():
    ap = argparse.ArgumentParser(description='Paper 6: design scan and density maps with the converged spectrum.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('check', 'run', 'summary'):
        p = sub.add_parser(name)
        p.add_argument('--scheme', default=None, choices=['log8', 'log16'], help='tests only (default: rule NB)')
        if name == 'run':
            p.add_argument('--stage', required=True, choices=['scan', 'verify', 'maps'])
            p.add_argument('--part', default='1/1')
            p.add_argument('--force', action='store_true')
    a = ap.parse_args()
    return {'check': cmd_check, 'run': cmd_run, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
