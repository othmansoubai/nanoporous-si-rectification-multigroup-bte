#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_sizemap.py  --  Paper 6, Stage 2b (part 1): rectification versus cell size L and bias
=====================================================================================

QUESTION
--------
At 310/290 K the single off-centre pore of side L = 100 nm rectifies R = 0.127 % (continuum).
How does R depend on the size of the cell, and which phonon groups carry it at each size?
The model is scale-free except for the ratio Kn_g = Lambda_g / L of each group's mean free
path to the cell size, so changing L moves all four silicon groups along the gray kernel
K(Kn) of Stage 1/2a at once. The theory predicts R -> 0 for L -> 0 (ballistic null) and for
L -> infinity (diffusive null), with a maximum in between. This script computes R(L) with the
COUPLED four-group solver (no independent-channel approximation), plus:
  - the mean-free-path / heat-capacity channel split and the four group shares at each L,
  - the bias dependence R(delta) at L = 100 nm (how far the second-order law R ~ delta holds).

METHOD
------
The exact steady solver of p6_adjoint (frozen upwind scheme, Newton/chord) with the cell size
as a parameter: L enters the discrete equations only through L/Lambda in the collision term
and through the current k = I L / Delta T, so the same mesh (in units of L) serves every size.
Each size is solved on the three finest Stage 0 levels (G5c, G6c, G7c) and extrapolated to
h -> 0 at first order (the order measured by the mesh-noise study: p = 0.98).

PRE-REGISTERED RULES (fixed 10 Nov 2026, before any size scan was run)
  V1  at L = 100 nm the scaled solver reproduces the Stage 2a value on G3 exactly
      (R = +0.110267053 %, |difference| < 2e-9 pp).
  V2  scaling identity (gray material): (Kn = 0.3 at L = 100 nm) and (Lambda doubled at
      L = 200 nm) give the same R and the same suppression S to 1e-9 relative.
  E   extrapolation at each L: first-order least-squares fit R = R_inf + a h over the levels
      that RESOLVE group 1 (Lambda_1 >= 2 h_max on that mesh); with 3 resolved levels the
      standard error comes from the fit residual, with 2 levels it is a two-point Richardson
      value without error bar; with < 2 resolved levels the size is reported as unresolved.
      The mesh-noise level measured at L = 100 nm (0.0006 pp, i.e. 0.5 % of R) is added in
      quadrature as a floor, scaled with |R|.
  B   bias law: R(delta)/delta relative to delta = 20 K is reported for delta = 5 ... 90 K;
      "second-order regime" = the deltas for which it stays within 5 %. (The material table spans
      250-350 K, so the largest bias is 90 K = 345/255 K.)

SUBCOMMANDS
  selftest   V1, V2 and a size sanity check (~30 s)
  run        size scan for the requested levels (one results file per level -> run levels
             in parallel processes); resumable
  bias       bias scan at L = 100 nm on one level
  summary    tables, rule E, rule B, optional overlay of the independent-channel prediction
             from the Stage 2a kernel; JSON/CSV and Fig_sizemap (140 mm, 300 dpi)

Prepared with Claude for O. Soubai, 10 Nov 2026. Every number comes from running it.
"""

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_adjoint as pa                                     # noqa: E402  (same folder)

WORK = BASE / 'work' / 'sizemap'
L_DEFAULT = [10, 20, 30, 50, 70, 100, 150, 200, 300, 500, 1000]     # cell sizes in nm
DELTAS = [5, 10, 20, 40, 60, 80, 90]     # biases in K around T0 = 300 K (material table spans 250-350 K)
NOISE_REL = 0.0006 / 0.127            # mesh-noise floor measured at L = 100 nm (Stage 0b), relative
CHANNELS = ('lambda_only', 'C_only', 'lambda_g1', 'lambda_g2', 'lambda_g3', 'lambda_g4')


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. the exact steady solver with the cell size as a parameter
# ========================================================================================
class ScaledDiscretisation(pa.Discretisation):
    """
    Same operator as p6_adjoint.Discretisation, for a square cell of side L_nm (nanometres).
    The mesh is in units of L, so only the collision term (L / Lambda) and the current
    (k = I L / Delta T) change; both use self.L, which is reset here before the current
    weights are rebuilt.
    """

    def __init__(self, nodes, tri, L_nm, material_zip=pa.MATERIAL):
        super().__init__(nodes, tri, material_zip=material_zip)
        self.L = L_nm / 1e9                    # L_nm = 100 gives exactly the frozen 1e-7 m
        self.mesh['L'] = self.L
        self._build_current()


def hmax_of(disc):
    """Largest cell edge (units of L), from the largest triangle area."""
    return math.sqrt(2.0 * float(disc.area.max()))


def silicon_groups():
    """Lambda_g (nm), alpha_g and kappa_g of the four silicon groups at 300 K (frozen material)."""
    kn100, alpha, kappa = pa.real_groups()                 # Kn at L = 100 nm
    return [k * pa.L_NM for k in kn100], alpha, kappa


def solve_size(nodes, tri, L_nm, channels=True):
    """Coupled solve at one size: Newton pair, second order, optional channel split."""
    disc = ScaledDiscretisation(nodes, tri, L_nm)
    mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
    so = disc.second_order(mat)
    lu = so['lu']
    _, kf, inf_f = disc.newton(mat, 310.0, 290.0, x0=pa.DELTA * so['x1'], lu0=lu)
    _, kr, inf_r = disc.newton(mat, 290.0, 310.0, x0=-pa.DELTA * so['x1'], lu0=lu)
    lam, _, kappa = silicon_groups()
    hmax = hmax_of(disc)
    out = dict(L_nm=float(L_nm), cells=int(disc.nc), h=disc.h, hmax=hmax,
               kn=[l / L_nm for l in lam], lam1_over_hmax=lam[0] / (hmax * L_nm),
               lam2_over_hmax=lam[1] / (hmax * L_nm),
               resolved=bool(lam[0] >= 2.0 * hmax * L_nm),
               kF=kf, kR=kr, R=pa.signed_R(kf, kr), R_2nd=so['R'], k_linear=so['I1'],
               S=so['I1'] / float(sum(kappa)), contact_part=so['contact_part'],
               converged=bool(inf_f['converged'] and inf_r['converged']))
    if channels:
        for mode in CHANNELS:
            out['R_' + mode] = disc.second_order(pa.ChannelMaterial(disc.mat_frozen, mode), lu=lu)['R']
    del disc, so, lu
    return out


# ========================================================================================
# 2. selftest
# ========================================================================================
def cmd_selftest(args):
    print('=' * 78)
    print('SELFTEST p6_sizemap   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 78)
    print('\nT0  frozen sources and material')
    if not pa.check_frozen():
        return 1
    all_ok = True
    nodes, tri = pa.load_mesh('G3', 'left_direct')

    print('\nV1  L = 100 nm reproduces the Stage 2a value (G3)')
    r = solve_size(nodes, tri, 100.0, channels=False)
    v1 = abs(r['R'] - 0.110267053) < 2e-9 and r['converged']
    all_ok &= v1
    print(f'    {ok(v1)}  R = {r["R"]:+.9f} %  (Stage 2a +0.110267053 %)')

    print('\nV2  scaling identity, gray material: Kn = 0.3 at L = 100 nm  vs  Lambda x2 at L = 200 nm')
    res = []
    for kn_file, L_nm in ((0.3, 100.0), (0.6, 200.0)):           # Lambda0 = kn_file x 100 nm
        gz = pa.write_gray_zip(WORK / 'selftest' / f'gray_kn{kn_file}_a-0.10.zip', kn_file, -0.10)
        d = ScaledDiscretisation(nodes, tri, L_nm, material_zip=gz)
        so = d.second_order(pa.ChannelMaterial(d.mat_frozen, 'full'))
        kbulk = 0.5 * pa.C_TOT * pa.V0 * kn_file * pa.L_NM * 1e-9
        res.append((so['R'], so['I1'] / kbulk))
    eR = abs(res[0][0] - res[1][0]) / abs(res[0][0])
    eS = abs(res[0][1] - res[1][1]) / abs(res[0][1])
    v2 = eR < 1e-9 and eS < 1e-9
    all_ok &= v2
    print(f'    {ok(v2)}  R {res[0][0]:+.10f} vs {res[1][0]:+.10f} % (rel {eR:.1e});  '
          f'S {res[0][1]:.10f} vs {res[1][1]:.10f} (rel {eS:.1e})')

    print('\nT3  sizes: Kn of the four silicon groups and group-1 resolution on this mesh (G3)')
    lam, alpha, kappa = silicon_groups()
    print('    Lambda_g = ' + ', '.join(f'{l:.1f}' for l in lam) + ' nm;  alpha_g = ' +
          ', '.join(f'{a:+.4f}' for a in alpha))
    for L_nm in (10, 100, 1000):
        r = solve_size(nodes, tri, float(L_nm), channels=False)
        print(f'    L = {L_nm:5d} nm  Kn_g = ' + ', '.join(f'{k:8.3g}' for k in r['kn']) +
              f'   Lambda_1/h_max = {r["lam1_over_hmax"]:6.2f}   R = {r["R"]:+.5f} %   S = {r["S"]:.4f}')
    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# 3. run (size scan) and bias scan
# ========================================================================================
def res_path(level):
    return WORK / f'size_{level}.json'


def load(level=None):
    files = [res_path(level)] if level else sorted(WORK.glob('size_G*.json'))
    out = []
    for p in files:
        if p.exists():
            out += json.loads(p.read_text())
    return out


def cmd_run(args):
    WORK.mkdir(parents=True, exist_ok=True)
    if not pa.check_frozen():
        return 1
    for level in args.levels:
        nodes, tri = pa.load_mesh(level, 'left_direct', args.mesh_root)
        rows = load(level)
        done = {r['L_nm'] for r in rows}
        for L_nm in args.L:
            if float(L_nm) in done and not args.force:
                print(f'{level:4s} L = {L_nm:6g} nm: already done - skipped', flush=True)
                continue
            t1 = time.monotonic()
            r = solve_size(nodes, tri, float(L_nm))
            r.update(level=level, seconds=round(time.monotonic() - t1, 1))
            rows = [x for x in rows if x['L_nm'] != float(L_nm)] + [r]
            res_path(level).write_text(json.dumps(sorted(rows, key=lambda x: x['L_nm']), indent=2))
            flag = '' if r['resolved'] else '   * group 1 under-resolved on this mesh'
            print(f'{level:4s} L = {L_nm:6g} nm  R {r["R"]:+.6f} %  (2nd order {r["R_2nd"]:+.6f}, '
                  f'MFP {r["R_lambda_only"]:+.6f}, C {r["R_C_only"]:+.6f})  S {r["S"]:.4f}  '
                  f'Lambda1/hmax {r["lam1_over_hmax"]:.2f}  [{r["seconds"]} s]{flag}', flush=True)
    print(f'\nWritten: {WORK}/size_<level>.json   Next: python p6_sizemap.py summary')
    return 0


def cmd_bias(args):
    WORK.mkdir(parents=True, exist_ok=True)
    if not pa.check_frozen():
        return 1
    nodes, tri = pa.load_mesh(args.level, 'left_direct', args.mesh_root)
    disc = ScaledDiscretisation(nodes, tri, 100.0)
    mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
    so = disc.second_order(mat)
    rows = []
    for d in args.deltas:
        t1 = time.monotonic()
        TL, TR = pa.T0 + d / 2.0, pa.T0 - d / 2.0
        _, kf, i1 = disc.newton(mat, TL, TR, x0=d * so['x1'], lu0=so['lu'])
        _, kr, i2 = disc.newton(mat, TR, TL, x0=-d * so['x1'], lu0=so['lu'])
        R = pa.signed_R(kf, kr)
        rows.append(dict(level=args.level, delta=float(d), TH=TL, TC=TR, kF=kf, kR=kr, R=R,
                         R_second_order=so['R'] * d / pa.DELTA,
                         converged=bool(i1['converged'] and i2['converged'])))
        print(f'{args.level} delta = {d:5.1f} K ({TL:.1f}/{TR:.1f} K)  R = {R:+.6f} %   '
              f'second-order law {so["R"] * d / pa.DELTA:+.6f} %   [{time.monotonic() - t1:.1f} s]', flush=True)
    (WORK / f'bias_{args.level}.json').write_text(json.dumps(rows, indent=2))
    print(f'\nWritten: {WORK}/bias_{args.level}.json')
    return 0


# ========================================================================================
# 4. summary
# ========================================================================================
def extrapolate(points):
    """Rule E on the resolved points [(h, R)]: returns (R_inf, se or None, n, note)."""
    pts = sorted(points)
    if len(pts) < 2:
        return None, None, len(pts), 'unresolved (< 2 resolved levels)'
    h = np.array([p[0] for p in pts])
    y = np.array([p[1] for p in pts])
    A = np.vstack([np.ones_like(h), h]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    if len(pts) == 2:
        return float(c[0]), None, 2, 'two-point first-order value'
    r = y - A @ c
    s2 = float(r @ r) / (len(pts) - 2)
    se = math.sqrt(s2 * np.linalg.inv(A.T @ A)[0, 0])
    return float(c[0]), se, len(pts), 'first-order fit'


def kernel_prediction(path, Ls):
    """Independent-channel prediction from the Stage 2a kernel (finest level in the file)."""
    if not path or not Path(path).exists():
        return None
    with open(path) as f:
        rows = list(csv.DictReader(f))
    lev = sorted({r['level'] for r in rows}, key=lambda s: (len(s), s))[-1]
    rr = sorted([r for r in rows if r['level'] == lev], key=lambda r: float(r['kn']))
    lk = np.log([float(r['kn']) for r in rr])
    K = np.array([float(r['K']) for r in rr])
    S = np.array([float(r['S']) for r in rr])
    lam, alpha, kappa = silicon_groups()
    out = {}
    for L_nm in Ls:
        kn = np.log([l / L_nm for l in lam])
        if kn.min() < lk.min() or kn.max() > lk.max():
            continue
        Kg, Sg = np.interp(kn, lk, K), np.interp(kn, lk, S)
        w = np.array(kappa) * Sg
        out[L_nm] = float(np.sum(w * np.array(alpha) * Kg) / np.sum(w))
    return dict(level=lev, values=out)


def cmd_summary(args):
    rows = load()
    if not rows:
        print('no size results yet - run first')
        return 1
    levels = sorted({r['level'] for r in rows}, key=lambda s: -min(x['h'] for x in rows if x['level'] == s))
    Ls = sorted({r['L_nm'] for r in rows})
    print('=' * 112)
    print('RECTIFICATION vs CELL SIZE (coupled four-group Si, 310/290 K, upwind exact solver)')
    print('=' * 112)
    print(f'{"L (nm)":>7s} ' + ' '.join(f'{"R " + l:>11s}' for l in levels) +
          f' {"R_inf":>10s} {"+/-":>8s}  {"MFP %":>6s} {"C %":>6s}  {"g1 %":>6s} {"g2 %":>6s} {"g3 %":>6s} '
          f'{"g4 %":>6s}  {"S":>7s}  note')
    table = []
    for L in Ls:
        here = {r['level']: r for r in rows if r['L_nm'] == L}
        pts = [(r['h'], r['R']) for r in here.values() if r['resolved']]
        Rinf, se, n, note = extrapolate(pts)
        floor = NOISE_REL * abs(Rinf) if Rinf is not None else None
        err = math.sqrt(se ** 2 + floor ** 2) if (Rinf is not None and se is not None) else floor
        fin = min(here.values(), key=lambda r: r['h'])
        mfp = fin['R_lambda_only']
        shares = [100 * fin[f'R_lambda_g{g}'] / mfp if mfp else float('nan') for g in (1, 2, 3, 4)]
        row = dict(L_nm=L, R_by_level={l: here[l]['R'] for l in here}, R_inf=Rinf, err=err, n_resolved=n,
                   note=note, finest=fin['level'], MFP_share=100 * mfp / fin['R_2nd'],
                   C_share=100 * fin['R_C_only'] / fin['R_2nd'], group_shares=shares, S=fin['S'],
                   kn=fin['kn'], lam1_over_hmax_finest=fin['lam1_over_hmax'])
        table.append(row)
        cells = ' '.join(f'{here[l]["R"]:+11.6f}' + ('' if here[l]['resolved'] else '*') if l in here
                         else f'{"-":>11s}' for l in levels)
        print(f'{L:7g} {cells} ' + (f'{Rinf:+10.6f} {err:8.1e}' if Rinf is not None else f'{"-":>10s} {"-":>8s}') +
              f'  {row["MFP_share"]:6.1f} {row["C_share"]:6.1f}  ' + ' '.join(f'{s:6.1f}' for s in shares) +
              f'  {fin["S"]:7.4f}  {note}')
    print('(* = group 1 under-resolved on that mesh, Lambda_1 < 2 h_max; shares from the finest level;'
          ' error = fit SE (+) mesh-noise floor)')
    good = [t for t in table if t['R_inf'] is not None]
    summary = dict(levels=levels, table=table)
    if good:
        best = max(good, key=lambda t: abs(t['R_inf']))
        print(f'\nLargest |R_inf| on the scanned sizes: {best["R_inf"]:+.5f} % at L = {best["L_nm"]:g} nm '
              f'(Kn_g = ' + ', '.join(f'{k:.3g}' for k in best['kn']) + ')')
        summary['peak'] = dict(L_nm=best['L_nm'], R_inf=best['R_inf'])
    pred = kernel_prediction(args.kernel_csv, Ls)
    if pred:
        summary['independent_channel_prediction'] = pred
        print(f'\nIndependent-channel prediction from the Stage 2a kernel ({pred["level"]}) vs coupled R_inf:')
        for t in good:
            if t['L_nm'] in pred['values']:
                p = pred['values'][t['L_nm']]
                print(f'    L = {t["L_nm"]:6g} nm   independent {p:+.5f} %   coupled {t["R_inf"]:+.5f} %   '
                      f'ratio {p / t["R_inf"]:.3f}')
    bias = sorted(WORK.glob('bias_*.json'))
    if bias:
        b = json.loads(bias[-1].read_text())
        ref = next((x for x in b if abs(x['delta'] - 20.0) < 1e-9), None)
        if ref:
            print(f'\nRule B  bias law at L = 100 nm ({b[0]["level"]}): (R/delta) / (R/delta at 20 K)')
            regime = []
            for x in b:
                q = (x['R'] / x['delta']) / (ref['R'] / ref['delta'])
                if abs(q - 1) <= 0.05:
                    regime.append(x['delta'])
                print(f'    delta = {x["delta"]:5.1f} K   R = {x["R"]:+.6f} %   ratio {q:.4f}')
            print(f'    second-order regime (within 5 %): delta = {", ".join(f"{d:g}" for d in regime)} K')
            summary['bias'] = dict(rows=b, second_order_regime=regime)
    (WORK / 'sizemap_summary.json').write_text(json.dumps(summary, indent=2))
    with open(WORK / 'sizemap_table.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['L_nm'] + [f'R_{l}' for l in levels] + ['R_inf', 'err', 'MFP_share', 'C_share',
                                                            'g1', 'g2', 'g3', 'g4', 'S', 'note'])
        for t in table:
            w.writerow([t['L_nm']] + [t['R_by_level'].get(l) for l in levels] +
                       [t['R_inf'], t['err'], t['MFP_share'], t['C_share']] + t['group_shares'] + [t['S'], t['note']])
    make_figure(table, levels, rows, pred, WORK)
    print(f'\nWritten in {WORK}: sizemap_summary.json, sizemap_table.csv, Fig_sizemap.pdf/.png')
    return 0


def make_figure(table, levels, rows, pred, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 6.6, 'pdf.fonttype': 42})
    mm = 1 / 25.4
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 62 * mm), layout='constrained')
    cols = ['#9ca3af', '#6b7280', '#374151']
    for i, lev in enumerate(levels):
        rr = sorted([r for r in rows if r['level'] == lev], key=lambda r: r['L_nm'])
        ax[0].plot([r['L_nm'] for r in rr], [r['R'] for r in rr], 'o-', ms=2.5, lw=0.7,
                   color=cols[i % 3], label=lev)
    good = [t for t in table if t['R_inf'] is not None]
    if good:
        ax[0].errorbar([t['L_nm'] for t in good], [t['R_inf'] for t in good],
                       yerr=[t['err'] or 0 for t in good], fmt='D-', ms=3.2, lw=1.1, capsize=2,
                       color='#1f4e79', label='$h\\to0$ (coupled)')
    if pred:
        pl = sorted(pred['values'])
        ax[0].plot(pl, [pred['values'][L] for L in pl], '--', color='#b45309', lw=1.0,
                   label='independent groups (kernel)')
    ax[0].set_xscale('log')
    ax[0].set_xlabel('cell size $L$ (nm)')
    ax[0].set_ylabel('$R$ (%)')
    ax[0].axhline(0, color='0.7', lw=0.5)
    ax[0].set_title('(a) rectification vs size, 310/290 K', loc='left', fontsize=8)
    ax[0].legend(frameon=False)
    res_rows = [t for t in table if t['lam1_over_hmax_finest'] >= 2.0]     # resolved on the finest mesh
    Ls = [t['L_nm'] for t in res_rows]
    shares = np.array([t['group_shares'] for t in res_rows]) if res_rows else np.zeros((0, 4))
    for g, c in zip(range(4), ('#1f4e79', '#047857', '#b45309', '#7c3aed')):
        if len(Ls):
            ax[1].plot(Ls, shares[:, g], 'o-', ms=2.5, lw=0.9, color=c, label=f'group {g + 1} (% of MFP channel)')
    ax[1].plot(Ls, [t['C_share'] for t in res_rows], 's--', ms=2.5, lw=0.9, color='0.4',
               label='heat-capacity channel (% of $R$)')
    ax[1].set_xscale('log')
    ax[1].set_xlabel('cell size $L$ (nm)')
    ax[1].set_ylabel('share (%)')
    ax[1].set_title('(b) who rectifies (resolved sizes)', loc='left', fontsize=8)
    ax[1].legend(frameon=False, loc='center left')
    fig.savefig(out / 'Fig_sizemap.pdf', dpi=600)
    fig.savefig(out / 'Fig_sizemap.png', dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description='Paper 6 Stage 2b: rectification vs cell size and bias.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('selftest')
    r = sub.add_parser('run')
    r.add_argument('--levels', nargs='+', default=['G5c', 'G6c', 'G7c'])
    r.add_argument('--L', nargs='+', type=float, default=L_DEFAULT, help='cell sizes in nm')
    r.add_argument('--mesh-root', default=None)
    r.add_argument('--force', action='store_true')
    b = sub.add_parser('bias')
    b.add_argument('--level', default='G6c')
    b.add_argument('--deltas', nargs='+', type=float, default=DELTAS)
    b.add_argument('--mesh-root', default=None)
    s = sub.add_parser('summary')
    s.add_argument('--kernel-csv', default=None, help='Stage 2a work/kernel/kernel_adjoint.csv')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'run': cmd_run, 'bias': cmd_bias, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
