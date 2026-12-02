#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_fields.py  --  Paper 6: temperature and heat-flux fields of the reference cell (forward and
                  reverse bias, converged spectrum), for the figures
=========================================================================================

WHY
    The paper shows integrated results (R, kappa) and the rectification density, but never the
    physical fields: the temperature T(x, y), the heat flux J(x, y), and how far the phonons of
    different mean free paths are from local equilibrium. The production runs did not save these
    fields. This script recomputes the production states (same code, same mesh, same material) and
    keeps the fields. Nothing new is computed except quantities derived from the saved states.

WHAT IS COMPUTED (fixed 26 November 2026, before any run)
    reference design x_p = 0.35 L, r = 0.18 L, T_m = 300 K, bias 310/290 K (forward) and
    290/310 K (reverse), converged grouping log8 (37 groups), production G6c mesh:
        case 30_8    L = 30 nm,  8 directions  (the production discretisation)
        case 100_8   L = 100 nm, 8 directions  (the production discretisation; the map of Fig. 4)
        case 100_32  L = 100 nm, 32 directions (the same state with 32 directions: how much of the
                     pattern in the fields is ray effect)
    The forward and reverse states are those of p6_groups.solve_case (second order, then the two
    Newton solves started from it), so kF and kR are the production values.
    Saved per cell (fields_<case>.npz):
        T_F, T_R        collision temperature (the local temperature of the closure), K
        J_F, J_R        heat flux sum_g C_g v_g (1/N_d) sum_d s_d theta_gd, W m^-2 (x, y)
        Tb_F, Tb_R      temperature of each decade of group mean free path (1-10 nm, ..., 10-100
                        um): the temperature at which the equilibrium energy of the decade equals
                        its actual energy, sum C0_g eq_g(Tb) = sum C0_g theta_bar_g (Newton, 1e-10 K)
        Jb_F, Jb_R      heat flux carried by each decade, W m^-2
        nodes, triangles, area, centers, band names and edges, group table.

RULES (pre-registered)
    F0  inputs: p6_angular.py (25 Nov, md5 8eeb4ade) and its reference files are present (they
        are on the instance after the angular run); material md5 2c9e656c; G6c = production mesh.
    F1  reproduction: kF, kR, R of cases 30_8 and 100_8 equal the archived production runs
        (reference/angular/log8_tm300_G6c_L30.json, ..._L100.json) within 1e-6 relative; case 100_32
        equals the angular run work/angular/ref_tm300_G6c_L100_nd32.json within 1e-6 (if present).
    F2  energy: for every state, the current through the hot contact equals the current through
        the cold contact within 1e-10 relative, and the decade fluxes add up to the total flux
        within 1e-12 (relative to max |J|).
    F3  (reported) the conductivity from the cell fluxes, k_cells = L sum_c J_x,c a_c / (T_L - T_R),
        against kF and kR (the cell-centred flux is a first-order approximation of the face
        currents, so a difference of order h is expected); the range of T_F, T_R (within the
        contact temperatures for a monotone scheme); the temperature jumps at the two contacts
        (mean T of the first and last column of cells against T_L and T_R).

USAGE (in ~/p6_tempmap on the AWS instance, after the angular run)
    python p6_fields.py check
    python p6_fields.py run --case 100_8        # one case per process; run_p6_aws_fields.sh starts
    python p6_fields.py summary                 # all three at the same time
    Cost (measured locally, 2 cores): 8 directions on G6c ~6 GB and ~10-13 min; 32 directions
    ~24 GB and ~1 h (AWS ~15 % faster).

Prepared with Claude for O. Soubai, 26 November 2026. Uses p6_angular.py and p6_groups.py (v2)
unchanged. Every number in the results comes from running it.
"""

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_angular as A                                               # noqa: E402
import p6_adjoint as pa                                              # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_fastsolve as fs                                            # noqa: E402
import p6_tempmap as tm                                              # noqa: E402

WORK_F = BASE / 'work' / 'fields'
TM, LEVEL = 300, 'G6c'
CASES = {'30_8': (30.0, 8), '100_8': (100.0, 8), '100_32': (100.0, 32)}
ANGULAR_MD5 = '8eeb4adee53a7db68ceb270e4b5f8337'
TOL_REPRO, TOL_BAL, TOL_BAND = 1e-6, 1e-10, 1e-12
TL, TR = 310.0, 290.0


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


# ========================================================================================
# 1. derived fields
# ========================================================================================
def bands_of(lam_nm):
    """Decades of the group mean free path that contain at least one group."""
    k0, k1 = int(math.floor(math.log10(lam_nm.min()))), int(math.ceil(math.log10(lam_nm.max())))
    out = []
    for k in range(k0, k1):
        mask = (lam_nm >= 10.0 ** k) & (lam_nm < 10.0 ** (k + 1))
        if mask.any():
            lo, hi = 10.0 ** k, 10.0 ** (k + 1)
            name = (f'{lo:g}-{hi:g} nm' if hi <= 1000 else f'{lo / 1000:g}-{hi / 1000:g} um')
            out.append((name, lo, hi, mask))
    return out


def heat_flux(disc, theta):
    """Cell heat flux per group: (nc, G, 2) = C_g v_g (1/N_d) sum_d s_d theta_gd (the weights of
    the contact current in p6_adjoint._build_current)."""
    m = disc.mesh
    w = (m['C'] * m['v'])[None, :, None]                       # (1, G, 1)
    return np.einsum('cgd,dk->cgk', w * theta, m['dir']) / m['nd']


def band_temperature(mat, theta_bar, C0, mask, T_start):
    """Tb with sum_{g in band} C0_g eq_g(Tb) = sum_{g in band} C0_g theta_bar_g (Newton)."""
    target = (theta_bar[:, mask] * C0[mask]).sum(axis=1)
    T = T_start.copy()
    for _ in range(50):
        eq, _, C, _ = mat.base.props(T)
        f = (eq[:, mask] * C0[mask]).sum(axis=1) - target
        fp = C[:, mask].sum(axis=1)                          # d/dT sum C0_g eq_g = sum C_g(T)
        step = f / fp
        T = T - step
        if np.max(np.abs(step)) < 1e-10:
            break
    return T, float(np.max(np.abs(step)))


def fields_of(disc, mat, x, bands):
    nc, G, D, N = disc.nc, disc.G, disc.D, disc.N
    theta = x[:N].reshape(nc, G, D)
    T = pa.T0 + x[N:]
    Jg = heat_flux(disc, theta)                                # (nc, G, 2)
    J = Jg.sum(axis=1)
    theta_bar = theta.mean(axis=2)
    C0 = np.asarray(mat.C0, float)
    Tb, Jb, worst = [], [], 0.0
    for _, _, _, mask in bands:
        t, last = band_temperature(mat, theta_bar, C0, mask, T)
        Tb.append(t)
        Jb.append(Jg[:, mask, :].sum(axis=1))
        worst = max(worst, last)
    return T, J, np.stack(Tb, axis=1), np.stack(Jb, axis=1), worst


# ========================================================================================
# 2. one case
# ========================================================================================
def solve(case):
    L, nd = CASES[case]
    nodes, tri = A.mesh_for('ref', LEVEL)
    A.install()
    A.set_nd(nd)
    disc = ps.ScaledDiscretisation(nodes, tri, L, material_zip=A.material(TM))
    fs.install(pa)
    fs.CONTEXT['disc'] = disc
    t1 = time.monotonic()
    try:
        mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
        so = disc.second_order(mat)                            # the path of p6_groups.solve_case
        lu = so['lu']
        xF, kF, infF = disc.newton(mat, TL, TR, x0=tm.DELTA * so['x1'], lu0=lu)
        xR, kR, infR = disc.newton(mat, TR, TL, x0=-tm.DELTA * so['x1'], lu0=lu)
        m = disc.mat_frozen
        lam = m.lam0 * 1e9
        bands = bands_of(lam)
        out = dict(case=case, Tm=TM, level=LEVEL, L_nm=L, nd=nd, directions=int(disc.D), groups=int(disc.G),
                   cells=int(disc.nc), kF=kF, kR=kR, R=pa.signed_R(kF, kR), R_2nd=so['R'],
                   converged=bool(infF['converged'] and infR['converged']),
                   bands=[b[0] for b in bands], band_edges_nm=[[b[1], b[2]] for b in bands],
                   lam_nm=[float(v) for v in lam], C_share=[float(v) for v in m.C0 / m.C0.sum()],
                   kappa_share=[float(v) for v in m.k[2] / m.k[2].sum()])
        fields = dict(nodes=nodes, triangles=tri, area=disc.area, centers=disc.centers)
        xc = disc.centers[:, 0]
        first = xc < np.quantile(xc, 0.01)                     # first and last ~1 % of the cells in x
        last = xc > np.quantile(xc, 0.99)
        for tag, name, x, Th, Tc, k in (('F', 'forward', xF, TL, TR, kF), ('R', 'reverse', xR, TR, TL, kR)):
            eqh, _ = mat.eq_lam(np.array(Th))
            eqc, _ = mat.eq_lam(np.array(Tc))
            sc = A.side_currents(disc, x, eqh, eqc)
            total = disc.current(x, eqh, eqc)
            T, J, Tb, Jb, newton_step = fields_of(disc, mat, x, bands)
            k_cells = disc.L * float(J[:, 0] @ disc.area) / (Th - Tc)
            out[name] = dict(balance=abs(sc['left'] - sc['right']) / abs(total),
                            band_sum=float(np.max(np.abs(Jb.sum(axis=1) - J)) / np.max(np.abs(J))),
                            k=k, k_cells=k_cells, T_min=float(T.min()), T_max=float(T.max()),
                            T_first_column=float(np.average(T[first], weights=disc.area[first])),
                            T_last_column=float(np.average(T[last], weights=disc.area[last])),
                            band_newton_step=newton_step)
            fields.update({f'T_{tag}': T, f'J_{tag}': J, f'Tb_{tag}': Tb, f'Jb_{tag}': Jb})
        fields['band_names'] = np.array(out['bands'])
        fields['band_edges_nm'] = np.array(out['band_edges_nm'])
        out['seconds'] = round(time.monotonic() - t1, 1)
        out['peak_rss_gb_process'] = round(A.peak_rss_gb(), 2)
    finally:
        fs.CONTEXT.pop('disc', None)
    return out, fields


def cmd_run(args):
    WORK_F.mkdir(parents=True, exist_ok=True)
    for case in args.case:
        f = WORK_F / f'fields_{case}.json'
        if f.exists() and not args.force:
            print(f'{case}: done - skipped', flush=True)
            continue
        out, fields = solve(case)
        tmp = WORK_F / f'fields_{case}_tmp.npz'
        np.savez_compressed(tmp, **fields)
        tmp.replace(WORK_F / f'fields_{case}.npz')
        f.with_suffix('.tmp').write_text(json.dumps(out, indent=2))
        f.with_suffix('.tmp').replace(f)
        print(f'{case}: L = {out["L_nm"]:g} nm, {out["nd"]} directions  kF {out["kF"]:.6f}  kR {out["kR"]:.6f}  '
              f'R {out["R"]:+.6f} %  T_F {out["forward"]["T_min"]:.3f}-{out["forward"]["T_max"]:.3f} K  '
              f'[{out["seconds"]} s, {out["peak_rss_gb_process"]} GB]' + ('' if out['converged'] else '  NOT CONVERGED'),
              flush=True)
    print('RUN DONE', flush=True)
    return 0


# ========================================================================================
# 3. check and summary
# ========================================================================================
def cmd_check(args):
    print('CHECK p6_fields   python', sys.version.split()[0], ' numpy', np.__version__)
    good = []
    have = md5(BASE / 'p6_angular.py')
    good.append(have == ANGULAR_MD5)
    print(f'F0  {ok(good[-1])}  p6_angular.py {have[:8]} (expected {ANGULAR_MD5[:8]})')
    m = A.material(TM)
    good.append(m.exists() and md5(m) == A.PINS[m.name])
    print(f'    {ok(good[-1])}  material {m.name}')
    for L in (30.0, 100.0):
        p = A.REF_A / f'log8_tm{TM}_{LEVEL}_L{L:g}.json'
        good.append(p.exists() and md5(p) == A.PINS[p.name])
        print(f'    {ok(good[-1])}  archived run {p.name}')
    nodes, tri = A.mesh_for('ref', LEVEL)
    good.append(A.mesh_sha(nodes, tri) == A.G6C_PRODUCTION_SHA)
    print(f'    {ok(good[-1])}  G6c mesh = production mesh')
    ang = A.res_path(('ref', TM, 100.0, LEVEL, 32))
    print(f'    (angular run with 32 directions at 100 nm {"present" if ang.exists() else "not present: F1 for 100_32 not evaluated"})')
    print('CHECK', 'ALL PASSED' if all(good) else 'FAILED')
    return 0 if all(good) else 1


def cmd_summary(args):
    rows, all_ok = {}, True
    for case in CASES:
        f = WORK_F / f'fields_{case}.json'
        if f.exists():
            rows[case] = json.loads(f.read_text())
    print(f'p6_fields summary: {len(rows)} of {len(CASES)} cases')
    for case, q in rows.items():
        L, nd = CASES[case]
        if nd == 8:
            ref = json.loads((A.REF_A / f'log8_tm{TM}_{LEVEL}_L{L:g}.json').read_text())
            src = 'archived production run'
        else:
            p = A.res_path(('ref', TM, L, LEVEL, nd))
            ref = json.loads(p.read_text()) if p.exists() else None
            src = 'angular run'
        if ref:
            d = max(abs(q['kF'] / ref['kF'] - 1), abs(q['kR'] / ref['kR'] - 1), abs(q['R'] - ref['R']) / abs(ref['R']))
            f1 = d <= TOL_REPRO and q['converged']
            all_ok &= f1
            print(f'F1  {ok(f1)}  {case}: kF, kR, R vs {src}: largest difference {d:.1e}')
        else:
            print(f'F1  ----  {case}: {src} not present (not evaluated)')
        for tag in ('forward', 'reverse'):
            s = q[tag]
            f2 = s['balance'] <= TOL_BAL and s['band_sum'] <= TOL_BAND
            all_ok &= f2
            print(f'F2  {ok(f2)}  {case} {tag}: hot/cold current balance {s["balance"]:.1e}, decade fluxes {s["band_sum"]:.1e}; '
                  f'reported: k {s["k"]:.4f}, k_cells {s["k_cells"]:.4f} ({100 * (s["k_cells"] / s["k"] - 1):+.2f} %), '
                  f'T {s["T_min"]:.3f}-{s["T_max"]:.3f} K, first/last column {s["T_first_column"]:.3f} / '
                  f'{s["T_last_column"]:.3f} K')
    (WORK_F / 'fields_summary.json').write_text(json.dumps(dict(cases=rows, all_rules_passed=bool(all_ok and len(rows) == 3)), indent=2))
    print('SUMMARY:', 'ALL RULES PASSED' if all_ok and len(rows) == len(CASES) else
          ('cases missing' if all_ok else 'a rule FAILED (send me the output)'))
    return 0 if all_ok else 1


def main():
    ap = argparse.ArgumentParser(description='Paper 6: temperature and heat-flux fields.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('check')
    pr = sub.add_parser('run')
    pr.add_argument('--case', nargs='+', default=list(CASES), choices=list(CASES))
    pr.add_argument('--force', action='store_true')
    sub.add_parser('summary')
    args = ap.parse_args()
    return {'check': cmd_check, 'run': cmd_run, 'summary': cmd_summary}[args.cmd](args)


if __name__ == '__main__':
    sys.exit(main())
