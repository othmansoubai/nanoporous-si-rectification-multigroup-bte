#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_arrange.py  --  Paper 6, new Section 4.8: from one pore to pore arrangements   (version 2, stage 1)
=====================================================================================================
REPLACES version 1 (md5 8845c3a8, 'pilot', never run): version 1 solved arrays of pores with the
production 8 directions. A test on 27 November showed that 8 directions are NOT enough for regular
arrays: gray model, 1000 nm strip, aligned (A) and staggered (C) columns of 50 nm pores,
    directions   8        16       32
    A  kappa     90.5     104.0    106.3 W/mK,   R 2.42 / 2.08 / 1.95 %
    C  kappa     116.4    103.7    104.2 W/mK,   R 1.55 / 1.98 / 1.93 %
(with 8 directions, none along the heat flow, the free 'streets' of the aligned array are missed and
the staggered array even conducts more). The single-pore results of Paper 6 are not affected (their
angular error was measured: <= 2.7 %). Version 2 solves every ARRAY with 32 directions, tests 32
against 64, and adds the published structures in full.

    Memory, measured on 27 November: the fast solver factorises one sparse block per phonon group of
    size (cells x directions), and its fill grows faster than linearly with that size on long strips
    (gray, 1000 nm strip, G5s: 0.9 GB with 8 directions, 2.5 GB with 16, more than 6.3 GB with 32).
    The 37-group silicon spectrum multiplies this by about 37, so silicon arrays with 32 directions on
    the G5s mesh would need roughly 250-300 GB. Version 2 is therefore STAGE 1: every check, the
    angular study and all published structures with the gray law (cheap), plus gray 'memory probes'
    at the mesh and direction settings planned for the silicon arrays. Stage 2 (silicon arrays,
    16 directions) will be fixed from these measured costs.

WHY
    Two questions a referee will ask: (1) does the ARRANGEMENT of pores change the rectification of
    real silicon; (2) what does a deterministic nonlinear BTE give for the published structures that
    reported 11-61 % (Chakraborty et al., J. Appl. Phys. 126, 184303, 2019, phonon Monte Carlo)?
    The structures are those of p6_chak.py (interpretation fixed before any calculation).

MODELS
    log8   the production silicon spectrum (37 groups, Othman's archived 300 K material)
    gray   one group with the mean free path law of Chakraborty et al.: Lambda(T) = 135 nm (T/300 K)^-n,
           n set so that the solver's own Lambda(290)/Lambda(310) = 150/117 (their values); heat
           capacity of silicon. Their Umklapp model cannot be rebuilt spectrally (the LA formula is
           not given in the paper), so this gray law is their own interpretation, solved exactly.
    Bias 310/290 K, forward = 310 K on the left contact (the porous side). Walls diffuse (theirs are
    specular: a stated limitation; in the gray model specularity lowered R, IJTS 2026).

MESHES (Stage 0 recipe in nanometres; distances 2-20 nm from the pore walls)
    G4s wall 0.70 / far 3.50 nm     G5s 0.50 / 2.50 nm (= G5c at L = 100 nm)     G6s 0.35 / 1.75 nm
    h -> 0: two-level first order in h = sqrt(area / cells), as p6_groups rule E.

CASES (fixed 27 November 2026, before any 32-direction run)
    checks, silicon (log8):
      T3   production G5c mesh, 100 nm, 8 directions          -> identical to the archived run
      T4   reference pore by the strip generator, G5s, 8 dir.  -> within 1 % of the archived run
      T5   the same with 32 directions                         -> within 1 % of the archived 32-direction
                                                                  run (p6_angular, 26 Nov)
      S1   mirror pair (200 x 100 nm, pores x = 50, 150 nm, r = 18 nm), G5s, 8 directions
    gray, angular study (G4s): A100 and C100 with 8, 16, 32 and 64 directions
    gray, published structures:
      rectangular family A100, A200, B100, B200, C100, C200, D100, D200: 32 directions, G4s and G5s
      triangular family E100, F100, G100 (500 nm period, 5x more cells): 16 directions, G4s and G5s
      (their angular uncertainty is taken from the A/C study: 16 against 32 and 64)
      sensitivities A100c (x = first centre; 32 directions, G5s) and A100s (Fig. 1 drawing; 16
      directions, G4s, compared with A100 G4s 16 directions)
    gray, series and mirror (G5s, 32 directions): ref1, N2, N4, S1g
    gray, memory probes for stage 2 (16 directions): A100 G5s, C100 G5s, N2 G5s, N4 G5s
    fields (temperature, heat flux, rectification density per cell; forward and reverse) are saved for
    gray A100, C100, D100 (G5s, 32 dir.), E100, F100 (G5s, 16 dir.) and N4 -> work/arrange/fields

RULES (pre-registered)
    T1  (machine) strip geometry with H = 1 = frozen geometry on G3, G5c, G6c (every array identical)
    T2  (machine) F0a of p6_groups with the strip geometry installed: R(G3) = +0.110267053 % (2e-9)
    T3  |R, kF, kR - archived| <= 1e-9 relative        T4, T5  |R / R_archived - 1| <= 1 %
    S1  |R(S1)| <= 0.002 % and |R(S1g)| <= 0.002 %
    ND  gray, A100 and C100 (G4s): |R(32)/R(64) - 1| <= 2 % and |kF(32)/kF(64) - 1| <= 1 %
        (if it fails, the paper quotes the 32/64 differences as the angular uncertainty of the arrays);
        the 16/32 differences are reported as the uncertainty of the triangular family
    C   every case converged (Newton pair), Schur full-system residual <= 1e-10, meshes accepted
    INTERPRETATION (pre-registered, reported per structure, gray h -> 0 value against the published
    value, both in their convention kF/kR - 1):
        I1  R_gray >= 0.67 R_MC: the BTE with their scattering law reproduces their magnitude;
            R_gray <= 0.33 R_MC: their value exceeds what the BTE gives with their own law;
            between: partly
        I2  (stage 2) R_Si / R_gray for A100 and C100 (effect of the real spectrum)
        I3  series: R(N2)/R(ref1), R(N4)/R(ref1) (gray here; silicon in stage 2)
        I4  Spearman rank correlation of the 11 gray values with the 11 published values
    Signed R as in the paper: 100 (kF - kR)/max(kF, kR); kappa_eff = k / H.

USAGE (in the p6_tempmap folder of the production run, with p6_groups v2 and p6_fastsolve)
    python p6_arrange.py check                       # T1, T2, inputs, every mesh (about 10 min)
    python p6_arrange.py run --mem-gb 240 --procs 12 # all cases, memory-aware parallel processes
    python p6_arrange.py run --only gray_A100_G5s_nd8,Si_N2_G5s     # a subset (finished cases skipped)
    python p6_arrange.py one --case Si_N2_G5s        # one case (used by run)
    python p6_arrange.py summary                     # rules, tables -> arrange_summary.json, table_arrange.csv

Prepared with Claude for O. Soubai, 27 November 2026 (version 1: same day, superseded before any run).
"""

import argparse
import csv
import hashlib
import json
import math
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_tempmap as tm                                              # noqa: E402
import p6_adjoint as pa                                              # noqa: E402
import p6_groups as g                                                # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_strip as st                                                # noqa: E402
import p6_chak as ch                                                 # noqa: E402
import Paper6_Phase29_Unstructured_Reconstruction as p29             # noqa: E402

VERSION = 2
WORK = BASE / 'work' / 'arrange'
REF = BASE / 'reference' / 'arrange'
MATERIAL = REF / 'Si_Tm300_log8.zip'                  # Othman's archived material (23 Nov)
MATERIAL_MD5 = '2c9e656c8188'
ARCHIVED = REF / 'log8_tm300_G5c_L100.json'           # his production run, 8 directions
ARCHIVED32 = REF / 'ref_tm300_G5c_L100_nd32.json'     # his angular run, 32 directions (26 Nov)
GRAY = WORK / 'gray_chakraborty2019.zip'
LEVELS = {'G4s': (0.70, 3.50), 'G5s': (0.50, 2.50), 'G6s': (0.35, 1.75)}
DMIN, DMAX = 2.0, 20.0
MC_LAMBDA = (135.0, 150.0, 117.0)                    # nm at 300, 290, 310 K (Chakraborty et al. 2019)
C0_EXPECTED = 0.110267053
RREF = (35.0, 50.0, 18.0)                             # the reference pore at L = 100 nm, in nm
GB_PER_UNKNOWN = 1.0e-6                               # measured: 9875 cells x 37 groups x 32 dir. = 11.2 GB
GB_BASE = 0.8

# ---- geometries (Lx nm, H nm, pores)
GEOMS = {'ref1': (100.0, 100.0, [RREF]),
         'S1': (200.0, 100.0, [(50.0, 50.0, 18.0), (150.0, 50.0, 18.0)]),
         'N2': (200.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(2)]),
         'N4': (400.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(4)])}
for _name, (_s, _gap, _c) in ch.CASES.items():
    GEOMS[_name] = ch.structure(_s, _gap, _c)
PUBLISHED_STRUCTS = ['A100', 'A200', 'B100', 'B200', 'C100', 'C200', 'D100', 'D200', 'E100', 'F100', 'G100']

# ---- cases: name -> dict(geom, level, model, nd)
CASES = {
    'T3': dict(geom='production', level='G5c', model='log8', nd=8),
    'T4': dict(geom='ref1', level='G5s', model='log8', nd=8),
    'T5': dict(geom='ref1', level='G5s', model='log8', nd=32),
    'S1': dict(geom='S1', level='G5s', model='log8', nd=8),
}
TRIANGULAR = ('E100', 'F100', 'G100')
ND_PUBLISHED = {s: (16 if s in TRIANGULAR else 32) for s in PUBLISHED_STRUCTS}
PUB_LEVELS = ('G4s', 'G5s')
for _s in ('A100', 'C100'):                                   # angular study (G4s)
    for _nd in (8, 16, 32, 64):
        CASES[f'gray_{_s}_G4s_nd{_nd}'] = dict(geom=_s, level='G4s', model='gray', nd=_nd)
for _s in PUBLISHED_STRUCTS:                                  # published structures, two levels
    for _lev in PUB_LEVELS:
        _key = f'gray_{_s}_{_lev}_nd{ND_PUBLISHED[_s]}'
        if _key not in CASES:
            CASES[_key] = dict(geom=_s, level=_lev, model='gray', nd=ND_PUBLISHED[_s])
CASES['gray_A100c_G5s_nd32'] = dict(geom='A100c', level='G5s', model='gray', nd=32)
CASES['gray_A100s_G4s_nd16'] = dict(geom='A100s', level='G4s', model='gray', nd=16)
for _s in ('ref1', 'N2', 'N4', 'S1'):                         # series and mirror
    CASES[f'gray_{_s}_G5s_nd32'] = dict(geom=_s, level='G5s', model='gray', nd=32)
for _s in ('A100', 'C100', 'N2', 'N4'):                       # memory probes for stage 2
    CASES[f'gray_{_s}_G5s_nd16'] = dict(geom=_s, level='G5s', model='gray', nd=16)


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def md5_12(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()[:12]


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6      # Linux: kilobytes


# =====================================================================================================
# number of directions and field capture (no change to the solver: p6_groups' generic init with nd,
# as p6_angular; the frozen newton and second_order are wrapped READ ONLY to keep x and the density)
# =====================================================================================================
_ND = {'value': 8}
_CAP = {}
_NEWTON = pa.Discretisation.newton
_SECOND = pa.Discretisation.second_order
FIELD_CASES = {'gray_A100_G5s_nd32', 'gray_C100_G5s_nd32', 'gray_D100_G5s_nd32', 'gray_E100_G5s_nd16',
               'gray_F100_G5s_nd16', 'gray_N4_G5s_nd32'}


def _disc_init_nd(self, nodes, tri, material_zip=pa.MATERIAL, nd=None):
    g._disc_init_n(self, nodes, tri, material_zip=material_zip, nd=_ND['value'] if nd is None else nd)


def _newton_capture(self, mat, TL, TR, *args, **kw):
    x, k, info = _NEWTON(self, mat, TL, TR, *args, **kw)
    if getattr(mat, 'mode', 'full') == 'full':
        _CAP[(round(float(TL), 6), round(float(TR), 6))] = x
        _CAP['disc'] = self
    return x, k, info


def _second_capture(self, mat, *args, **kw):
    out = _SECOND(self, mat, *args, **kw)
    if mat.mode == 'full':
        _CAP['density'] = np.array(out['density'], float)
        _CAP['contact_part'] = float(out['contact_part'])
    return out


def install_nd(nd):
    g.apply_patches()
    _ND['value'] = int(nd)
    pa.Discretisation.__init__ = _disc_init_nd
    pa.Discretisation.newton = _newton_capture
    pa.Discretisation.second_order = _second_capture


def heat_flux(disc, theta):
    """Cell heat flux (nc, 2): sum_g C_g v_g (1/N_d) sum_d s_d theta_gd, the weights of the contact
    current of p6_adjoint (same formula as p6_fields)."""
    m = disc.mesh
    w = (m['C'] * m['v'])[None, :, None]
    return np.einsum('cgd,dk->ck', w * theta, m['dir']) / m['nd']


def save_fields(name, nodes, tri, Lx, H):
    disc = _CAP['disc']
    nc, N = disc.nc, disc.N
    out = dict(nodes=nodes, triangles=tri, area=disc.area, centers=disc.centers, Lx_nm=Lx, H_nm=H,
               density=_CAP['density'], contact_part=_CAP['contact_part'])
    for tag, key in (('F', (310.0, 290.0)), ('R', (290.0, 310.0))):
        x = _CAP[key]
        out[f'T_{tag}'] = pa.T0 + x[N:]
        out[f'J_{tag}'] = heat_flux(disc, x[:N].reshape(nc, disc.G, disc.D))
    path = WORK / 'fields' / f'{name}.npz'
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **out)
    return dict(fields=str(path.name), density_sum=float(_CAP['density'].sum()),
                T_F_range=[float(out['T_F'].min()), float(out['T_F'].max())])


# =====================================================================================================
# materials and meshes
# =====================================================================================================
def solver_lambda(zip_path, T):
    m = g.MaterialN(str(zip_path))
    _, lam = pa.ChannelMaterial(m, 'full').eq_lam(np.array([float(T)]))
    return float(np.ravel(lam)[0]) * 1e9


def make_gray():
    """The gray material of Chakraborty's law, n calibrated on the solver's own interpolation (bisection)."""
    if GRAY.exists():
        return GRAY
    GRAY.parent.mkdir(parents=True, exist_ok=True)
    g.apply_patches()
    target = MC_LAMBDA[1] / MC_LAMBDA[2]
    lo, hi = 1.0, 8.0
    tmp = GRAY.with_name('gray_tmp.zip')
    for _ in range(60):
        n = 0.5 * (lo + hi)
        st.write_gray_material(MATERIAL, MC_LAMBDA[0], n, tmp, tm.CSV_NAME, note='calibration')
        ratio = solver_lambda(tmp, 290) / solver_lambda(tmp, 310)
        lo, hi = (n, hi) if ratio < target else (lo, n)
    st.write_gray_material(MATERIAL, MC_LAMBDA[0], n, tmp, tm.CSV_NAME,
                           note=f'Chakraborty et al. 2019 law; n = {n:.6f} gives solver Lambda(290)/Lambda(310) = 150/117')
    tmp.replace(GRAY)
    return GRAY


def geom_mesh(geom, level):
    """Mesh of one geometry on one level (cached, accepted by check_strip_mesh)."""
    Lx, H, pores = GEOMS[geom]
    path = WORK / 'meshes' / f'{geom}_{level}.npz'
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            return f['nodes'].copy(), f['triangles'].copy(), json.loads(str(f['info']))
    hw, hf = LEVELS[level]
    nodes, tri, info = st.strip_mesh(Lx, H, pores, hwall_nm=hw, hfar_nm=hf, dmin_nm=DMIN, dmax_nm=DMAX)
    good, chk = st.check_strip_mesh(nodes, tri, Lx, H, pores)
    info.update(check=chk, accepted=bool(good), level=level, geom=geom)
    if not good:
        raise RuntimeError(f'mesh {geom} {level} refused: {chk}')
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + '_tmp.npz')
    np.savez_compressed(tmp, nodes=nodes, triangles=tri, info=json.dumps(info))
    tmp.replace(path)
    return nodes, tri, info


def estimate_gb(name):
    """Conservative estimate from the measurements of 27 Nov: about 0.125e-6 GB per unknown per
    direction on 100 nm wide strips (gray A100 G5s: 0.9 / 2.5 GB with 8 / 16 directions; gray N4 G5s
    32 directions: 5.1 GB), proportional to the cell width; the square production cell is cheaper
    (log8 G5c, 32 directions: 11.2 GB). A case killed for memory is retried alone (cmd_run)."""
    c = CASES[name]
    groups = 37 if c['model'] == 'log8' else 1
    if c['geom'] == 'production' or c['geom'] == 'ref1':
        cells = 9875
        per = 1.0e-6
    else:
        info = geom_mesh(c['geom'], c['level'])[2]
        cells = info['triangles']
        per = 0.125e-6 * c['nd'] * max(1.0, info['H_nm'] / 100.0)
    return 1.2 * (GB_BASE + per * cells * groups * c['nd'])


# =====================================================================================================
# one case
# =====================================================================================================
def run_case(name):
    out = WORK / f'{name}.json'
    if out.exists():
        return json.loads(out.read_text())
    c = CASES[name]
    install_nd(c['nd'])
    t0 = time.monotonic()
    if c['geom'] == 'production':
        nodes, tri = tm.get_mesh('G5c')
        Lx, H, info = 100.0, 100.0, dict(mesh='production G5c (tm.get_mesh)')
    else:
        Lx, H, _ = GEOMS[c['geom']]
        nodes, tri, info = geom_mesh(c['geom'], c['level'])
    mat = MATERIAL if c['model'] == 'log8' else make_gray()
    st.install(H / Lx)
    _CAP.clear()
    try:
        res = g.solve_case(nodes, tri, Lx, str(mat))
    finally:
        st.uninstall()
    res = {k: v for k, v in res.items() if k not in ('lam_nm', 'kappa_share', 'C_share')}
    if name in FIELD_CASES:
        res['field_file'] = save_fields(name, nodes, tri, Lx, H)
    res.update(case=name, version=VERSION, **c, Lx_nm=Lx, H_nm=H, kappa_eff_F=res['kF'] / (H / Lx),
               kappa_eff_R=res['kR'] / (H / Lx), R_chakraborty_convention=100.0 * (res['kF'] / res['kR'] - 1.0),
               material=str(Path(mat).name), material_md5=md5_12(mat), mesh=info,
               seconds=time.monotonic() - t0, peak_gb=peak_gb(), python=sys.version.split()[0], numpy=np.__version__)
    WORK.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix('.tmp')
    tmp.write_text(json.dumps(res, indent=1))
    tmp.replace(out)
    return res


# =====================================================================================================
# commands
# =====================================================================================================
def cmd_check(args):
    print('=' * 90)
    print(f'CHECK p6_arrange (version {VERSION})   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 90)
    print('\nT0  frozen sources')
    good = pa.check_frozen()
    print('\nT1  strip geometry with H = 1 = frozen geometry (every array identical)')
    meshes = [('G3', pa.load_mesh('G3', 'left_direct'))] + [(lev, tm.get_mesh(lev)) for lev in ('G5c', 'G6c')]
    for lev, (nodes, tri) in meshes:
        g1, f1 = p29.extended_geometry(nodes, tri)
        g2, f2 = st.strip_extended_geometry(nodes, tri, 1.0)
        same, what = st.same_geometry(g1, f1, g2, f2)
        good &= same
        print(f'    {ok(same)}  {lev}: {len(tri)} triangles {what}')
    print('\nT2  F0a with the strip geometry installed (H = 1), 8 directions')
    install_nd(8)
    nodes3, tri3 = pa.load_mesh('G3', 'left_direct')
    st.install(1.0)
    try:
        rc = g.solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='schur')
    finally:
        st.uninstall()
    c0 = abs(rc['R'] - C0_EXPECTED) <= 2e-9 and rc['converged']
    good &= c0
    print(f'    {ok(c0)}  R(G3) = {rc["R"]:+.9f} % (expected {C0_EXPECTED:+.9f}), fast solver, Newton pair')
    print('\nD   direction sets used (8, 16, 32, 64): symmetric, sum w cos = sum w sin = 0, sum w cos^2 = 1/2')
    for nd in (8, 16, 32, 64):
        a = (np.arange(nd) + 0.5) * 2 * np.pi / nd
        w = 1.0 / nd
        good_d = (abs(np.sum(w * np.cos(a))) < 1e-13 and abs(np.sum(w * np.sin(a))) < 1e-13
                  and abs(np.sum(w * np.cos(a) ** 2) - 0.5) < 1e-13 and nd % 4 == 0)
        good &= good_d
        print(f'    {ok(good_d)}  N_d = {nd}: first angle {np.degrees(a[0]):.4f} deg')
    print('\nM   inputs')
    m_ok = (MATERIAL.exists() and md5_12(MATERIAL) == MATERIAL_MD5 and ARCHIVED.exists() and ARCHIVED32.exists()
            and json.loads(ARCHIVED32.read_text()).get('nd') == 32)
    good &= m_ok
    print(f'    {ok(m_ok)}  {MATERIAL.name} md5 {md5_12(MATERIAL) if MATERIAL.exists() else "missing"}; '
          f'{ARCHIVED.name}, {ARCHIVED32.name} present')
    gp = make_gray()
    l290, l300, l310 = (solver_lambda(gp, T) for T in (290, 300, 310))
    g_ok = abs(l300 - MC_LAMBDA[0]) < 1e-6 and abs(l290 / l310 - MC_LAMBDA[1] / MC_LAMBDA[2]) < 1e-9
    good &= g_ok
    print(f'    {ok(g_ok)}  gray material: solver Lambda = {l290:.2f} / {l300:.2f} / {l310:.2f} nm at 290 / 300 / 310 K')
    print('\nC   meshes (check_strip_mesh) and memory estimates')
    seen = set()
    for name, c in CASES.items():
        if c['geom'] == 'production' or (c['geom'], c['level']) in seen:
            continue
        seen.add((c['geom'], c['level']))
        nodes, tri, info = geom_mesh(c['geom'], c['level'])
        k = info['check']
        print(f'    {ok(info["accepted"])}  {c["geom"]:6s} {c["level"]}: {len(tri):7d} triangles  area {k["solid_area_error_percent"]:.4f} %  '
              f'wall {k["wall_radial_error_nm"]:.3f} nm  seam {k["seam_bottom"]:.4f}/{k["seam_top"]:.4f}')
        good &= info['accepted']
    big = sorted(((estimate_gb(n), n) for n in CASES), reverse=True)[:6]
    print('    largest cases (estimated GB): ' + ', '.join(f'{n} {gb:.0f}' for gb, n in big))
    print(f'    total {len(CASES)} cases')
    print('\n' + ('CHECK ALL PASSED' if good else 'CHECK FAILED'))
    return 0 if good else 1


def cmd_run(args):
    names = [n for n in CASES if not (WORK / f'{n}.json').exists()]
    if args.only:
        keep = args.only.split(',')
        bad = [k for k in keep if k not in CASES]
        if bad:
            raise SystemExit(f'unknown case(s) {bad}')
        names = [n for n in names if n in keep]
    make_gray()
    est = {n: estimate_gb(n) for n in names}
    too_big = [n for n in names if est[n] > args.mem_gb]
    if too_big:
        print('NOT STARTED (estimated memory above the budget): ' + ', '.join(f'{n} {est[n]:.0f} GB' for n in too_big))
        names = [n for n in names if n not in too_big]
    todo = sorted(names, key=lambda n: est[n], reverse=True)       # largest first
    running = {}
    log = WORK / 'logs'
    log.mkdir(parents=True, exist_ok=True)
    failed, alone = [], set()
    print(f'p6_arrange run: {len(todo)} cases, memory budget {args.mem_gb:.0f} GB, at most {args.procs} processes', flush=True)
    while todo or running:
        used = sum(est[n] for n in running)
        for n in list(todo):
            if n in alone and running:                       # a retry after a memory kill runs alone
                continue
            if running and any(m in alone for m in running):
                break
            if len(running) < args.procs and used + est[n] <= args.mem_gb:
                env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS=str(args.threads),
                           MKL_NUM_THREADS=str(args.threads))
                fh = open(log / f'{n}.txt', 'w')
                running[n] = (subprocess.Popen([sys.executable, str(BASE / 'p6_arrange.py'), 'one', '--case', n],
                                               stdout=fh, stderr=subprocess.STDOUT, env=env), fh, time.monotonic())
                todo.remove(n)
                used += est[n]
                print(f'  start {n} (estimated {est[n]:.1f} GB)  {time.strftime("%H:%M:%S")}', flush=True)
        time.sleep(15)
        for n, (p, fh, t) in list(running.items()):
            if p.poll() is not None:
                fh.close()
                if p.returncode == 0:
                    print(f'  done {n} after {(time.monotonic() - t) / 60:.1f} min', flush=True)
                elif p.returncode in (-9, 137) and n not in alone:
                    alone.add(n)                              # killed (memory): retry alone, full budget
                    est[n] = args.mem_gb
                    todo.append(n)
                    print(f'  KILLED {n} (memory?) -> retried alone at the end', flush=True)
                else:
                    failed.append(n)
                    print(f'  FAILED {n} (exit {p.returncode}, see work/arrange/logs/{n}.txt)', flush=True)
                del running[n]
    print(f'RUN DONE: {len(failed)} failed' + (': ' + ', '.join(failed) if failed else ''), flush=True)
    return 0 if not failed else 1


def cmd_one(args):
    r = run_case(args.case)
    print(f'{args.case}: R = {r["R"]:+.6f} %  kF = {r["kF"]:.6f}  kR = {r["kR"]:.6f}  cells {r["cells"]}  '
          f'{r["seconds"] / 60:.1f} min  {r["peak_gb"]:.1f} GB  converged {r["converged"]}')
    return 0


def h0_pair(r1, r2, key):
    """Two-level first-order value in h (p6_sizemap.extrapolate, rule E of p6_groups)."""
    v, _, n, _ = ps.extrapolate([(r1['h'], r1[key]), (r2['h'], r2[key])])
    return v


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def cmd_summary(args):
    res = {n: json.loads((WORK / f'{n}.json').read_text()) for n in CASES if (WORK / f'{n}.json').exists()}
    arch, arch32 = json.loads(ARCHIVED.read_text()), json.loads(ARCHIVED32.read_text())
    print('\n' + '=' * 96 + f'\nSUMMARY p6_arrange version {VERSION} (stage 1)\n' + '=' * 96)
    rules = {}
    if 'T3' in res:
        d = max(abs(res['T3'][k] / arch[k] - 1) for k in ('R', 'kF', 'kR'))
        rules['T3'] = d <= 1e-9
        print(f'T3  {ok(rules["T3"])}  archived run reproduced: largest relative difference {d:.1e}')
    for name, ref, label in (('T4', arch, '8 directions'), ('T5', arch32, '32 directions')):
        if name in res:
            q = res[name]['R'] / ref['R'] - 1
            rules[name] = abs(q) <= 0.01
            print(f'{name}  {ok(rules[name])}  strip-generator reference pore, {label}: R = {res[name]["R"]:+.6f} % vs '
                  f'archived {ref["R"]:+.6f} % ({100 * q:+.2f} %)')
    for n, label in (('S1', 'S1 '), ('gray_S1_G5s_nd32', 'S1g')):
        if n in res:
            rules[label.strip()] = abs(res[n]['R']) <= 0.002
            print(f'{label} {ok(rules[label.strip()])}  mirror control ({n}): R = {res[n]["R"]:+.6f} %')
    nd_ok = True
    print('ND  angular study (gray, G4s): R (%) and kappa_eff_F (W/mK) for 8 / 16 / 32 / 64 directions')
    for st_ in ('A100', 'C100'):
        k = {nd: res.get(f'gray_{st_}_G4s_nd{nd}') for nd in (8, 16, 32, 64)}
        seq = '  '.join(f'{nd}: {r["R"]:+.4f} / {r["kappa_eff_F"]:.2f}' for nd, r in k.items() if r)
        if k[32] and k[64]:
            qr, qk = k[32]['R'] / k[64]['R'] - 1, k[32]['kF'] / k[64]['kF'] - 1
            nd_ok &= abs(qr) <= 0.02 and abs(qk) <= 0.01
            q16 = (f'; 16/32: R {100 * (k[16]["R"] / k[32]["R"] - 1):+.2f} %, kF {100 * (k[16]["kF"] / k[32]["kF"] - 1):+.2f} %'
                   if k[16] else '')
            print(f'      {st_}: 32/64: R {100 * qr:+.2f} %, kF {100 * qk:+.2f} %{q16}   [{seq}]')
        else:
            nd_ok = False
            print(f'      {st_}: incomplete [{seq}]')
    rules['ND'] = nd_ok
    print(f'    {ok(nd_ok)}  |R(32)/R(64) - 1| <= 2 % and |kF(32)/kF(64) - 1| <= 1 % for A100 and C100')
    conv = all(r['converged'] and r.get('schur', {}).get('worst_residual', 0.0) <= 1e-10 for r in res.values())
    rules['C'] = conv and len(res) == len(CASES)
    print(f'C   {ok(rules["C"])}  {len(res)}/{len(CASES)} cases present; all converged with residual <= 1e-10: {conv}')

    print('\nPUBLISHED STRUCTURES, gray with their mean free path law (their convention kF/kR - 1, %)')
    print('    struct  N_d  G4s       G5s       h->0      published  ratio   I1')
    rows, gv, pv = [], [], []
    for st_ in PUBLISHED_STRUCTS:
        nd = ND_PUBLISHED[st_]
        a, b = res.get(f'gray_{st_}_G4s_nd{nd}'), res.get(f'gray_{st_}_G5s_nd{nd}')
        pub = ch.PUBLISHED[(st_[0], int(st_[1:]))]
        if a and b:
            v = h0_pair(a, b, 'R_chakraborty_convention')
            ratio = v / pub
            verdict = 'reproduces' if ratio >= 0.67 else ('exceeds BTE' if ratio <= 0.33 else 'partly')
            gv.append(v)
            pv.append(pub)
            print(f'    {st_:6s} {nd:3d}  {a["R_chakraborty_convention"]:8.3f}  {b["R_chakraborty_convention"]:8.3f}  {v:8.3f}  '
                  f'{pub:8.1f}   {ratio:6.3f}  {verdict}')
            rows.append(dict(structure=st_, model='gray_chakraborty_law', nd=nd, R_G4s=a['R_chakraborty_convention'],
                             R_G5s=b['R_chakraborty_convention'], R_h0=v, R_signed_h0=h0_pair(a, b, 'R'),
                             kappa_F_h0=h0_pair(a, b, 'kappa_eff_F'), kappa_R_h0=h0_pair(a, b, 'kappa_eff_R'),
                             R_published=pub, ratio=ratio, I1=verdict))
    if len(gv) >= 3:
        print(f'    I4  Spearman rank correlation with the published values: {spearman(gv, pv):+.3f} ({len(gv)} structures)')
    for k, ref, label in (('gray_A100c_G5s_nd32', 'gray_A100_G5s_nd32', 'A100c (x = first centre)'),
                          ('gray_A100s_G4s_nd16', 'gray_A100_G4s_nd16', 'A100s (Fig. 1 drawing)')):
        if k in res and ref in res:
            print(f'    sensitivity {label}: R = {res[k]["R_chakraborty_convention"]:.3f} % vs A100 '
                  f'{res[ref]["R_chakraborty_convention"]:.3f} % (same mesh level and directions)')
    print('\nSERIES (I3, gray, G5s, 32 directions)')
    if all(k in res for k in ('gray_ref1_G5s_nd32', 'gray_N2_G5s_nd32', 'gray_N4_G5s_nd32')):
        b = res['gray_ref1_G5s_nd32']['R']
        print(f'    R(1) = {b:+.5f} %  R(2)/R(1) = {res["gray_N2_G5s_nd32"]["R"] / b:.4f}  '
              f'R(4)/R(1) = {res["gray_N4_G5s_nd32"]["R"] / b:.4f}')
    print('\nMEMORY PROBES for stage 2 (gray peak -> silicon estimate = 37 x (peak - 0.3) + 1 GB, 16 directions)')
    for st_ in ('A100', 'C100', 'N2', 'N4'):
        k = f'gray_{st_}_G5s_nd16'
        if k in res:
            r = res[k]
            print(f'    {st_} G5s: gray {r["peak_gb"]:.1f} GB, {r["seconds"] / 60:.1f} min, matvecs {r.get("schur", {}).get("matvecs")}'
                  f'  -> silicon about {37 * (r["peak_gb"] - 0.3) + 1:.0f} GB')
    for st_ in ('A100', 'C100'):
        k = f'gray_{st_}_G4s_nd16'
        if k in res:
            r = res[k]
            print(f'    {st_} G4s: gray {r["peak_gb"]:.1f} GB, {r["seconds"] / 60:.1f} min  -> silicon about '
                  f'{37 * (r["peak_gb"] - 0.3) + 1:.0f} GB')
    print('\nCOST')
    for n, r in sorted(res.items(), key=lambda kv: -kv[1]['seconds']):
        print(f'    {n:22s} cells {r["cells"]:7d}  N_d {r["nd"]:2d}  {r["seconds"] / 3600:6.2f} h  {r["peak_gb"]:6.1f} GB  '
              f'matvecs {r.get("schur", {}).get("matvecs")}')
    verdict = all(rules.values())
    print('\n' + ('ALL RULES PASSED' if verdict else 'RULES: see FAIL lines'))
    (BASE / 'arrange_summary.json').write_text(json.dumps(dict(version=VERSION, stage=1, rules=rules, rows=rows), indent=1))
    if rows:
        with open(BASE / 'table_arrange.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return 0 if verdict else 1


def main():
    ap = argparse.ArgumentParser(description=f'Paper 6: pore arrangements (version {VERSION}).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('check')
    p = sub.add_parser('run')
    p.add_argument('--mem-gb', type=float, default=110.0)
    p.add_argument('--procs', type=int, default=4)
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--only', default='', help='comma-separated subset of the cases')
    o = sub.add_parser('one')
    o.add_argument('--case', required=True, choices=list(CASES))
    sub.add_parser('summary')
    a = ap.parse_args()
    return {'check': cmd_check, 'run': cmd_run, 'one': cmd_one, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
