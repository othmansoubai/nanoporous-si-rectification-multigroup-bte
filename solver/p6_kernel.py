#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_kernel.py  --  Paper 6, Stage 1: the gray rectification kernel K(Kn) of the off-centre pore
=============================================================================================

PHYSICS IN ONE PARAGRAPH
------------------------
In the Paper 6 model the signed rectification R must vanish in BOTH limits of the Knudsen
number Kn = Lambda/L:
  * diffusive limit (Kn -> 0): the BTE reduces to Fourier's law with kappa = kappa(T) only.
    The Kirchhoff transform U = integral kappa dT makes the problem linear with Dirichlet
    contacts, adiabatic pore and periodic sides, so J depends only on U(T_hot) - U(T_cold):
    swapping the reservoirs reverses J exactly -> R = 0 for ANY geometry;
  * ballistic limit (Kn -> infinity): the collision term disappears; transport is linear in
    the energy coordinate with linear (groupwise diffuse) walls, so again J(reverse) = -J(fwd)
    -> R = 0.
Rectification therefore lives only where Lambda is comparable to the pore-to-contact
distances (17 nm and 47 nm in the 100 nm cell). Paper 6's own decomposition agrees: groups
1-2 (Kn 0.16 and 1.2) carry 100 % of the forward-reverse difference, groups 3-4 (Kn 6.7 and
71) carry none.

WHAT THIS SCRIPT COMPUTES
-------------------------
The gray kernel of the exact Paper 6 geometry and solver:
    K(Kn) = R(Kn, alpha) / alpha     [% per unit alpha],
where alpha is the fractional change of the gray mean free path across the 20 K bias,
    Lambda(T) = Lambda0 [1 + alpha (T - 300 K)/(20 K)],   Lambda0 = Kn x 100 nm,
with constant heat capacity (so only Lambda(T) is nonlinear, as in the ASME gray paper).
Silicon corresponds to alpha ~ -0.09 to -0.10 (from the archived group moments), so the
scan uses alpha = -0.10, with a subset at -0.05 to check that R is linear in alpha.

The gray model is run through the FROZEN Paper 6 solver unchanged: it is the four-group model
with FOUR IDENTICAL GROUPS (same C, v, Lambda(T)). With identical groups the common
collision-temperature closure and the groupwise diffuse wall reduce exactly to the gray
energy-conserving model. No source line is modified (checked by the self-test).

From the same runs the script also obtains the linear-response suppression S(Kn) =
kappa_eff / kappa_bulk of this geometry, and makes the FIRST TEST of the independent-channel
picture: predict the coupled four-group R from the kernel,
    R_pred = sum_g kappa_g S(Kn_g) alpha_g K(Kn_g) / sum_g kappa_g S(Kn_g),
with kappa_g, Kn_g, alpha_g of the real silicon groups (read from phase16_compact.zip), and
compare with the accepted coupled result on the same G3 mesh (+0.112422893 %).

PRE-REGISTERED CASES AND RULES (fixed 8 November 2026, before any scan run)
--------------------------------------------------------------------------
Mesh G3 (2,535 triangles, archived), left pore (x_c = 0.35 L), 8 directions, 15 % FCT,
CFL 0.65, the five frozen acceptance gates.
  scan       alpha = -0.10 at Kn = 0.05, 0.10, Kn_1, 0.30, 0.50, Kn_2, 2.0, Kn_3, 20, Kn_4, 1000
             (Kn_g = the four real-silicon group values, computed from the material file)
  linearity  alpha = -0.05 at Kn_1, 0.50, Kn_2
  controls   alpha = 0 at Kn = 0.30 (operator null); centred pore, alpha = -0.10, Kn = 0.30
  mesh       G4 (5,025 triangles), alpha = -0.10 at Kn_1 and Kn_2
Rules:
  N  (nulls)       |R| < 1e-4 % for the alpha = 0 control; |R| at Kn = 1000 reported as the
                   ballistic-limit check (expected -> 0); centred-pore |R| reported.
  L  (linearity)   K(alpha=-0.05) / K(alpha=-0.10) within 1 +/- 0.05 at all three Kn
                   (if not, the kernel is defined at alpha = -0.10 and the departure is stated).
  I  (independent channels)  |R_pred - R_coupled| / R_coupled <= 0.20 -> the kernel
                   convolution is adopted for Stage 2 (full almaBTE spectrum vs cell size),
                   with this difference quoted as the coupling error. > 0.20 -> Stage 2 uses
                   the coupled multigroup solver with more groups instead; the difference
                   itself is reported as a finding (collision coupling matters).
Kn = 0.05 is under-resolved on G3 (Lambda = 5 nm ~ far-field cell size); it is reported with
that caveat and does not enter rule I.

SUBCOMMANDS
-----------
  selftest [--full]   checksums; gray-material builder checks; real-group Kn and alpha;
                      frozen update on archived G1 states.  --full adds three short G1 solves:
                      alpha = 0 (null), Kn = 1000 (ballistic), Kn = 0.3 (positive control).
  scan [--cpus N] [--hours H] [--only PATTERN]
                      runs all pre-registered cases (both biases) in parallel worker
                      processes inside ONE job; resumable; accepted cases are skipped.
  summary             K(Kn), S(Kn), rules N, L, I, CSV/JSON and a 300-dpi figure.

Everything is written under work/ and logs/ next to this script. Nothing else is touched.
Prepared with Claude for O. Soubai, 8 Nov 2026. All numbers come from running it.
"""

import argparse
import contextlib
import csv
import hashlib
import io
import json
import math
import multiprocessing as mp
import os
import sys
import time
import zipfile
from pathlib import Path

BASE = Path(__file__).resolve().parent
SRC = BASE / 'src'
ARCHIVE = BASE / 'archive'
WORK = BASE / 'work'
LOGS = BASE / 'logs'
REAL_MATERIAL = BASE / 'inputs' / 'phase16_compact.zip'
sys.path.insert(0, str(SRC))

# Frozen provenance (identical to p6_meshfamily.py and the private repository).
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
ARCHIVED_MESH_CONTENT_SHA256 = {   # sha256(nodes.tobytes() + triangles.tobytes())
    ('G1', 'left_direct'): '23c977ba9415e8c6c79339f0d3ea29508f93fcc69f618c8b0537b2ca45c478c1',
    ('G3', 'left_direct'): '694efc863a4cd9b926f3e8345cf0cc95e5d971fc241c4d368002bd6542d053c8',
    ('G4', 'left_direct'): '57acd1ad396a53aadbda4bf067770ebcf4ac8d53a56ee494ce140f2fa897cd39',
}

# Gray-model constants. The steady state depends only on Kn = Lambda/L and alpha; C and v
# are fixed, physically reasonable values (C = total silicon heat capacity at 300 K from the
# archived reduction, v = 4000 m/s) and only set the pseudo-time scale.
L_NM = 100.0                       # cell side used by the frozen solver (build_mesh L_um=0.1)
C_TOT = 1.625835e6                 # J m^-3 K^-1 (sum of the four archived C_g at 300 K, rounded)
V0 = 4000.0                        # m/s
BIAS_K = 20.0                      # alpha is defined across the 310/290 K bias
TKNOTS = (250, 275, 300, 325, 350) # the frozen Material class requires exactly these knots
RUN = dict(scale=0.15, nd=8, cfl=0.65, chunk=250)
BIASES = {'forward': (310.0, 290.0), 'reverse': (290.0, 310.0)}
R_COUPLED_G3 = 0.112422893        # accepted coupled four-group result on G3 (Phase 43D)
RULE_I_TOL = 0.20
RULE_L_TOL = 0.05
CSV_HEADER = ('temperature_K,group,n_modes,C_J_m3K,collision_W_J_m3K_s,kappa_x_W_mK,'
              'tau_eff_ps,speed_eff_m_s,MFP_eff_nm,kappa_share,group_C_fraction,'
              'group_W_fraction,geometric_MFP_nm_diagnostic,zero_tau_mode_count')
CSV_NAME = 'four_group_physical_moments_2D_EXPLORATORY.csv'


# ========================================================================================
# helpers
# ========================================================================================
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def check_frozen():
    bad = [rel for rel, e in FROZEN_SHA256.items() if sha256_file(BASE / rel) != e]
    return bad


def signed_R(kf, kr):
    return 100.0 * (kf - kr) / max(abs(kf), abs(kr))


def real_groups():
    """Kn_g, alpha_g and kappa_g(300 K) of the four real silicon groups, from the frozen
    Material class itself (so the definitions are exactly the solver's)."""
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    m = Material(str(REAL_MATERIAL))
    lam300 = m.props(300.0)[1]                 # metres, Lambda_g = 2 kappa_g/(C_g v_g0)
    lam290 = m.props(290.0)[1]
    lam310 = m.props(310.0)[1]
    kn = lam300 / (L_NM * 1e-9)
    alpha = (lam310 - lam290) / lam300         # fractional change across the 20 K bias
    kappa = m.props(300.0)[3]                  # W/(m K)
    return [float(x) for x in kn], [float(x) for x in alpha], [float(x) for x in kappa]


def gray_csv_text(kn, alpha):
    """Phase-16-format table with four IDENTICAL groups: constant C, linear Lambda(T)."""
    lines = [CSV_HEADER]
    lam0 = kn * L_NM                                        # nm
    for T in TKNOTS:
        lam = lam0 * (1.0 + alpha * (T - 300.0) / BIAS_K)   # nm
        if lam <= 0:
            raise ValueError(f'Lambda({T} K) <= 0 for alpha={alpha}: choose |alpha| < 0.4')
        C = C_TOT / 4.0
        k = 0.5 * C * V0 * lam * 1e-9                       # 2D diffusion limit kappa = C v Lambda / 2
        tau = lam * 1e-9 / V0
        for g in (1, 2, 3, 4):
            row = (T, g, 0, C, C / tau, k, tau * 1e12, V0, lam, 0.25, 0.25, 0.25, lam, 0)
            lines.append(','.join(repr(float(x)) if isinstance(x, float) else str(x) for x in row))
    return '\n'.join(lines) + '\n'


def write_gray_zip(path, kn, alpha):
    """Byte-stable zip (fixed timestamp, stored): the frozen driver's checkpoint fingerprint
    includes the material FILE hash, so a regenerated zip must be byte-identical."""
    data = gray_csv_text(kn, alpha).encode()
    info = zipfile.ZipInfo(CSV_NAME, date_time=(1980, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_STORED
    info.external_attr = 0o644 << 16
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as z:
        z.writestr(info, data)
    blob = buf.getvalue()
    path = Path(path)
    if path.exists():
        if path.read_bytes() != blob:
            raise RuntimeError(f'{path} exists with different content - refusing to overwrite '
                               '(a calculation may depend on it).')
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.partial')
    tmp.write_bytes(blob)
    os.replace(tmp, path)
    return path


def case_list():
    """The pre-registered cases, as dicts. Kn_g are computed from the real material file."""
    kn_g, _, _ = real_groups()
    k1, k2, k3, k4 = kn_g
    cases = []
    def add(kind, mesh, geom, kn, alpha):
        cid = f'{kind}_{mesh}_{"left" if geom == "left_direct" else "centre"}_kn{kn:.6g}_a{alpha:+.2f}'
        cases.append(dict(id=cid, kind=kind, mesh=mesh, geom=geom, kn=float(kn), alpha=float(alpha)))
    for kn in (0.05, 0.10, k1, 0.30, 0.50, k2, 2.0, k3, 20.0, k4, 1000.0):
        add('scan', 'G3', 'left_direct', kn, -0.10)
    for kn in (k1, 0.50, k2):
        add('lin', 'G3', 'left_direct', kn, -0.05)
    add('null', 'G3', 'left_direct', 0.30, 0.0)
    add('ctrl', 'G3', 'center_direct', 0.30, -0.10)
    for kn in (k1, k2):
        add('mesh', 'G4', 'left_direct', kn, -0.10)
    return cases


def expected_cost(case):
    """Rough ordering key (bigger = start first): small Kn and finer mesh converge slowest."""
    return (2.0 if case['mesh'] == 'G4' else 1.0) * (1.0 / max(case['kn'], 0.05) + 3.0)


def result_path(case, bias):
    tag = f'{case["geom"]}_nd{RUN["nd"]}_fct{int(RUN["scale"] * 100):03d}_{bias}'
    return WORK / 'calculations' / case['id'] / f'{tag}_result.json'


def read_result(case, bias):
    p = result_path(case, bias)
    if not p.exists():
        return None
    r = json.loads(p.read_text())
    return r if (r.get('converged') and r.get('k_W_mK') is not None) else None


# ========================================================================================
# selftest
# ========================================================================================
def solve_pair_quick(mesh_dir, geom, kn, alpha, outdir, seconds=1200):
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    mz = write_gray_zip(Path(outdir) / 'material.zip', kn, alpha)
    ks = {}
    for bias in BIASES:
        with contextlib.redirect_stdout(io.StringIO()):     # keep the self-test output short
            r = p38.run_one(str(mz), mesh_dir, outdir, geom, bias, scale=RUN['scale'], nd=RUN['nd'],
                            seconds=seconds, maxsteps=10 ** 6, chunk=RUN['chunk'], cfl=RUN['cfl'])
        ks[bias] = (r['k_W_mK'], r['converged'], r['nsteps'])
    return ks


def cmd_selftest(args):
    import numpy as np
    print('=' * 78)
    print('SELFTEST p6_kernel  python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 78)
    all_ok = True
    print('\nT1  frozen source / material checksums')
    bad = check_frozen()
    for rel in FROZEN_SHA256:
        print(f'    {ok(rel not in bad)}  {rel}')
    if bad:
        print('    -> STOP: a frozen file changed.'); return 1
    for (g, geom), expect in ARCHIVED_MESH_CONTENT_SHA256.items():
        with np.load(ARCHIVE / g / f'{geom}_mesh.npz', allow_pickle=False) as f:
            got = hashlib.sha256(np.ascontiguousarray(f['nodes'], np.float64).tobytes() +
                                 np.ascontiguousarray(f['triangles'], np.int64).tobytes()).hexdigest()
        all_ok &= (got == expect)
        print(f'    {ok(got == expect)}  archived mesh {g}/{geom} content')

    print('\nT2  gray material = four identical groups (frozen Material / load_phase16 readers)')
    from Paper6_Phase33_Temperature_Dependent_FCT import Material
    from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16
    tdir = WORK / 'selftest'
    tdir.mkdir(parents=True, exist_ok=True)
    kn, alpha = 0.30, -0.10
    mz = write_gray_zip(tdir / 'gray_test.zip', kn, alpha)
    again = write_gray_zip(tdir / 'gray_test.zip', kn, alpha)          # byte-stability check
    m = Material(str(mz))
    mom = load_phase16(str(mz))
    lam = {T: m.props(T)[1] for T in (290.0, 300.0, 310.0)}
    identical = all(np.allclose(lam[T], lam[T][0], rtol=0, atol=0) for T in lam)
    lam0_ok = abs(lam[300.0][0] - kn * L_NM * 1e-9) / (kn * L_NM * 1e-9) < 1e-12
    a_meas = (lam[310.0][0] - lam[290.0][0]) / lam[300.0][0]
    alpha_ok = abs(a_meas - alpha) < 1e-12
    mom_ok = np.allclose(mom['lam'], m.lam0, rtol=1e-12)              # CFL MFP == transport MFP
    C_ok = np.allclose(m.C, C_TOT / 4, rtol=1e-14)
    t2 = identical and lam0_ok and alpha_ok and mom_ok and C_ok and (again == mz)
    print(f'    {ok(identical)}  four groups identical at 290/300/310 K')
    print(f'    {ok(lam0_ok)}  Lambda(300 K) = Kn x 100 nm = {lam[300.0][0] * 1e9:.6f} nm')
    print(f'    {ok(alpha_ok)}  alpha recovered from Material.props = {a_meas:+.12f} (set {alpha:+.2f})')
    print(f'    {ok(mom_ok)}  MFP used for the CFL step equals the transport MFP')
    print(f'    {ok(C_ok)}  constant heat capacity (only Lambda(T) is nonlinear)')
    print(f'    {ok(again == mz)}  material zip is byte-stable on regeneration')
    all_ok &= t2

    print('\nT3  real silicon groups seen by the frozen solver (L = 100 nm)')
    kn_g, alpha_g, kappa_g = real_groups()
    for g in range(4):
        print(f'    group {g + 1}: Kn = {kn_g[g]:.6g}   alpha = {alpha_g[g]:+.5f}   kappa(300 K) = {kappa_g[g]:.6f} W/(m K)')
    t3 = all(-0.12 < a < -0.07 for a in alpha_g) and abs(sum(kappa_g) - 160.476486) < 1e-3
    print(f'    {ok(t3)}  alpha_g in the silicon range and sum kappa_g = 160.4765 W/(m K)')
    all_ok &= t3

    print('\nT4  pre-registered case list')
    cases = case_list()
    print(f'    {len(cases)} cases x 2 biases = {2 * len(cases)} solves')
    for c in cases:
        print(f'      {c["id"]}')
    t4 = len(cases) == 18 and len({c['id'] for c in cases}) == 18
    print(f'    {ok(t4)}  18 distinct cases')
    all_ok &= t4

    if args.full:
        print('\nT5  short G1 solves through the frozen driver (a few minutes)')
        g1 = ARCHIVE / 'G1'
        tests = [('null alpha=0, Kn=0.3', 0.30, 0.0, lambda R: abs(R) < 1e-4),
                 ('ballistic Kn=1000', 1000.0, -0.10, lambda R: abs(R) < 2e-3),
                 ('positive control Kn=0.3', 0.30, -0.10, lambda R: R > 0.01)]
        for name, kn_, a_, rule in tests:
            t0 = time.monotonic()
            out = tdir / f'G1_kn{kn_:g}_a{a_:+.2f}'
            ks = solve_pair_quick(g1, 'left_direct', kn_, a_, out)
            conv = all(v[1] for v in ks.values())
            R = signed_R(ks['forward'][0], ks['reverse'][0]) if conv else float('nan')
            good = conv and rule(R)
            all_ok &= good
            print(f'    {ok(good)}  {name:26s} accepted={conv}  steps={ks["forward"][2]}/{ks["reverse"][2]}  '
                  f'R = {R:+.3e} %  [{time.monotonic() - t0:.0f} s]')

    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the full output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# scan  (one job, many worker processes)
# ========================================================================================
def _worker(task):
    """Solve one (case, bias) with the frozen driver until accepted or the deadline."""
    case, bias, deadline = task
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    if read_result(case, bias) is not None:
        return case['id'], bias, 'already accepted', None
    remaining = deadline - time.time()
    if remaining < 300:
        return case['id'], bias, 'no time left', None
    mz = WORK / 'materials' / f'{case["id"]}.zip'      # written by the parent before the pool starts
    out = WORK / 'calculations' / case['id']
    out.mkdir(parents=True, exist_ok=True)
    log = LOGS / 'cases' / f'{case["id"]}_{bias}.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    try:
        with open(log, 'a') as fh, contextlib.redirect_stdout(fh):
            print(f'--- start {time.strftime("%Y-%m-%d %H:%M:%S")}  budget {remaining:.0f} s', flush=True)
            r = p38.run_one(str(mz), ARCHIVE / case['mesh'], out, case['geom'], bias,
                            scale=RUN['scale'], nd=RUN['nd'], seconds=remaining,
                            maxsteps=10 ** 8, chunk=RUN['chunk'], cfl=RUN['cfl'])
        status = 'ACCEPTED' if r['converged'] else 'not yet accepted'
        return case['id'], bias, status, dict(steps=r['nsteps'], k=r['k_W_mK'],
                                              seconds=round(time.time() - t0))
    except Exception as exc:                       # report, never kill the other workers
        return case['id'], bias, f'ERROR {type(exc).__name__}: {exc}', None


def cmd_scan(args):
    bad = check_frozen()
    if bad:
        print('Frozen files changed:', bad, '-> run selftest.'); return 1
    cases = case_list()
    if args.only:
        cases = [c for c in cases if args.only in c['id']]
    tasks = [(c, b) for c in sorted(cases, key=expected_cost, reverse=True) for b in BIASES]
    todo = [(c, b) for c, b in tasks if read_result(c, b) is None]
    deadline = time.time() + args.hours * 3600.0 - args.margin_seconds
    ncpu = max(1, min(args.cpus, len(todo))) if todo else 1
    print(f'SCAN {len(cases)} cases, {len(todo)} of {len(tasks)} solves still to do, '
          f'{ncpu} worker processes, budget {args.hours} h', flush=True)
    if not todo:
        print('Nothing to do: run  python p6_kernel.py summary'); return 0
    # Write every material file ONCE here, before any worker starts: the forward and reverse
    # workers of a case share one file, and its bytes enter the checkpoint fingerprint.
    for c in cases:
        write_gray_zip(WORK / 'materials' / f'{c["id"]}.zip', c['kn'], c['alpha'])
    ctx = mp.get_context('spawn')                  # clean interpreter per worker
    n_acc = 0
    with ctx.Pool(processes=ncpu, maxtasksperchild=1) as pool:
        for cid, bias, status, info in pool.imap_unordered(_worker, [(c, b, deadline) for c, b in todo]):
            n_acc += status == 'ACCEPTED'
            extra = f'  steps={info["steps"]:,}  k={info["k"]}  {info["seconds"]} s' if info else ''
            print(f'{time.strftime("%H:%M:%S")}  {cid:40s} {bias:7s} {status}{extra}', flush=True)
    left = sum(read_result(c, b) is None for c, b in tasks)
    print(f'\nDONE this job: {n_acc} accepted now; {left} solves still unaccepted.',
          'Resubmit the same job to continue.' if left else 'All accepted: run summary.')
    return 0 if left == 0 else 3


# ========================================================================================
# summary
# ========================================================================================
def cmd_summary(args):
    cases = case_list()
    kn_g, alpha_g, kappa_g = real_groups()
    rows = []
    for c in cases:
        rf, rr = read_result(c, 'forward'), read_result(c, 'reverse')
        row = dict(c)
        if rf and rr:
            kf, kr = rf['k_W_mK'], rr['k_W_mK']
            kbulk = 0.5 * C_TOT * V0 * c['kn'] * L_NM * 1e-9      # 2D bulk kappa at 300 K
            row.update(kF=kf, kR=kr, R=signed_R(kf, kr), S=0.5 * (kf + kr) / kbulk,
                       K=(signed_R(kf, kr) / c['alpha']) if c['alpha'] != 0 else None,
                       steps=f'{rf["nsteps"]}/{rr["nsteps"]}')
        rows.append(row)
    done = [r for r in rows if 'R' in r]
    print('=' * 104)
    print(f'{"case":42s}{"Kn":>10s}{"alpha":>7s}{"kF":>13s}{"kR":>13s}{"R (%)":>13s}{"K":>10s}{"S":>9s}')
    for r in rows:
        if 'R' in r:
            ktxt = ('%10.4f' % r['K']) if r['K'] is not None else ' ' * 10
            print(f'{r["id"]:42s}{r["kn"]:10.5g}{r["alpha"]:+7.2f}{r["kF"]:13.6f}{r["kR"]:13.6f}'
                  f'{r["R"]:+13.6e}{ktxt}{r["S"]:9.5f}')
        else:
            print(f'{r["id"]:42s}{r["kn"]:10.5g}{r["alpha"]:+7.2f}   (not accepted yet)')
    print('=' * 104)
    get = lambda kind, mesh, kn, a, geom='left_direct': next(
        (r for r in done if r['kind'] == kind and r['mesh'] == mesh and r['geom'] == geom
         and abs(r['kn'] - kn) < 1e-9 * max(1, kn) and abs(r['alpha'] - a) < 1e-12), None)
    verdict = {}

    # Rule N
    nul = get('null', 'G3', 0.30, 0.0)
    if nul:
        verdict['N_null_pass'] = abs(nul['R']) < 1e-4
        print(f'Rule N  alpha=0 control: R = {nul["R"]:+.3e} %  -> {ok(verdict["N_null_pass"])} (|R| < 1e-4 %)')
    bal = get('scan', 'G3', 1000.0, -0.10)
    if bal:
        print(f'        ballistic Kn=1000: R = {bal["R"]:+.3e} %   (expected -> 0)')
    ctr = get('ctrl', 'G3', 0.30, -0.10, 'center_direct')
    if ctr:
        print(f'        centred pore Kn=0.3: R = {ctr["R"]:+.3e} %   (mesh-asymmetry residual)')

    # Rule L
    lin_ok = True; nlin = 0
    for kn in (kn_g[0], 0.50, kn_g[1]):
        a, b = get('lin', 'G3', kn, -0.05), get('scan', 'G3', kn, -0.10)
        if a and b:
            q = a['K'] / b['K']; nlin += 1
            good = abs(q - 1) <= RULE_L_TOL; lin_ok &= good
            print(f'Rule L  Kn={kn:.5g}: K(-0.05)/K(-0.10) = {q:.4f}  -> {ok(good)}')
    if nlin == 3:
        verdict['L_linear_pass'] = lin_ok

    # Rule I
    need = [get('scan', 'G3', k, -0.10) for k in kn_g]
    if all(need):
        w = [kappa_g[g] * need[g]['S'] for g in range(4)]       # linear-response current weights
        contrib = [w[g] * alpha_g[g] * need[g]['K'] for g in range(4)]
        R_pred = sum(contrib) / sum(w)
        rel = abs(R_pred - R_COUPLED_G3) / R_COUPLED_G3
        verdict.update(R_pred=R_pred, R_coupled=R_COUPLED_G3, I_rel_diff=rel, I_pass=rel <= RULE_I_TOL)
        print(f'\nRule I  independent-channel prediction of the coupled four-group G3 result')
        for g in range(4):
            print(f'        group {g + 1}: Kn={kn_g[g]:.4g}  S={need[g]["S"]:.4f}  current share '
                  f'{100 * w[g] / sum(w):6.2f} %  alpha={alpha_g[g]:+.4f}  K={need[g]["K"]:.4f}  '
                  f'share of R {100 * contrib[g] / sum(contrib):7.2f} %')
        print(f'        R_pred = {R_pred:+.6f} %   R_coupled(G3) = {R_COUPLED_G3:+.6f} %   '
              f'relative difference {100 * rel:.1f} %  -> {ok(rel <= RULE_I_TOL)} (<= 20 %)')
        print('        DECISION:', 'kernel convolution adopted for Stage 2.' if rel <= RULE_I_TOL else
              'coupling matters: Stage 2 uses the coupled multigroup solver; report the difference.')
    else:
        print('\nRule I  waiting for the four group-Kn scan cases.')
    mesh_pairs = [(get('mesh', 'G4', k, -0.10), get('scan', 'G3', k, -0.10)) for k in kn_g[:2]]
    for (g4, g3) in mesh_pairs:
        if g4 and g3:
            print(f'Mesh    Kn={g3["kn"]:.4g}: K(G4)/K(G3) = {g4["K"] / g3["K"]:.4f}   S(G4)/S(G3) = {g4["S"] / g3["S"]:.4f}')

    sdir = WORK / 'summary'; sdir.mkdir(parents=True, exist_ok=True)
    keys = ['id', 'kind', 'mesh', 'geom', 'kn', 'alpha', 'kF', 'kR', 'R', 'K', 'S', 'steps']
    with open(sdir / 'kernel_table.csv', 'w', newline='') as f:
        wri = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore'); wri.writeheader()
        for r in rows:
            wri.writerow({k: r.get(k) for k in keys})
    (sdir / 'kernel_summary.json').write_text(json.dumps(dict(
        rows=rows, verdict=verdict, real_groups=dict(kn=kn_g, alpha=alpha_g, kappa=kappa_g),
        rules='pre-registered 8 Nov 2026 (script docstring)'), indent=2, default=str))
    if done:
        make_figure(done, kn_g, sdir)
    print(f'\nWritten: {sdir}/kernel_table.csv, kernel_summary.json, Fig_kernel.pdf/.png')
    return 0


def make_figure(done, kn_g, sdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    mm = 1 / 25.4
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'pdf.fonttype': 42})
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 58 * mm), layout='constrained')
    scan = sorted([r for r in done if r['kind'] == 'scan'], key=lambda r: r['kn'])
    lin = [r for r in done if r['kind'] == 'lin']
    msh = [r for r in done if r['kind'] == 'mesh']
    for a in ax:
        for k in kn_g:                                  # the four real silicon groups
            a.axvline(k, color='0.80', lw=0.8, zorder=0)
        a.set_xscale('log'); a.set_xlabel(r'Knudsen number $\mathrm{Kn}=\Lambda/L$')
    ax[0].plot([r['kn'] for r in scan], [r['K'] for r in scan], 'o-', color='#1f4e79', ms=4, lw=1.1,
               label=r'G3, $\alpha=-0.10$')
    if lin:
        ax[0].plot([r['kn'] for r in lin], [r['K'] for r in lin], 's', mfc='none', mec='#b45309',
                   ms=5, label=r'G3, $\alpha=-0.05$')
    if msh:
        ax[0].plot([r['kn'] for r in msh], [r['K'] for r in msh], '^', mfc='none', mec='#047857',
                   ms=5, label=r'G4, $\alpha=-0.10$')
    ax[0].axhline(0, color='0.5', lw=0.6)
    ax[0].set_ylabel(r'kernel $K=\mathcal{R}/\alpha$ (% per unit $\alpha$)')
    ax[0].legend(frameon=False); ax[0].set_title('(a)', loc='left', fontsize=8)
    ax[1].plot([r['kn'] for r in scan], [r['S'] for r in scan], 'o-', color='#7c2d12', ms=4, lw=1.1)
    ax[1].set_yscale('log')
    ax[1].set_ylabel(r'suppression $S=\kappa_\mathrm{eff}/\kappa_\mathrm{bulk}$')
    ax[1].set_title('(b)', loc='left', fontsize=8)
    for a in ax:
        a.margins(x=0.05, y=0.10)
    fig.savefig(sdir / 'Fig_kernel.pdf'); fig.savefig(sdir / 'Fig_kernel.png', dpi=300)
    plt.close(fig)


# ========================================================================================
def main():
    ap = argparse.ArgumentParser(description='Paper 6 Stage 1: gray rectification kernel.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('selftest'); s.add_argument('--full', action='store_true')
    c = sub.add_parser('scan')
    c.add_argument('--cpus', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', '4')))
    c.add_argument('--hours', type=float, default=23.5)
    c.add_argument('--margin-seconds', type=float, default=900.0)
    c.add_argument('--only', default='', help='run only cases whose id contains this text')
    sub.add_parser('summary')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'scan': cmd_scan, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
