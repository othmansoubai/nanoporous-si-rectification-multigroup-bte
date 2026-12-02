#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_angular.py  --  Paper 6: are 8 discrete directions enough?  Angular convergence of the
                   converged-spectrum results (8, 16 and 32 directions)
=========================================================================================

WHY
    Every Paper 6 result is solved with N_d = 8 discrete directions, at the angles
    (d + 1/2) x 45 deg (22.5, 67.5, ... deg), each with weight 1/8. The local maps of Fig. 4
    show straight streaks along these directions: the shadow edges of the pore, seen only along
    the 8 directions (the "ray effect" of the discrete-ordinates method). Two facts were never
    shown in the paper:
      - which N_d was used (the draft defines the directions d = 1 ... N_d but never says 8);
      - that 8 directions are enough for the CONVERGED spectrum. The only angular test so far
        (Phase 36: 16 directions, G3 mesh, the four-group model) changed R by less than 2 %,
        but the four-group model is now known to be wrong (p6_groups, rule NQ) and G3 is not a
        production mesh.
    A referee who sees the streaks will ask. This script answers with the production meshes,
    the converged spectrum (log8, rule NB of p6_groups) and rules fixed before any run.

WHAT IS CHANGED
    Nothing in the solver. The solve is p6_groups.solve_case (version 2), unchanged: the same
    Newton pair, second order, MFP and heat-capacity channels and fast Schur solver. The only
    difference is the number of directions given to the discretisation (Phase 31 build_mesh:
    angles (d + 1/2) 2 pi / N_d, weights 1/N_d); with N_d = 8 everything is the production code
    path. The rectification density of every run (full, MFP channel, heat-capacity channel) is
    kept for the maps.

CASES (fixed 25 November 2026, before any run)
    reference design x_p = 0.35 L, r = 0.18 L, converged grouping log8, bias T_m +/- 10 K,
    mesh levels G5c and G6c (the production Stage 0 meshes), two-level h -> 0 (rule E):
      main      T_m = 300 K, L = 10, 30, 100, 150, 200 nm, N_d = 8, 16, 32          (30 runs)
                (rising branch and the three sizes around the 300 K maximum, L* = 132 nm)
      extremes  T_m = 150 K, L = 300 nm and T_m = 700 K, L = 50 nm (the sizes nearest to the
                maxima of the two end temperatures), N_d = 8 and 32                (8 runs)
      control   centred pore x_p = 0.50 L, r = 0.18 L, T_m = 300 K, L = 100 nm, G6c (the mesh
                of the archived centred map), N_d = 8, 16, 32                       (3 runs)
      ref64     N_d = 64 at T_m = 300 K, L = 30 nm, G5c only: is N_d = 32 itself a good reference?
                                                                                    (1 run)
    42 runs. The N_d = 8 runs repeat archived production runs; they are recomputed so that every
    angular ratio compares two runs of the same code on the same machine.

PRE-REGISTERED RULES (fixed 25 November 2026, before any run)
    C0  (machine checks, command 'check')
        a  frozen sources: p6_adjoint.check_frozen();
        b  fast solver, 8 directions: R(G3 archived, 100 nm, frozen material) = +0.110267053 %
           within 2e-9 (rule F0a of p6_groups);
        c  inputs: the three log8 materials and the archived reference files have the pinned
           md5; the G6c reference mesh is the mesh of the production runs (content hash of the
           archived map); the meshes have 9875 (G5c) and 19995 (G6c) triangles.
    A1  direction sets (exact, 1e-13): for N_d = 8, 16, 32, 64 the solver's directions satisfy
        sum w cos = sum w sin = sum w cos sin = 0 and sum w cos^2 = 1/2 (so the diffusive limit
        is the same for every N_d); the set is mirror-symmetric in x and in y; N_d = 8 gives
        the production angles 22.5 + 45 d deg.
    A2  the equations with 16, 32 and 64 directions (G3 mesh, frozen material, converged state at
        310/290 K): analytic Jacobian = central finite differences within 1e-8 (rule A0 of
        p6_adjoint), and energy balance: the heat current through the hot contact equals the
        current through the cold contact within 1e-10 relative.
    A0  (reproduction, from the runs) every N_d = 8 run of the main and extreme sets gives the
        archived production run (work/specmap/log8_tm*_G*_L*.json of 24 November) within 1e-6
        relative for kF, kR, k_linear and within 1e-6 |R_2nd| for R, R_2nd, R_lambda_only,
        R_C_only; and the same group table (lam_nm, kappa_share, C_share within 1e-12
        relative). The N_d = 8 runs on G6c at 100 nm (reference and centred) give the archived
        maps (work/specdesign/maps, 25 November): R_2nd within 1e-6 x 0.1446 %, the density
        per cell within 1e-6 of its largest value. (Same code, same mesh, same material on
        another processor: the differences expected are ~1e-9; 1e-6 still detects any change
        of mesh, material or code, which moves R by >= 1e-4 relative.)
    A3  symmetry: the centred control gives |R| <= 0.002 % and |R_2nd| <= 0.002 % for every N_d
        (rule S1 of p6_specdesign).
    A4  every run converged (Newton pair) and every level resolved (rule E: unresolved kappa
        share <= 2 %).
    ND  (the question) with two-level h -> 0 values, N_d = 32 as the reference:
            |R(8) / R(32) - 1| <= 2 %  and  |k(8) / k(32) - 1| <= 1 %
        at every point of the main and extreme sets  ->  "8 directions suffice". The paper keeps
        N_d = 8, states it, and quotes the largest |R(8)/R(32) - 1| as the angular uncertainty.
        Otherwise ->  "8 directions do not suffice": the ratios R(32)/R(8) and k(32)/k(8) are
        reported at every point, and with them the test
        ND16  |R(16) / R(32) - 1| <= 1 % and |k(16) / k(32) - 1| <= 0.5 % at the main points
              -> "16 directions suffice"; otherwise the angular sequence is not converged at 32.
        (The 2 % bound is the size of the spectral (log8-log16) and mesh-noise terms already in
        the paper's error budget; 1 % for k because k converges faster than R.)
    Reported, not judged:
        - the same ratios on each mesh level separately (G5c, G6c);
        - the MFP and heat-capacity channels with 8, 16, 32 directions;
        - the observed angular order p = log2(|R8 - R16| / |R16 - R32|) where the sequence is
          monotone;
        - the reference itself (ref64, G5c, 300 K, 30 nm): R(N_d)/R(64) - 1 and k(N_d)/k(64) - 1
          on that mesh for N_d = 8, 16, 32;
        - the 300 K maximum (parabola in ln L through 100, 150, 200 nm, p6_tempmap.peak) for
          each N_d;
        - the maps (G6c, 100 nm): the area-weighted L2 difference of the density between N_d = 8
          and N_d = 32, relative to the N_d = 32 field (full, MFP and heat-capacity channels),
          and the hot-half / cold-half split of R for each N_d. This says how much of the local
          map is angular artefact while the integral R is preserved.

USAGE (inside the p6_tempmap folder; p6_groups.py v2 and p6_fastsolve.py next to this script,
       reference/angular/ from p6_angular.zip)
    python p6_angular.py check                   # C0, A1, A2 (~2 min, < 2 GB)
    python p6_angular.py pool                    # all runs: as many processes at a time as the
                                                 # memory allows (estimates MEM_GB below), largest first
    python p6_angular.py summary                 # A0, A3, A4, ND; angular_summary.json/.csv
    Single runs or subsets (the pool calls these): python p6_angular.py run --only <name>;
    python p6_angular.py run --nd 8 16 --part 1/4 (cost-balanced parts); --force recomputes.
    Finished runs are skipped, so an interrupted run is resumed by the same command.
    Cost per run (log8, 37 groups, measured locally on 2 cores; AWS is ~15 % faster): N_d = 8: G5c
    4 min / 2.5 GB, G6c 13 min / 5.1 GB; N_d = 16 on G5c: 9.4 min / 4.8 GB. From 16 to 32
    directions time and memory grow ~2.5x (measured with 11 groups on G5c: 70 / 160 / 400 s and
    0.8 / 1.9 / 4.6 GB for 8 / 16 / 32 directions). All 42 runs: ~18 process-hours; the largest
    run (N_d = 64) needs ~30 GB, N_d = 32 on G6c ~24 GB.

Prepared with Claude for O. Soubai, 25 November 2026. Uses p6_groups.py (v2) and
p6_fastsolve.py unchanged. Every number in the results comes from running it.
"""

import argparse
import csv
import hashlib
import json
import math
import resource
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
import p6_tempmap as tm                                              # noqa: E402

# ========================================================================================
# 0. constants (all fixed 25 November 2026)
# ========================================================================================
REF_A = BASE / 'reference' / 'angular'               # materials and archived results (p6_angular.zip)
WORK_A = BASE / 'work' / 'angular'
SCHEME = 'log8'                                      # rule NB of p6_groups (groups_summary.json, 24 Nov)
NDS = [8, 16, 32]
ALL_NDS = [8, 16, 32, 64]
LEVELS = ['G5c', 'G6c']
REFERENCE, CENTRED = (0.35, 0.18), (0.50, 0.18)
MAIN = [(300, L) for L in (10.0, 30.0, 100.0, 150.0, 200.0)]
EXTREMES = [(150, 300.0), (700, 50.0)]
EXTREME_NDS = [8, 32]
CONTROL = (300, 100.0, 'G6c')
REF64 = (300, 30.0, 'G5c')
PEAK_LS = (100.0, 150.0, 200.0)

TOL_REPRO, TOL_TABLE = 1e-6, 1e-12
R_MAP_SCALE = 0.1446                                 # % (archived R_2nd of the reference map)
SYM_LIMIT = 0.002                                    # %, rule A3
ND_R, ND_K, ND16_R, ND16_K = 0.02, 0.01, 0.01, 0.005
UNRESOLVED_LIMIT = g.UNRESOLVED_LIMIT                # 0.02
R_G3_ARCHIVED = g.R_G3_ARCHIVED                      # +0.110267053 %
TRIANGLES = {'G5c': 9875, 'G6c': 19995}

# md5 of the inputs (the materials written on AWS on 23 November by p6_groups/p6_specmap; the
# archived results from p6_aws_results.zip and p6_specdesign_results.zip)
PINS = {
    'Si_Tm150_log8.zip': 'f2e868f65ff3b42f148168830d6034e4',
    'Si_Tm300_log8.zip': '2c9e656c81887f6c3484abe6000a40b8',
    'Si_Tm700_log8.zip': '6788838acd0fa420bcb1e8fe68ee6f31',
    'log8_tm300_G5c_L10.json': '863bb3f8b1c232d27a151804b05f0b4c',
    'log8_tm300_G6c_L10.json': '1d376f5bc4ed2002ae876d9314177402',
    'log8_tm300_G5c_L30.json': '6cbb88a996abbd97fc86a115efef80b0',
    'log8_tm300_G6c_L30.json': 'a047b1c593f625bd2533a7f310e40f52',
    'log8_tm300_G5c_L100.json': '09bade43edfbe6114c0202e21030d6fe',
    'log8_tm300_G6c_L100.json': 'dac8cda64cbb541d24c38471176c2ad9',
    'log8_tm300_G5c_L150.json': 'a7994b7d650fe7099ecaf65e0b4d27fa',
    'log8_tm300_G6c_L150.json': '7abbe2d7a11a0d98f58f2fe3434e651f',
    'log8_tm300_G5c_L200.json': 'bd1f6c60b9d4c36da19bcd50b81bee29',
    'log8_tm300_G6c_L200.json': '1f215c8ff371c3e4e3646b3551ee64cd',
    'log8_tm150_G5c_L300.json': '495a0846a85e63c69a32a8e174759858',
    'log8_tm150_G6c_L300.json': '35d4ba0cd595d30884219feaa87c88aa',
    'log8_tm700_G5c_L50.json': '674b86ed12f3e4e5f4a69bc8e3beee5c',
    'log8_tm700_G6c_L50.json': '34a3ab9f4668ce0eb62183e6b56e153f',
    'conv_x0.35_r0.18.json': 'dc7c1e7abac313cac7ac3d1fe1b75489',
    'conv_x0.50_r0.18.json': 'da6eabfe4e1817ea9f37e3dd0cfdbe50',
    'fields_conv_x0.35_r0.18.npz': '44abbf7bea8c9e09c74c7d3baffc206a',
    'fields_conv_x0.50_r0.18.npz': '0aad49f147803acd9522092cc8f7fc73',
}

# content hash (sha256 of nodes bytes + triangles bytes) of the production G6c reference mesh,
# read from the archived map (the mesh of every G6c production run on AWS)
G6C_PRODUCTION_SHA = '905112799474d1bbcaf38cc9a1fbd69fa09194b97973fc1742fd48e5dbb83898'

# relative cost and memory (GB) per run, log8, 2 threads (measured; used to balance --part and
# by run_p6_aws_angular.sh to choose the number of processes)
COST = {(8, 'G5c'): 1.0, (8, 'G6c'): 2.4, (16, 'G5c'): 2.35, (16, 'G6c'): 5.6,
        (32, 'G5c'): 5.9, (32, 'G6c'): 14.0, (64, 'G5c'): 14.7}
# peak memory per run (GB) for 37 groups, with a 25 % margin: measured for N_d = 8 (G5c 2.53,
# G6c 5.09) and N_d = 16 on G5c (4.78); G6c = 2.0 x G5c; 32 and 64 directions = 2.5x the previous
# count (the ratio measured from 16 to 32 with 11 groups). The 150 K material (39 groups) is scaled
# by 39/37. Used by the pool to decide how many runs fit in memory at the same time.
MEM_GB = {(8, 'G5c'): 3.2, (8, 'G6c'): 6.4, (16, 'G5c'): 6.0, (16, 'G6c'): 12.0,
          (32, 'G5c'): 15.0, (32, 'G6c'): 30.0, (64, 'G5c'): 37.0}
GROUPS = {150: 39, 300: 37, 700: 37}


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def mesh_sha(nodes, tri):
    return hashlib.sha256(np.ascontiguousarray(nodes).tobytes() + np.ascontiguousarray(tri).tobytes()).hexdigest()


def material(Tm):
    return REF_A / f'Si_Tm{Tm}_{SCHEME}.zip'


def peak_rss_gb():
    """Peak resident memory of this process so far (Linux: ru_maxrss in kB)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# ========================================================================================
# 1. the number of directions, and the density capture (no change to the solver)
# ========================================================================================
_ND = {'value': 8}
_CAPTURE = {}
_SECOND_ORDER = pa.Discretisation.second_order        # the frozen method, kept before the wrapper


def _disc_init_nd(self, nodes, tri, material_zip=pa.MATERIAL, nd=None):
    """p6_groups._disc_init_n with the number of directions set by set_nd (default 8)."""
    g._disc_init_n(self, nodes, tri, material_zip=material_zip, nd=_ND['value'] if nd is None else nd)


def _second_order_capture(self, mat, *args, **kw):
    """The frozen second_order; its density per cell is copied for the maps (read only)."""
    out = _SECOND_ORDER(self, mat, *args, **kw)
    _CAPTURE[mat.mode] = np.array(out['density'], float)
    _CAPTURE['contact_' + mat.mode] = float(out['contact_part'])
    _CAPTURE['disc'] = self
    return out


def install():
    g.apply_patches()                                 # N groups (p6_groups v2)
    pa.Discretisation.__init__ = _disc_init_nd        # N_d directions
    pa.Discretisation.second_order = _second_order_capture


def set_nd(nd):
    _ND['value'] = int(nd)


# ========================================================================================
# 2. cases, meshes, files
# ========================================================================================
def all_cases(sets=('main', 'extremes', 'control', 'ref64')):
    """(design, Tm, L, level, nd) tuples in the order of the header."""
    out = []
    if 'main' in sets:
        out += [('ref', Tm, L, lev, nd) for nd in NDS for Tm, L in MAIN for lev in LEVELS]
    if 'extremes' in sets:
        out += [('ref', Tm, L, lev, nd) for nd in EXTREME_NDS for Tm, L in EXTREMES for lev in LEVELS]
    if 'control' in sets:
        Tm, L, lev = CONTROL
        out += [('centred', Tm, L, lev, nd) for nd in NDS]
    if 'ref64' in sets:
        Tm, L, lev = REF64
        out += [('ref', Tm, L, lev, 64)]
    return out


def cost(case):
    return COST[(case[4], case[3])] * GROUPS[case[1]] / 37.0


def mem_gb(case):
    return MEM_GB[(case[4], case[3])] * GROUPS[case[1]] / 37.0


def stem(case):
    design, Tm, L, lev, nd = case
    return f'{design}_tm{Tm}_{lev}_L{L:g}_nd{nd}'


def res_path(case):
    return WORK_A / (stem(case) + '.json')


def archived_run(Tm, L, lev):
    return json.loads((REF_A / f'log8_tm{Tm}_{lev}_L{L:g}.json').read_text())


def mesh_for(design, lev):
    """Reference design: the production Stage 0 mesh (p6_tempmap.get_mesh, from your
    p6_tempmap_ready.zip). Centred control: the mesh of the archived centred map."""
    if design == 'ref':
        return tm.get_mesh(lev)
    with np.load(REF_A / 'fields_conv_x0.50_r0.18.npz', allow_pickle=False) as f:
        return f['nodes'].copy(), f['triangles'].copy()


def split_parts(cases, n):
    """Greedy balance by cost (largest first) over n parts; deterministic."""
    parts = [[] for _ in range(n)]
    load = [0.0] * n
    for c in sorted(cases, key=lambda c: (-cost(c), stem(c))):
        i = int(np.argmin(load))
        parts[i].append(c)
        load[i] += cost(c)
    return [sorted(p, key=cost) for p in parts]   # cheap runs first inside a part


# ========================================================================================
# 3. one run
# ========================================================================================
def solve(case):
    design, Tm, L, lev, nd = case
    nodes, tri = mesh_for(design, lev)
    set_nd(nd)
    _CAPTURE.clear()
    t1 = time.monotonic()
    r = g.solve_case(nodes, tri, L, material(Tm), solver='schur')
    disc = _CAPTURE.pop('disc')
    ang = np.degrees(np.arctan2(disc.mesh['dir'][:, 1], disc.mesh['dir'][:, 0])) % 360.0
    xc = disc.centers[:, 0]
    dens = _CAPTURE['full']
    x_p, rad = REFERENCE if design == 'ref' else CENTRED
    r.update(design=design, x_p=x_p, r=rad, Tm=Tm, scheme=SCHEME, level=lev, nd=nd, directions=int(disc.D),
             angles_deg=[float(a) for a in ang], triangles=int(len(tri)), mesh_sha256=mesh_sha(nodes, tri),
             contact_part=_CAPTURE['contact_full'], density_sum=float(dens.sum()),
             hot_half=float(dens[xc < 0.5].sum()), cold_half=float(dens[xc >= 0.5].sum()),
             seconds=round(time.monotonic() - t1, 1), peak_rss_gb_process=round(peak_rss_gb(), 2),
             material_md5=md5(material(Tm)))
    fields = dict(nodes=nodes, triangles=tri, area=disc.area, centers=disc.centers, density=dens,
                  density_MFP=_CAPTURE['lambda_only'], density_C=_CAPTURE['C_only'])
    _CAPTURE.clear()
    return r, fields


def run_one(case, force=False):
    f = res_path(case)
    if f.exists() and not force:
        print(f'{stem(case)}: done - skipped', flush=True)
        return
    r, fields = solve(case)
    WORK_A.mkdir(parents=True, exist_ok=True)
    tmp = f.with_name(f.stem + '_tmp.npz')
    np.savez_compressed(tmp, **fields)
    tmp.replace(f.with_suffix('.npz'))
    tmp = f.with_suffix('.tmp')
    tmp.write_text(json.dumps(r, indent=2))
    tmp.replace(f)                                     # the json last: it marks the run as finished
    print(f'{stem(case):34s} R {r["R"]:+.6f} %  R2 {r["R_2nd"]:+.6f} %  k {r["k_linear"]:.4f} W/mK  '
          f'(MFP {r["R_lambda_only"]:+.6f}, C {r["R_C_only"]:+.6f})  unresolved '
          f'{100 * r["unresolved_kappa_share"]:.2f} %  [{r["seconds"]} s, peak {r["peak_rss_gb_process"]} GB]'
          + ('' if r['converged'] else '  NOT CONVERGED'), flush=True)


# ========================================================================================
# 4. check (C0, A1, A2)
# ========================================================================================
def side_currents(disc, x, eqL, eqR):
    """Heat current (+x) through the hot and the cold contact separately, with the weights of
    p6_adjoint._build_current (their sum is disc.current)."""
    m = disc.mesh
    out = {}
    for side, eq in (('left', eqL), ('right', eqR)):
        cell, sd = disc.contact[side]
        length = np.linalg.norm(np.array([b[1] for b in m['geo']['boundaries'][side]]), axis=1)
        w = (m['C'][None, :, None] * m['v'][None, :, None] * m['dir'][:, 0][None, None, :]
             * length[:, None, None] / m['nd']) * 0.5 * disc.L
        outgoing = (sd > 0)[:, None, :]
        ii = disc.idx(cell[:, None, None], np.arange(disc.G)[None, :, None], np.arange(disc.D)[None, None, :])
        theta = x[np.broadcast_to(ii, w.shape)]
        out[side] = float(np.where(outgoing, w * theta, w * np.broadcast_to(eq[None, :, None], w.shape)).sum())
    return out


def cmd_check(args):
    print('=' * 96)
    print('CHECK p6_angular   python', sys.version.split()[0], ' numpy', np.__version__,
          ' scipy', __import__('scipy').__version__)
    print('=' * 96)
    all_ok = True

    # C0a frozen sources
    good = bool(pa.check_frozen())
    all_ok &= good
    print(f'C0a {ok(good)}  frozen sources')
    install()

    # C0b fast solver with 8 directions
    nodes3, tri3 = pa.load_mesh('G3', 'left_direct')
    set_nd(8)
    r = g.solve_case(nodes3, tri3, 100.0, pa.MATERIAL, solver='schur')
    good = abs(r['R'] - R_G3_ARCHIVED) < 2e-9 and r['converged']
    all_ok &= good
    print(f'C0b {ok(good)}  R(G3 archived, 8 directions) = {r["R"]:+.9f} %  (archived {R_G3_ARCHIVED:+.9f} %)')

    # C0c inputs
    print('C0c inputs (reference/angular)')
    for name, want in PINS.items():
        p = REF_A / name
        have = md5(p) if p.exists() else 'missing'
        good = have == want
        all_ok &= good
        print(f'    {ok(good)}  {name:30s} {have[:8]}')
    for lev in LEVELS:
        nodes, tri = tm.get_mesh(lev)
        good = len(tri) == TRIANGLES[lev]
        line = f'{len(tri)} triangles'
        if lev == 'G6c':
            sha = mesh_sha(nodes, tri)
            good &= sha == G6C_PRODUCTION_SHA
            line += f', content {sha[:16]}... ' + ('= production mesh' if sha == G6C_PRODUCTION_SHA
                                                    else 'is NOT the production mesh of the archived runs')
        all_ok &= good
        print(f'    {ok(good)}  {lev} reference mesh: {line}')

    # A1 direction sets, A2 Jacobian and energy balance
    print('A1  direction sets / A2 equations with 16, 32, 64 directions (G3, frozen material, 310/290 K)')
    for nd in ALL_NDS:
        set_nd(nd)
        t1 = time.monotonic()
        disc = ps.ScaledDiscretisation(nodes3, tri3, 100.0, material_zip=pa.MATERIAL)
        d = disc.mesh['dir']
        w = np.full(nd, 1.0 / nd)
        mom = max(abs(w @ d[:, 0]), abs(w @ d[:, 1]), abs(w @ (d[:, 0] * d[:, 1])), abs(w @ d[:, 0] ** 2 - 0.5))
        ang = np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 360.0
        mirror_x = np.sort((180.0 - ang) % 360.0)
        mirror_y = np.sort((-ang) % 360.0)
        sym = max(np.abs(mirror_x - np.sort(ang)).max(), np.abs(mirror_y - np.sort(ang)).max())
        good = disc.D == nd and mom < 1e-13 and sym < 1e-9
        if nd == 8:
            good &= bool(np.allclose(np.sort(ang), 22.5 + 45.0 * np.arange(8), atol=1e-12))
        all_ok &= good
        print(f'    A1 {ok(good)}  N_d = {nd:2d}: first angle {np.sort(ang)[0]:.4f} deg, moments error {mom:.1e}, '
              f'mirror error {sym:.1e} deg')
        if nd == 8:
            continue
        fs.install(pa)
        fs.CONTEXT['disc'] = disc
        try:
            mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
            x, k, info = disc.newton(mat, 310.0, 290.0)
            A = disc.jacobian(x, mat, 310.0, 290.0)
            v = np.random.default_rng(2026).standard_normal(x.size)
            fd = (disc.residual(x + 1e-4 * v, mat, 310.0, 290.0)
                  - disc.residual(x - 1e-4 * v, mat, 310.0, 290.0)) / 2e-4
            rel = float(np.max(np.abs(fd - A @ v)) / np.max(np.abs(fd)))
            eqL, _ = mat.eq_lam(np.array(310.0))
            eqR, _ = mat.eq_lam(np.array(290.0))
            sc = side_currents(disc, x, eqL, eqR)
            total = disc.current(x, eqL, eqR)
            bal = abs(sc['left'] - sc['right']) / abs(total)
            split = abs(sc['left'] + sc['right'] - total) / abs(total)
            good = info['converged'] and rel < 1e-8 and bal < 1e-10 and split < 1e-12
            all_ok &= good
            print(f'    A2 {ok(good)}  N_d = {nd:2d}: Jacobian vs FD {rel:.1e}, hot/cold current balance {bal:.1e}, '
                  f'k = {k:.6f} W/mK  [{time.monotonic() - t1:.1f} s]')
        finally:
            fs.CONTEXT.pop('disc', None)
    set_nd(8)
    n = len(all_cases())
    print(f'\n{n} runs: main {len(all_cases(("main",)))}, extremes {len(all_cases(("extremes",)))}, '
          f'control {len(all_cases(("control",)))}, ref64 {len(all_cases(("ref64",)))}')
    print('CHECK', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    return 0 if all_ok else 1


# ========================================================================================
# 5. run
# ========================================================================================
def cmd_run(args):
    install()
    cases = [c for c in all_cases(args.cases) if c[4] in args.nd and c[3] in args.levels]
    if args.only:
        cases = [c for c in all_cases() if stem(c) in args.only]
        if len(cases) != len(args.only):
            print('unknown run name(s):', sorted(set(args.only) - {stem(c) for c in cases}))
            return 1
    if args.part:
        i, n = (int(s) for s in args.part.split('/'))
        cases = split_parts(cases, n)[i - 1]
    print(f'p6_angular run: {len(cases)} runs, N_d in {args.nd}, part {args.part or "all"}, '
          f'python {sys.version.split()[0]}', flush=True)
    for c in cases:
        run_one(c, force=args.force)
    print('PART DONE', flush=True)
    return 0


def mem_total_gb():
    with open('/proc/meminfo') as f:
        for line in f:
            if line.startswith('MemTotal'):
                return int(line.split()[1]) / 1e6
    return 8.0


def cmd_pool(args):
    """Run every unfinished case in its own process; start the largest first and add cases
    while the estimated memory of the running ones stays below the budget (default: total
    memory - 4 GB) and fewer than cores/2 processes run. A case larger than the budget runs alone."""
    import os
    import subprocess
    budget = args.mem if args.mem else mem_total_gb() - 4.0
    maxproc = args.procs if args.procs else max(1, (os.cpu_count() or 2) // 2)
    chosen = [c for c in all_cases(args.cases) if c[4] in args.nd and c[3] in args.levels]
    todo = sorted([c for c in chosen if not res_path(c).exists()], key=lambda c: (-mem_gb(c), stem(c)))
    done_before = len(chosen) - len(todo)
    logs = BASE / 'logs'
    logs.mkdir(exist_ok=True)
    print(f'p6_angular pool: {len(todo)} runs to do ({done_before} already done), memory budget {budget:.0f} GB, '
          f'at most {maxproc} processes', flush=True)
    running, failed, t0 = {}, [], time.monotonic()
    while todo or running:
        used = sum(m for _, _, m in running.values())
        for c in list(todo):
            if len(running) >= maxproc:
                break
            if used + mem_gb(c) <= budget or not running:
                log = open(logs / f'angular_{stem(c)}.txt', 'w')
                pr = subprocess.Popen([sys.executable, '-u', str(Path(__file__).resolve()), 'run', '--only', stem(c)],
                                      stdout=log, stderr=subprocess.STDOUT, cwd=str(BASE))
                running[pr.pid] = (c, pr, mem_gb(c))
                used += mem_gb(c)
                todo.remove(c)
                print(f'  [{(time.monotonic() - t0) / 60:6.1f} min] start {stem(c):34s} (~{mem_gb(c):.0f} GB; '
                      f'{len(running)} running, ~{used:.0f} GB)', flush=True)
        time.sleep(5)
        for pid in list(running):
            c, pr, _ = running[pid]
            if pr.poll() is None:
                continue
            del running[pid]
            good = pr.returncode == 0 and res_path(c).exists()
            if not good:
                failed.append(stem(c))
            q = json.loads(res_path(c).read_text()) if good else None
            print(f'  [{(time.monotonic() - t0) / 60:6.1f} min] {"done " if good else "FAILED"} {stem(c):34s}'
                  + (f' R {q["R"]:+.6f} %  k {q["k_linear"]:.4f}  [{q["seconds"]:.0f} s, {q["peak_rss_gb_process"]} GB]'
                     + ('' if q['converged'] else '  NOT CONVERGED') if q else
                     f'  (exit code {pr.returncode}; see logs/angular_{stem(c)}.txt)'), flush=True)
    print(f'POOL DONE: {len(failed)} failed' + (f': {failed}' if failed else ''), flush=True)
    return 1 if failed else 0


# ========================================================================================
# 6. summary (A0, A3, A4, ND)
# ========================================================================================
def load_runs():
    out = {}
    for f in sorted(WORK_A.glob('*.json')):
        if f.name.startswith('angular_summary'):
            continue
        q = json.loads(f.read_text())
        out[(q['design'], q['Tm'], q['L_nm'], q['level'], q['nd'])] = q
    return out


def h0(runs, design, Tm, L, nd, key):
    """Two-level h -> 0 (p6_tempmap.h_to_zero, rule E) of one quantity."""
    sub = {}
    for lev in LEVELS:
        q = runs.get((design, Tm, L, lev, nd))
        if q is not None:
            d = dict(q)
            d['R'] = q[key]
            sub[(Tm, L, lev)] = d
    return tm.h_to_zero(sub, Tm, L, LEVELS)


def rel(a, b):
    return a / b - 1.0 if (a is not None and b not in (None, 0.0)) else None


def l2_rel(a, b, area):
    """Area-weighted L2 norm of a - b relative to that of b."""
    return float(math.sqrt(float(area @ (a - b) ** 2) / float(area @ b ** 2)))


def cmd_summary(args):
    runs = load_runs()
    expected = all_cases()
    missing = [c for c in expected if c not in runs]
    print('=' * 100)
    print(f'p6_angular summary: {len(runs)} of {len(expected)} runs present')
    print('=' * 100)
    out = dict(scheme=SCHEME, nds=NDS, missing=[stem(c) for c in missing])
    all_ok = True

    # ---- A4 converged, resolved
    bad = [stem(c) for c, q in runs.items() if not q['converged']]
    unres = [stem(c) for c, q in runs.items() if q['unresolved_kappa_share'] > UNRESOLVED_LIMIT]
    a4 = not bad and not unres
    all_ok &= a4
    print(f'A4  {ok(a4)}  not converged: {bad or "none"}; unresolved levels: {unres or "none"}')
    out['A4'] = dict(passed=a4, not_converged=bad, unresolved=unres)

    # ---- A0 reproduction of the archived N_d = 8 runs
    print('\nA0  N_d = 8 against the archived production runs (largest relative difference)')
    worst, worst_tab, a0_rows = 0.0, 0.0, []
    for (design, Tm, L, lev, nd), q in sorted(runs.items()):
        if design != 'ref' or nd != 8:
            continue
        a = archived_run(Tm, L, lev)
        d_k = max(abs(q[k] / a[k] - 1.0) for k in ('kF', 'kR', 'k_linear'))
        sR = abs(a['R_2nd'])
        d_R = max(abs(q[k] - a[k]) / sR for k in ('R', 'R_2nd', 'R_lambda_only', 'R_C_only'))
        d_t = max(float(np.max(np.abs(np.array(q[k]) / np.array(a[k]) - 1.0)))
                  for k in ('lam_nm', 'kappa_share', 'C_share'))
        worst, worst_tab = max(worst, d_k, d_R), max(worst_tab, d_t)
        a0_rows.append(dict(Tm=Tm, L_nm=L, level=lev, d_k=d_k, d_R=d_R, d_table=d_t))
        print(f'    T_m = {Tm} K  L = {L:5g} nm  {lev}:  k {d_k:.1e}   R {d_R:.1e}   group table {d_t:.1e}')
    maps_ok, maps_lines = True, []
    for design, fname, jname in (('ref', 'fields_conv_x0.35_r0.18.npz', 'conv_x0.35_r0.18.json'),
                                 ('centred', 'fields_conv_x0.50_r0.18.npz', 'conv_x0.50_r0.18.json')):
        key = (design, CONTROL[0], CONTROL[1], CONTROL[2], 8)
        if key not in runs:
            maps_ok = False
            continue
        q = runs[key]
        arch = json.loads((REF_A / jname).read_text())
        dR = abs(q['R_2nd'] - arch['R']) / R_MAP_SCALE
        with np.load(REF_A / fname) as fa, np.load(res_path(key).with_suffix('.npz')) as fb:
            dd = float(np.max(np.abs(fb['density'] - fa['density'])) / np.max(np.abs(fa['density'])))
        good = dR <= TOL_REPRO and dd <= TOL_REPRO
        maps_ok &= good
        maps_lines.append(f'    {design:7s} map (G6c, 100 nm): R_2nd {dR:.1e} (of 0.1446 %), density per cell {dd:.1e}')
    for line in maps_lines:
        print(line)
    a0 = bool(a0_rows) and worst <= TOL_REPRO and worst_tab <= TOL_TABLE and maps_ok
    n8 = len([c for c in expected if c[0] == 'ref' and c[4] == 8])
    if len(a0_rows) != n8:
        print(f'    {len(a0_rows)} of {n8} N_d = 8 runs present')
    a0 &= len(a0_rows) == n8
    all_ok &= a0
    print(f'    {ok(a0)}  largest difference {worst:.1e} (limit {TOL_REPRO:g}), group tables {worst_tab:.1e} '
          f'(limit {TOL_TABLE:g}), maps {"ok" if maps_ok else "NOT ok or missing"}')
    out['A0'] = dict(passed=a0, worst=worst, worst_table=worst_tab, rows=a0_rows, maps=maps_lines)

    # ---- A3 symmetry of the centred control
    print('\nA3  centred control (x_p = 0.50 L, G6c, 300 K, 100 nm)')
    a3_rows, a3 = [], True
    for nd in NDS:
        q = runs.get(('centred', CONTROL[0], CONTROL[1], CONTROL[2], nd))
        if q is None:
            a3 = False
            continue
        good = abs(q['R']) <= SYM_LIMIT and abs(q['R_2nd']) <= SYM_LIMIT
        a3 &= good
        a3_rows.append(dict(nd=nd, R=q['R'], R_2nd=q['R_2nd']))
        print(f'    {ok(good)}  N_d = {nd:2d}: R {q["R"]:+.6f} %  R_2nd {q["R_2nd"]:+.6f} %  (limit {SYM_LIMIT} %)')
    all_ok &= a3
    out['A3'] = dict(passed=a3, rows=a3_rows)

    # ---- ND angular convergence (two-level h -> 0)
    print('\nND  two-level h -> 0 values; ratios to N_d = 32')
    hdr = (f'{"T_m":>4s} {"L":>5s} {"N_d":>4s} {"R (%)":>10s} {"k (W/mK)":>10s} {"R_MFP":>10s} {"R_C":>10s} '
           f'{"R/R32-1":>9s} {"k/k32-1":>9s} {"G5c R/R32-1":>12s} {"G6c R/R32-1":>12s}')
    print(hdr)
    rows, nd_ok, nd16_ok, worst_R, worst_k = [], True, True, 0.0, 0.0
    for Tm, L in MAIN + EXTREMES:
        nds = NDS if (Tm, L) in MAIN else EXTREME_NDS
        val = {nd: {k: h0(runs, 'ref', Tm, L, nd, k)
                    for k in ('R', 'k_linear', 'R_lambda_only', 'R_C_only')} for nd in nds}
        lev_ratio = {}
        for lev in LEVELS:
            for nd in nds:
                a, b = runs.get(('ref', Tm, L, lev, nd)), runs.get(('ref', Tm, L, lev, 32))
                lev_ratio[(lev, nd)] = rel(a['R'], b['R']) if a and b else None
        R32, k32 = val[32]['R'], val[32]['k_linear']
        for nd in nds:
            v = val[nd]
            dR, dk = rel(v['R'], R32), rel(v['k_linear'], k32)
            row = dict(Tm=Tm, L_nm=L, nd=nd, R=v['R'], k=v['k_linear'], R_MFP=v['R_lambda_only'], R_C=v['R_C_only'],
                       dR_vs_32=dR, dk_vs_32=dk, dR_vs_32_G5c=lev_ratio[('G5c', nd)],
                       dR_vs_32_G6c=lev_ratio[('G6c', nd)])
            rows.append(row)
            f = (lambda x, w=10, p=6: f'{x:{w}.{p}f}' if x is not None else f'{"-":>{w}s}')
            g_ = (lambda x, w=9: f'{100 * x:+{w - 1}.2f}%' if x is not None else f'{"-":>{w}s}')
            print(f'{Tm:4d} {L:5g} {nd:4d} {f(v["R"])} {f(v["k_linear"], 10, 4)} {f(v["R_lambda_only"])} '
                  f'{f(v["R_C_only"])} {g_(dR)} {g_(dk)} {g_(lev_ratio[("G5c", nd)], 12)} {g_(lev_ratio[("G6c", nd)], 12)}')
            if nd == 8:
                if dR is None or dk is None:
                    nd_ok = False
                else:
                    worst_R, worst_k = max(worst_R, abs(dR)), max(worst_k, abs(dk))
                    nd_ok &= abs(dR) <= ND_R and abs(dk) <= ND_K
            if nd == 16:
                if dR is None or dk is None:
                    nd16_ok = False
                else:
                    nd16_ok &= abs(dR) <= ND16_R and abs(dk) <= ND16_K
        # observed angular order (reported)
        if (Tm, L) in MAIN and all(val[n]['R'] is not None for n in NDS):
            a, b = val[8]['R'] - val[16]['R'], val[16]['R'] - val[32]['R']
            p = math.log2(abs(a / b)) if (a * b > 0 and b != 0) else None
            rows[-1]['observed_order_R'] = p
    if missing:
        nd_ok = False
    verdict = ('8 directions suffice' if nd_ok else
               ('8 directions do NOT suffice; 16 directions suffice' if nd16_ok else
                '8 directions do NOT suffice; the sequence is not converged at 32 directions'))
    if missing:
        verdict = 'not evaluated: runs missing'
    print(f'\nND  {ok(nd_ok)}  largest |R(8)/R(32) - 1| = {100 * worst_R:.2f} % (limit {100 * ND_R:g} %), '
          f'largest |k(8)/k(32) - 1| = {100 * worst_k:.2f} % (limit {100 * ND_K:g} %)')
    print(f'    -> {verdict}')
    orders = [(r['L_nm'], r.get('observed_order_R')) for r in rows if 'observed_order_R' in r]
    print('    observed angular order of R (main points):',
          ', '.join(f'{L:g} nm: {p:.2f}' if p is not None else f'{L:g} nm: not monotone' for L, p in orders))
    out['ND'] = dict(passed=nd_ok, nd16_passed=nd16_ok, verdict=verdict, worst_dR=worst_R, worst_dk=worst_k,
                     limits=dict(R=ND_R, k=ND_K, R16=ND16_R, k16=ND16_K), rows=rows)

    # ---- reported: is N_d = 32 a good reference? (one mesh, one point)
    Tm, L, lev = REF64
    q64 = runs.get(('ref', Tm, L, lev, 64))
    out['ref64'] = None
    if q64:
        print(f'\nReported: reference check with N_d = 64 ({lev}, {Tm} K, {L:g} nm, same mesh)')
        r64 = {}
        for nd in NDS:
            q = runs.get(('ref', Tm, L, lev, nd))
            if q:
                r64[nd] = dict(dR=rel(q['R'], q64['R']), dk=rel(q['k_linear'], q64['k_linear']))
                print(f'    N_d = {nd:2d}: R/R64 - 1 = {100 * r64[nd]["dR"]:+.2f} %   k/k64 - 1 = {100 * r64[nd]["dk"]:+.3f} %')
        print(f'    N_d = 64: R {q64["R"]:+.6f} %  k {q64["k_linear"]:.4f} W/mK')
        out['ref64'] = dict(R=q64['R'], k=q64['k_linear'], ratios={str(k): v for k, v in r64.items()})

    # ---- reported: the 300 K maximum for each N_d
    print('\nReported: 300 K maximum (parabola in ln L through 100, 150, 200 nm)')
    peaks = {}
    for nd in NDS:
        Rs = [h0(runs, 'ref', 300, L, nd, 'R') for L in PEAK_LS]
        if any(x is None for x in Rs):
            continue
        pk = tm.peak(np.array(PEAK_LS), np.array(Rs))
        peaks[nd] = pk
        print(f'    N_d = {nd:2d}: ' + (f'L* = {pk[0]:.1f} nm, R_max = {pk[1]:.5f} %' if pk else 'no interior maximum'))
    out['peaks_300K'] = {str(k): v for k, v in peaks.items()}

    # ---- reported: the maps
    print('\nReported: maps (reference design, G6c, 300 K, 100 nm)')
    maps = {}
    key32 = ('ref', 300, 100.0, 'G6c', 32)
    if key32 in runs:
        with np.load(res_path(key32).with_suffix('.npz')) as f32:
            ref = {k: f32[k].copy() for k in ('density', 'density_MFP', 'density_C', 'area')}
        for nd in NDS:
            key = ('ref', 300, 100.0, 'G6c', nd)
            if key not in runs:
                continue
            q = runs[key]
            with np.load(res_path(key).with_suffix('.npz')) as f:
                diff = {k: l2_rel(f[k], ref[k], ref['area']) for k in ('density', 'density_MFP', 'density_C')}
            maps[nd] = dict(l2_vs_32=diff, hot_half=q['hot_half'], cold_half=q['cold_half'], R_2nd=q['R_2nd'],
                            contact_part=q['contact_part'])
            print(f'    N_d = {nd:2d}: L2 difference to N_d = 32: full {100 * diff["density"]:6.2f} %, '
                  f'MFP {100 * diff["density_MFP"]:6.2f} %, C {100 * diff["density_C"]:6.2f} %;  '
                  f'hot half {q["hot_half"]:+.3f} %, cold half {q["cold_half"]:+.3f} %;  R_2nd {q["R_2nd"]:+.6f} %')
    out['maps_G6c_100nm'] = {str(k): v for k, v in maps.items()}

    # ---- cost (for the record)
    out['seconds'] = {stem(c): q['seconds'] for c, q in runs.items()}
    out['peak_rss_gb_process'] = {stem(c): q['peak_rss_gb_process'] for c, q in runs.items()}
    out['all_rules_passed'] = bool(all_ok and nd_ok)

    WORK_A.mkdir(parents=True, exist_ok=True)
    (WORK_A / 'angular_summary.json').write_text(json.dumps(out, indent=2))
    with open(WORK_A / 'angular_summary.csv', 'w', newline='') as fh:
        keys = []
        for r in rows:
            keys += [k for k in r if k not in keys]
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f'\nwritten {WORK_A / "angular_summary.json"} and angular_summary.csv')
    print('SUMMARY:', 'machine rules A0, A3, A4 PASSED' if all_ok else 'a machine rule FAILED (send me the output)',
          '|', verdict)
    return 0 if all_ok else 1


# ========================================================================================
# 7. main
# ========================================================================================
def main():
    ap = argparse.ArgumentParser(description='Paper 6: angular convergence (8, 16, 32 directions).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('check')
    pr = sub.add_parser('run')
    pr.add_argument('--nd', type=int, nargs='+', default=ALL_NDS, choices=ALL_NDS)
    pr.add_argument('--cases', nargs='+', default=['main', 'extremes', 'control', 'ref64'],
                    choices=['main', 'extremes', 'control', 'ref64'])
    pr.add_argument('--levels', nargs='+', default=LEVELS, choices=LEVELS)
    pr.add_argument('--only', nargs='+', default=None, help='run names, e.g. ref_tm300_G5c_L30_nd16')
    pr.add_argument('--part', default=None, help='i/n: the i-th of n cost-balanced parts')
    pr.add_argument('--force', action='store_true')
    pp = sub.add_parser('pool')
    pp.add_argument('--mem', type=float, default=None, help='memory budget in GB (default: total - 4)')
    pp.add_argument('--procs', type=int, default=None, help='largest number of processes (default: cores/2)')
    pp.add_argument('--nd', type=int, nargs='+', default=ALL_NDS, choices=ALL_NDS)
    pp.add_argument('--cases', nargs='+', default=['main', 'extremes', 'control', 'ref64'],
                    choices=['main', 'extremes', 'control', 'ref64'])
    pp.add_argument('--levels', nargs='+', default=LEVELS, choices=LEVELS)
    sub.add_parser('summary')
    args = ap.parse_args()
    return {'check': cmd_check, 'run': cmd_run, 'pool': cmd_pool, 'summary': cmd_summary}[args.cmd](args)


if __name__ == '__main__':
    sys.exit(main())
