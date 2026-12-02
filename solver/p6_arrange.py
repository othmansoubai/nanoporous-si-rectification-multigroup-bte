#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_arrange.py  --  Paper 6, new Section 4.8: from one pore to pore arrangements   (version 3, stage 2)
=====================================================================================================
VERSION 3 (28 November 2026) REPLACES version 2 (md5 6707dc57), which ran stage 1 on AWS on 27-28 Nov
(results p6_arrange_results.zip md5 35d9273b: 40 of 42 cases; the graded triangle G100 could not be
factorised by SciPy's SuperLU and is NOT computed, by decision). Every stage-1 case, rule and number is
kept unchanged (python p6_arrange.py summary reproduces the stage-1 summary). Version 3 adds:

  1. STAGE 2 = the real silicon spectrum (log8, 37 groups) in the arrays (cases below, 'STAGE 2').
  2. A FIX of a latent bug of version 2 (it did not affect stage 1, see below): run_case set the number
     of directions BEFORE it asked for the gray material, and make_gray() re-applies the p6_groups
     patches, which restores the default of 8 directions. Stage 1 was safe because the check step had
     created the gray material before any case ran (make_gray then returns at once), and the G4s/G5s
     consistency of the figures (F8) confirms it. Version 3 asks for the material FIRST, then sets the
     directions, and every case now STOPS with an error if the solver did not use the planned number
     of directions (nd_used is written to every result). Two stage-1 cases are re-run with version 3
     and must be IDENTICAL to stage 1 (rule V3).
  3. One command does everything on the instance (no bash script):
         nohup ~/p6_env/bin/python -u p6_arrange.py stage2 --shutdown > stage2.out 2>&1 &
     = check, gray cases, silicon cases (memory-aware, in a fixed priority order), summary, results
     zip, and switching the instance off.
  4. Memory of every silicon case estimated from MEASURED gray peaks (stage 1 and the gray cases of
     stage 2, which run first): silicon about 1 + 37 x (gray peak - 0.14) GB (one sparse LU per group,
     37 groups, all with the same sparsity; details in estimate_gb), and corrected while the run goes:
     if a finished silicon case needed more than estimated, every later estimate is raised by the same
     ratio (never lowered). Budget: total memory - 6 GB. A case killed for memory is retried alone.
  5. A second fix, found in the local test of stage 2 (silicon basic array, coarse mesh, 16 directions):
     GMRES on the temperature system could stagnate when its right-hand side is tiny, run to 10 000
     iterations and stop the case. Version 3 caps it at 3 restart cycles and lets the unchanged test of
     the FULL system decide (residual <= 1e-12, one refinement, stop above 1e-10). Details at
     _solve_once_v3. Stage 1 is not affected (every solve converged within one cycle; rule V3).
  Measured cost of silicon strips (local, 28 Nov): about 90 GMRES iterations per solve on the 1000 nm
  strips (gray: 22), 29 solves per case, about 0.14 s per iteration and per GB of LU factors. Stage 2
  should take about a day on the r7i.4xlarge of stage 1 (the two G5s silicon cases, 80-90 GB and about
  9-10 h each, cannot run at the same time).

STAGE 2 (fixed 28 November 2026, before any stage-2 run)
    Silicon (log8), 16 directions (32 would need about 4x the memory: 300+ GB on G5s):
      Si_A100_G4s, Si_A100_G5s, Si_C100_G4s, Si_C100_G5s      basic and staggered arrays, two meshes
                                                               -> h -> 0 (rule E of p6_groups)
      Si_ref1_G5s, Si_N2_G5s, Si_N4_G5s                        one, two and four pores in series
      Si_A100_G1s, Si_C100_G1s with 16 and 32 directions       angular check of silicon (coarse mesh)
      T4_v3                                                     T4 of stage 1 re-run (rule V3)
    Gray (their law), 16 / 32 directions: ref1 G5s (16); A100, C100 on G1s and G2s (16 and 32);
      gray_A100_G4s_nd16_v3 (re-run, rule V3).
    New coarse mesh levels (same recipe): G1s wall 2.00 / far 10.0 nm, G2s 1.40 / 7.00 nm.
    WHY the angular check is done this way. 32 directions for silicon fit only on a coarse mesh. But the
    gray probes (Claude, local, 28 Nov) show that the 16-vs-32 difference of R GROWS as the mesh is
    refined (numerical diffusion of a coarse mesh smears the ray effects), basic array A100:
        G1s +4.0 %   G2s +5.5 %   G4s +7.0 %   G5s +7.6 %      (staggered C100: G1s +1.5 %, G4s +2.7 %)
    So the coarse silicon value is NOT the answer; what it measures is how much larger or smaller the
    angular error of silicon is than that of gray ON THE SAME MESH (s, rule A2), and the silicon
    32-direction value is ESTIMATED with s and the gray angular error at h -> 0.
    Fields (temperature, heat flux, rectification density) saved for Si_A100_G5s, Si_C100_G5s, Si_N4_G5s.

STAGE-2 RULES (pre-registered)
    V3  T4_v3 = T4 and gray_A100_G4s_nd16_v3 = gray_A100_G4s_nd16 of stage 1: R, kF, kR within 1e-12
        relative (the fixed code path gives the stage-1 numbers)
    NDV every stage-2 result has nd_used = nd (the solver used the planned number of directions)
    C2  every stage-2 case present, converged (Newton pair), Schur full-system residual <= 1e-10 (the
        solves whose GMRES reached the version-3 cap are counted and listed)
    E2  silicon |R(G5s)/R(G4s) - 1| <= 5 % for A100 and C100 (as F8 of the figures). If it holds, the
        h -> 0 value is quoted; if not, the G5s value is quoted with the difference as mesh uncertainty
    I2  R_Si / R_gray at 16 directions, h -> 0, for A100 and C100 (gray: stage-1 G4s and G5s, 16
        directions). Reference: the single pore, R_Si(ref1) / R_gray(ref1), G5s, 16 directions.
        'Same spectral effect as one pore' if the array ratio is within 25 % of the single-pore ratio;
        otherwise the arrangement changes how the spectrum acts (reported either way)
    I3  silicon series R(N2)/R(ref1), R(N4)/R(ref1) (G5s, 16 directions), next to gray at 16 directions
    A2  q = R(16)/R(32) - 1 on G1s, for silicon and gray; s = q_Si / q_gray (A100, C100). Estimate of
        the silicon value with 32 directions: R_Si,32 = R_Si,16(h -> 0) / (1 + s q_gray,h->0), where
        q_gray,h->0 comes from the stage-1 gray h -> 0 values with 16 and 32 directions. Reported as the
        angular uncertainty of the silicon arrays (an estimate, not a pass/fail rule)
    Units and conventions as stage 1: R = 100 (kF - kR) / max(kF, kR); their convention 100 (kF/kR - 1).

STAGE-2 USAGE (on the stopped stage-1 instance, in ~/p6_tempmap, after unzipping p6_arrange_v3.zip)
    nohup ~/p6_env/bin/python -u p6_arrange.py stage2 --shutdown > stage2.out 2>&1 &
    python p6_arrange.py check                    # stage-1 checks + new meshes + the fix (part of stage2)
    python p6_arrange.py run --stage 2            # only the run (finished cases are skipped)
    python p6_arrange.py summary2                 # stage-2 rules and tables (part of stage2)
    python p6_arrange.py plan                     # cases, memory estimates, start order (no solving)

---------------------------------------------------------------------------------------------- version 2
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
import contextlib
import csv
import hashlib
import json
import math
import os
import resource
import subprocess
import sys
import time
import zipfile
from pathlib import Path

# version 3: the thread settings of the old bash script, set here before numpy is imported
# (each case runs in its own process with 2 BLAS threads; matplotlib never opens a window)
for _k, _v in (('MPLBACKEND', 'Agg'), ('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'),
               ('MKL_NUM_THREADS', '2')):
    os.environ.setdefault(_k, _v)

import numpy as np                                                   # noqa: E402

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / 'src'))
import p6_tempmap as tm                                              # noqa: E402
import p6_adjoint as pa                                              # noqa: E402
import p6_groups as g                                                # noqa: E402
import p6_fastsolve as fs                                            # noqa: E402
import p6_sizemap as ps                                              # noqa: E402
import p6_strip as st                                                # noqa: E402
import p6_chak as ch                                                 # noqa: E402
import Paper6_Phase29_Unstructured_Reconstruction as p29             # noqa: E402

VERSION = 3
WORK = BASE / 'work' / 'arrange'
REF = BASE / 'reference' / 'arrange'
MATERIAL = REF / 'Si_Tm300_log8.zip'                  # Othman's archived material (23 Nov)
MATERIAL_MD5 = '2c9e656c8188'
ARCHIVED = REF / 'log8_tm300_G5c_L100.json'           # his production run, 8 directions
ARCHIVED32 = REF / 'ref_tm300_G5c_L100_nd32.json'     # his angular run, 32 directions (26 Nov)
GRAY = WORK / 'gray_chakraborty2019.zip'
LEVELS = {'G4s': (0.70, 3.50), 'G5s': (0.50, 2.50), 'G6s': (0.35, 1.75),
          'G1s': (2.00, 10.0), 'G2s': (1.40, 7.00)}            # version 3: two coarse levels (angular check)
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
# stage-1 cases that are NOT computed, by decision (28 Nov): SciPy's SuperLU cannot store the factors
EXPECTED_MISSING = {'gray_G100_G4s_nd16': 'SuperLU could not store the factors (3.7 million unknowns)',
                    'gray_G100_G5s_nd16': 'SuperLU could not store the factors (7.2 million unknowns)'}

# ---- STAGE 2 (version 3, fixed 28 November 2026 before any stage-2 run)
CASES2 = {}
for _s in ('A100', 'C100'):                                   # silicon arrays, two meshes, 16 directions
    for _lev in ('G4s', 'G5s'):
        CASES2[f'Si_{_s}_{_lev}_nd16'] = dict(geom=_s, level=_lev, model='log8', nd=16)
for _s in ('ref1', 'N2', 'N4'):                               # silicon, pores in series
    CASES2[f'Si_{_s}_G5s_nd16'] = dict(geom=_s, level='G5s', model='log8', nd=16)
for _s in ('A100', 'C100'):                                   # silicon angular check (coarse mesh)
    for _nd in (16, 32):
        CASES2[f'Si_{_s}_G1s_nd{_nd}'] = dict(geom=_s, level='G1s', model='log8', nd=_nd)
CASES2['T4_v3'] = dict(CASES['T4'])                           # rule V3: stage-1 T4 re-run
CASES2['gray_ref1_G5s_nd16'] = dict(geom='ref1', level='G5s', model='gray', nd=16)
for _s in ('A100', 'C100'):                                   # gray on the coarse levels (same check)
    for _lev in ('G1s', 'G2s'):
        for _nd in (16, 32):
            CASES2[f'gray_{_s}_{_lev}_nd{_nd}'] = dict(geom=_s, level=_lev, model='gray', nd=_nd)
CASES2['gray_A100_G4s_nd16_v3'] = dict(CASES['gray_A100_G4s_nd16'])   # rule V3: stage-1 gray re-run
V3_PAIRS = {'T4_v3': 'T4', 'gray_A100_G4s_nd16_v3': 'gray_A100_G4s_nd16'}
# start order of the silicon cases (first fit in this order under the memory budget): the two largest
# (G5s) cannot run together, so the order pairs each with what fits beside it and keeps the rest for
# the end; the gray cases (minutes) all run first, and their measured peaks set the silicon estimates
ORDER2 = ['Si_A100_G5s_nd16', 'Si_C100_G5s_nd16', 'Si_C100_G4s_nd16', 'Si_A100_G4s_nd16', 'Si_N4_G5s_nd16',
          'Si_A100_G1s_nd32', 'Si_C100_G1s_nd32', 'Si_N2_G5s_nd16', 'Si_ref1_G5s_nd16', 'Si_A100_G1s_nd16',
          'Si_C100_G1s_nd16', 'T4_v3']
assert sorted(ORDER2) == sorted(n for n, c in CASES2.items() if c['model'] == 'log8')
ALL_CASES = {**CASES, **CASES2}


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
               'gray_F100_G5s_nd16', 'gray_N4_G5s_nd32',
               'Si_A100_G5s_nd16', 'Si_C100_G5s_nd16', 'Si_N4_G5s_nd16'}       # version 3: silicon fields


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
    fs.SchurSolver._solve_once = _solve_once_v3                     # version 3 (see below)


# -----------------------------------------------------------------------------------------------------
# VERSION 3: GMRES on the temperature (Schur) system with a cap on restart cycles.
# Found on 28 Nov (Claude, local, silicon basic array on G1s, 16 directions): in one adjoint solve the
# right-hand side of the Schur system was tiny (norm 1.3e-5), so the relative tolerance 1e-13 asked for an
# absolute residual of 1.3e-18, below what double precision can reach for this operator. SciPy's GMRES
# then stagnates (its inner estimate was 6e-25, the true residual stayed above the target) and runs to its
# limit of 50 x 200 iterations, then p6_fastsolve stops the case. Version 3 runs the SAME GMRES (same
# tolerance, same restart length) for at most GMRES_CYCLES restart cycles and does not stop there: the
# decisive test is unchanged and done afterwards by SchurSolver.solve on the FULL system (relative residual
# <= 1e-12, else one step of iterative refinement; above 1e-10 the case stops). Every solve of stage 1
# converged within one cycle (at most 200 iterations), so for them nothing changes (rule V3: identical).
# The number of capped solves is written to each result (schur_capped).
# -----------------------------------------------------------------------------------------------------
GMRES_CYCLES = 3
_CAPPED = {'n': 0}


def _solve_once_v3(self, b, trans):
    """p6_fastsolve.SchurSolver._solve_once with the GMRES cap (otherwise line by line the same)."""
    N = self.N
    f = b[:N][self.p]
    h = b[N:]
    S = self._schur_op(trans)
    if trans == 'N':
        y = self._j11(f, 'N')
        rhs = h - self.J21 @ y
    else:
        y = self._j11(f, 'T')
        rhs = h - self.J12.T @ y
    if np.linalg.norm(rhs) == 0.0:
        t = np.zeros(self.nc)
    else:
        t, info = fs._spla.gmres(S, rhs, atol=0.0, restart=200, maxiter=GMRES_CYCLES, **{fs._GMRES_TOL: fs.GMRES_RTOL})
        if info < 0:
            raise RuntimeError(f'GMRES failed (info = {info})')
        if info > 0:                         # not converged within the cap: the full-system test decides
            _CAPPED['n'] += 1
    if trans == 'N':
        a = y - self._j11(self.J12 @ t, 'N')
    else:
        a = y - self._j11(self.J21.T @ t, 'T')
    x = np.empty(N + self.nc)
    x[self.p] = a
    x[N:] = t
    return x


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
                contact_part=float(_CAP['contact_part']),                         # version 3: recorded too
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


def measured_peak(geom, level, model, nd):
    """Peak memory (GB) of an already computed case with these settings (stage 1 or 2), or None.
    The version-3 re-runs (*_v3) are not used as references."""
    for n, c in ALL_CASES.items():
        if n.endswith('_v3') or (c['geom'], c['level'], c['model'], c['nd']) != (geom, level, model, nd):
            continue
        p = WORK / f'{n}.json'
        if p.exists():
            return float(json.loads(p.read_text())['peak_gb'])
    return None


GRAY_BASE_GB = 0.14        # memory of a gray process without its LU (fitted below)
SI_FLOOR_GB_PER_M = 1.4    # silicon: at least 1.4 GB per million unknowns (cells x 37 groups x directions)


def estimate_gb(name):
    """Memory estimate (GB) of one case, used only to decide how many cases run at once.
    Version 3, from MEASURED peaks:
      - the same settings already computed (a re-run): 1.10 x its measured peak;
      - silicon with the gray counterpart computed: 1 + 37 x (gray peak - 0.14 GB), because the fast
        solver stores one sparse LU per phonon group, all groups with the same sparsity. 0.14 GB is the
        gray process without its LU, fitted on Si_A100_G1s_nd16 (Claude, local, 28 Nov: 3.56 GB measured,
        gray counterpart 0.21 GB); on the square cell the rule is conservative (T5: 15.9 GB estimated,
        11.4 GB measured). At least 1.4 GB per million unknowns (the same local case: 1.29);
      - otherwise the version-2 rule below (conservative).
    run_cases multiplies the silicon estimates by a factor that only grows: the largest measured /
    estimated ratio of the finished silicon strip cases on G4s and G5s (if a case needed more than its
    estimate, every later one is assumed to need proportionally more). A case killed for memory is
    retried alone with the whole budget."""
    c = ALL_CASES[name]
    same = measured_peak(c['geom'], c['level'], c['model'], c['nd'])
    if same is not None:
        return 1.10 * same
    if c['model'] == 'log8':
        gp = measured_peak(c['geom'], c['level'], 'gray', c['nd'])
        if gp is not None:
            cells = 9875 if c['geom'] == 'production' else geom_mesh(c['geom'], c['level'])[2]['triangles']
            floor = SI_FLOOR_GB_PER_M * cells * 37 * c['nd'] / 1e6
            return max(floor, 1.0 + 37 * max(gp - GRAY_BASE_GB, 0.0))
    return estimate_gb_v2(name)


def calibrates(name):
    """The silicon cases whose measured peak updates the factor of the later estimates: strip cells
    (H = 100 nm, Lx >= 200 nm) on the G4s and G5s meshes, the family of the largest cases."""
    c = ALL_CASES[name]
    return (c['model'] == 'log8' and c['level'] in ('G4s', 'G5s') and c['geom'] in GEOMS
            and GEOMS[c['geom']][0] >= 200.0 and not name.endswith('_v3'))


def estimate_gb_v2(name):
    """Conservative estimate from the measurements of 27 Nov: about 0.125e-6 GB per unknown per
    direction on 100 nm wide strips (gray A100 G5s: 0.9 / 2.5 GB with 8 / 16 directions; gray N4 G5s
    32 directions: 5.1 GB), proportional to the cell width; the square production cell is cheaper
    (log8 G5c, 32 directions: 11.2 GB). A case killed for memory is retried alone (cmd_run)."""
    c = ALL_CASES[name]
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
    c = ALL_CASES[name]
    t0 = time.monotonic()
    # VERSION 3 FIX: the material FIRST (make_gray may re-apply the p6_groups patches, which restore the
    # default of 8 directions), THEN the number of directions, then nothing else that patches
    mat = MATERIAL if c['model'] == 'log8' else make_gray()
    install_nd(c['nd'])
    if c['geom'] == 'production':
        nodes, tri = tm.get_mesh('G5c')
        Lx, H, info = 100.0, 100.0, dict(mesh='production G5c (tm.get_mesh)')
    else:
        Lx, H, _ = GEOMS[c['geom']]
        nodes, tri, info = geom_mesh(c['geom'], c['level'])
    st.install(H / Lx)
    _CAP.clear()
    _CAPPED['n'] = 0
    try:
        res = g.solve_case(nodes, tri, Lx, str(mat))
    finally:
        st.uninstall()
    # VERSION 3 GUARD: the discretisation that was solved must have the planned number of directions
    nd_used = int(_CAP['disc'].D) if 'disc' in _CAP else -1
    if nd_used != int(c['nd']):
        raise RuntimeError(f'{name}: the solver used {nd_used} directions instead of {c["nd"]} (result NOT written)')
    res = {k: v for k, v in res.items() if k not in ('lam_nm', 'kappa_share', 'C_share')}
    res['nd_used'] = nd_used
    res['schur_capped'] = int(_CAPPED['n'])          # solves whose GMRES reached the cap (version 3)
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
    print('\nV   version-3 fix: the number of directions survives the material step')
    # what version 2 did when the gray material had to be made inside a case: directions, then the
    # p6_groups patches again (inside make_gray) -> the generic initialiser with its default of 8
    install_nd(16)
    g.apply_patches()
    v2_lost = pa.Discretisation.__init__ is not _disc_init_nd
    # what version 3 does: the material first, then the directions
    make_gray()
    install_nd(16)
    v3_kept = pa.Discretisation.__init__ is _disc_init_nd and _ND['value'] == 16
    good &= v2_lost and v3_kept
    print(f'    {ok(v2_lost and v3_kept)}  version-2 order loses the setting: {v2_lost}; version-3 order keeps 16 '
          f'directions: {v3_kept}; every case also stops if nd_used != nd')
    print('\nS   stage-1 results needed by the stage-2 summary (they stay in work/arrange)')
    need = list(V3_PAIRS.values()) + [f'gray_{s}_{lev}_nd{nd}' for s in ('A100', 'C100') for lev in ('G4s', 'G5s')
                                      for nd in (16, 32)] + ['gray_N2_G5s_nd16', 'gray_N4_G5s_nd16']
    miss = [n for n in need if not (WORK / f'{n}.json').exists()]
    good &= not miss
    print(f'    {ok(not miss)}  {len(need) - len(miss)}/{len(need)} present' + (f'; missing: {", ".join(miss)}' if miss else ''))
    print('\nC   meshes (check_strip_mesh) and memory estimates')
    seen = set()
    for name, c in ALL_CASES.items():
        if c['geom'] == 'production' or (c['geom'], c['level']) in seen:
            continue
        seen.add((c['geom'], c['level']))
        nodes, tri, info = geom_mesh(c['geom'], c['level'])
        k = info['check']
        print(f'    {ok(info["accepted"])}  {c["geom"]:6s} {c["level"]}: {len(tri):7d} triangles  area {k["solid_area_error_percent"]:.4f} %  '
              f'wall {k["wall_radial_error_nm"]:.3f} nm  seam {k["seam_bottom"]:.4f}/{k["seam_top"]:.4f}')
        good &= info['accepted']
    todo2 = [n for n in CASES2 if not (WORK / f'{n}.json').exists()]
    big = sorted(((estimate_gb(n), n) for n in todo2), reverse=True)[:8]
    print('    largest stage-2 cases still to run (estimated GB, before the gray cases of stage 2): '
          + ', '.join(f'{n} {gb:.0f}' for gb, n in big))
    print(f'    stage 1: {len(CASES)} cases ({len(EXPECTED_MISSING)} not computed by decision); '
          f'stage 2: {len(CASES2)} cases, {len(todo2)} still to run')
    print('\n' + ('CHECK ALL PASSED' if good else 'CHECK FAILED'))
    return 0 if good else 1


def run_cases(names, mem_gb, procs, threads, order=None, label='run'):
    """Run the given cases, each in its own process ('one'), as many at a time as the memory budget
    allows. order=None: largest estimate first (stage 1); otherwise first fit in the given order
    (stage 2). Finished cases are skipped. Returns the list of failed cases."""
    names = [n for n in names if not (WORK / f'{n}.json').exists()]
    make_gray()
    base = {n: estimate_gb(n) for n in names}           # estimates before the measured factor
    est = dict(base)                                     # the value booked while a case runs
    factor = 1.0                                         # silicon: largest measured / estimated so far
    too_big = [n for n in names if est[n] > mem_gb]
    if too_big:
        print('NOT STARTED (estimated memory above the budget): ' + ', '.join(f'{n} {est[n]:.0f} GB' for n in too_big))
        names = [n for n in names if n not in too_big]
    if order is None:
        todo = sorted(names, key=lambda n: est[n], reverse=True)    # largest first
    else:
        todo = [n for n in order if n in names] + [n for n in names if n not in order]
    running = {}
    log = WORK / 'logs'
    log.mkdir(parents=True, exist_ok=True)
    failed, alone = list(too_big), set()
    print(f'p6_arrange {label}: {len(todo)} cases, memory budget {mem_gb:.0f} GB, at most {procs} processes', flush=True)
    if order is not None and todo:
        print('    start order and estimated memory (GB): ' + ', '.join(f'{n} {est[n]:.1f}' for n in todo), flush=True)
    while todo or running:
        used = sum(est[n] for n in running)
        for n in list(todo):
            if n in alone and running:                       # a retry after a memory kill runs alone
                continue
            if running and any(m in alone for m in running):
                break
            if n not in alone:
                est[n] = base[n] * (factor if ALL_CASES[n]['model'] == 'log8' else 1.0)
            if len(running) < procs and used + est[n] <= mem_gb:
                env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads),
                           MKL_NUM_THREADS=str(threads))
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
                    print(f'  done {n} after {(time.monotonic() - t) / 60:.1f} min  {time.strftime("%H:%M:%S")}', flush=True)
                    if ALL_CASES[n]['model'] == 'log8' and (WORK / f'{n}.json').exists():
                        peak = float(json.loads((WORK / f'{n}.json').read_text())['peak_gb'])
                        ratio = peak / base[n]
                        note = ''
                        if calibrates(n) and ratio > factor:
                            factor = ratio
                            note = f' -> later silicon estimates x {factor:.3f}'
                        print(f'      memory {peak:.1f} GB measured / {base[n]:.1f} GB estimated = {ratio:.3f}{note}', flush=True)
                elif p.returncode in (-9, 137) and n not in alone:
                    alone.add(n)                              # killed (memory): retry alone, full budget
                    est[n] = mem_gb
                    todo.append(n)
                    print(f'  KILLED {n} (memory?) -> retried alone at the end', flush=True)
                else:
                    failed.append(n)
                    print(f'  FAILED {n} (exit {p.returncode}, see work/arrange/logs/{n}.txt)', flush=True)
                del running[n]
    return failed


def stage2_groups():
    """Stage-2 cases in the order they are run: every gray case first (minutes; their measured peaks
    then set the memory estimates of the silicon cases), then the silicon cases in ORDER2."""
    gray2 = [n for n, c in CASES2.items() if c['model'] == 'gray']
    return gray2, list(ORDER2)


def cmd_run(args):
    if args.stage == 1:
        groups = [([n for n in CASES if n not in EXPECTED_MISSING], None, 'run (stage 1)')]
    else:
        gray2, si2 = stage2_groups()
        groups = [(gray2, None, 'run (stage 2, gray cases)'), (si2, ORDER2, 'run (stage 2, silicon cases)')]
    if args.only:
        keep = args.only.split(',')
        bad = [k for k in keep if k not in ALL_CASES]
        if bad:
            raise SystemExit(f'unknown case(s) {bad}')
        groups = [([n for n in names if n in keep], order, label) for names, order, label in groups]
    failed = []
    for names, order, label in groups:
        failed += run_cases(names, args.mem_gb, args.procs, args.threads, order, label)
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


# =====================================================================================================
# STAGE 2 (version 3): summary, plan, and the one-command run
# =====================================================================================================
def q16_32(r16, r32):
    """Angular difference q = R(16)/R(32) - 1, in percent."""
    return 100.0 * (r16['R'] / r32['R'] - 1.0)


def cmd_summary2(args):
    """Stage-2 rules V3, NDV, C2, E2 and the reported quantities I2, I3, A2 (header of this file)."""
    res = {n: json.loads((WORK / f'{n}.json').read_text()) for n in ALL_CASES if (WORK / f'{n}.json').exists()}
    s2 = {n: res[n] for n in CASES2 if n in res}
    print('\n' + '=' * 100 + f'\nSUMMARY p6_arrange version {VERSION} (stage 2: silicon arrays)\n' + '=' * 100)
    rules, out = {}, dict(version=VERSION, stage=2)

    # ---- V3: the version-3 code path reproduces stage 1
    for new, old in V3_PAIRS.items():
        if new in res and old in res:
            d = max(abs(res[new][k] / res[old][k] - 1.0) for k in ('R', 'kF', 'kR'))
            rules[f'V3_{old}'] = d <= 1e-12
            print(f'V3  {ok(rules[f"V3_{old}"])}  {new} = {old} of stage 1: largest relative difference of R, kF, kR {d:.1e}')
        else:
            rules[f'V3_{old}'] = False
            print(f'V3  FAIL  {new} or {old} missing')
    # ---- NDV: the solver used the planned number of directions
    bad = [n for n, r in s2.items() if r.get('nd_used') != r['nd']]
    rules['NDV'] = not bad
    print(f'NDV {ok(rules["NDV"])}  nd_used = nd for {len(s2) - len(bad)}/{len(s2)} stage-2 results'
          + (f'; WRONG: {", ".join(bad)}' if bad else ''))
    # ---- C2: complete and converged
    conv = all(r['converged'] and r.get('schur', {}).get('worst_residual', 1.0) <= 1e-10 for r in s2.values())
    worst = max((r.get('schur', {}).get('worst_residual', 1.0) for r in s2.values()), default=float('nan'))
    rules['C2'] = conv and len(s2) == len(CASES2)
    print(f'C2  {ok(rules["C2"])}  {len(s2)}/{len(CASES2)} stage-2 cases present; all converged with residual <= 1e-10: '
          f'{conv} (largest {worst:.1e})')
    capped = {n: r.get('schur_capped', 0) for n, r in s2.items() if r.get('schur_capped', 0)}
    print(f'    GMRES solves that reached the cap of {GMRES_CYCLES} cycles (then decided by the full-system test): '
          + (', '.join(f'{n} {k}' for n, k in capped.items()) if capped else 'none'))

    # ---- silicon arrays: E2 and I2
    print('\nSILICON ARRAYS (log8, 16 directions); R = 100 (kF - kR)/max(kF, kR) %; their convention kF/kR - 1 in brackets')
    print('    struct   G4s        G5s        G5s/G4s-1   E2    quoted (h->0 or G5s)       kappa_F  kappa_R  W/mK')
    rows, quoted = [], {}
    for s in ('A100', 'C100'):
        a, b = res.get(f'Si_{s}_G4s_nd16'), res.get(f'Si_{s}_G5s_nd16')
        if not (a and b):
            rules[f'E2_{s}'] = False
            print(f'    {s}: incomplete')
            continue
        e = b['R'] / a['R'] - 1.0
        rules[f'E2_{s}'] = abs(e) <= 0.05
        pick = (lambda key: h0_pair(a, b, key)) if rules[f'E2_{s}'] else (lambda key: b[key])
        q = dict(R=pick('R'), Rc=pick('R_chakraborty_convention'), kF=pick('kappa_eff_F'), kR=pick('kappa_eff_R'),
                 how='h->0' if rules[f'E2_{s}'] else 'G5s')
        quoted[s] = q
        print(f'    {s:6s}  {a["R"]:+.5f}  {b["R"]:+.5f}  {100 * e:+8.3f} %  {ok(rules[f"E2_{s}"])}  {q["how"]:5s} {q["R"]:+.5f} '
              f'({q["Rc"]:+.5f})  {q["kF"]:8.3f} {q["kR"]:8.3f}')
    # single pore at the same settings (G5s, 16 directions)
    one_si, one_g = res.get('Si_ref1_G5s_nd16'), res.get('gray_ref1_G5s_nd16')
    one_ratio = one_si['R'] / one_g['R'] if (one_si and one_g) else float('nan')
    print(f'\nI2  R_Si / R_gray (16 directions; gray: stage-1 G4s + G5s, same rule for h -> 0 or G5s)')
    print(f'    single pore (G5s): R_Si {one_si["R"]:+.5f} %, R_gray {one_g["R"]:+.5f} %, ratio {one_ratio:.4f}'
          if (one_si and one_g) else '    single pore: incomplete')
    for s, q in quoted.items():
        ga, gb = res.get(f'gray_{s}_G4s_nd16'), res.get(f'gray_{s}_G5s_nd16')
        if not (ga and gb):
            print(f'    {s}: gray stage-1 results missing')
            continue
        rg = h0_pair(ga, gb, 'R') if q['how'] == 'h->0' else gb['R']
        ratio = q['R'] / rg
        rel = ratio / one_ratio - 1.0
        verdict = ('same spectral effect as one pore' if abs(rel) <= 0.25
                   else 'the arrangement changes the spectral effect')
        print(f'    {s}: R_Si {q["R"]:+.5f} %, R_gray {rg:+.5f} %, ratio {ratio:.4f} '
              f'({100 * rel:+.1f} % against the single pore) -> {verdict}')
        rows.append(dict(structure=s, model='log8', nd=16, quoted=q['how'],
                         R_Si_G4s=res[f'Si_{s}_G4s_nd16']['R'], R_Si_G5s=res[f'Si_{s}_G5s_nd16']['R'],
                         R_Si=q['R'], R_Si_chakraborty=q['Rc'], kappa_F=q['kF'], kappa_R=q['kR'],
                         R_gray_nd16=rg, ratio_Si_gray=ratio, ratio_single_pore=one_ratio, I2=verdict))

    # ---- I3: silicon series
    print('\nI3  pores in series, G5s, 16 directions: R(N)/R(1)  (1/N: 0.5, 0.25)')
    series = {}
    for model, pref, src in (('silicon', 'Si', 'stage 2'), ('gray', 'gray', 'stage 1 + 2')):
        r1, r2, r4 = (res.get(f'{pref}_{k}_G5s_nd16') for k in ('ref1', 'N2', 'N4'))
        if r1 and r2 and r4:
            series[model] = dict(R1=r1['R'], R2_over_R1=r2['R'] / r1['R'], R4_over_R1=r4['R'] / r1['R'])
            print(f'    {model:7s}: R(1) = {r1["R"]:+.5f} %  R(2)/R(1) = {r2["R"] / r1["R"]:.4f}  '
                  f'R(4)/R(1) = {r4["R"] / r1["R"]:.4f}   ({src})')
        else:
            print(f'    {model}: incomplete')

    # ---- A2: angular check of silicon on the coarse mesh, scaled by gray
    print('\nA2  angular check: q = R(16)/R(32) - 1 (%)')
    print('    gray trend with the mesh (G1s, G2s: stage 2; G4s, G5s: stage 1):')
    angular = {}
    for s in ('A100', 'C100'):
        trend = {lev: q16_32(res[f'gray_{s}_{lev}_nd16'], res[f'gray_{s}_{lev}_nd32'])
                 for lev in ('G1s', 'G2s', 'G4s', 'G5s')
                 if f'gray_{s}_{lev}_nd16' in res and f'gray_{s}_{lev}_nd32' in res}
        print(f'      {s}: ' + '   '.join(f'{lev} {v:+.2f}' for lev, v in trend.items()))
        si16, si32 = res.get(f'Si_{s}_G1s_nd16'), res.get(f'Si_{s}_G1s_nd32')
        g_need = [f'gray_{s}_{lev}_nd{nd}' for lev in ('G4s', 'G5s') for nd in (16, 32)]
        if si16 and si32 and 'G1s' in trend and all(k in res for k in g_need):
            q_si = q16_32(si16, si32)
            s_ratio = q_si / trend['G1s']
            g16 = h0_pair(res[f'gray_{s}_G4s_nd16'], res[f'gray_{s}_G5s_nd16'], 'R')
            g32 = h0_pair(res[f'gray_{s}_G4s_nd32'], res[f'gray_{s}_G5s_nd32'], 'R')
            q_gray_h0 = 100.0 * (g16 / g32 - 1.0)
            est = (quoted[s]['R'] / (1.0 + s_ratio * q_gray_h0 / 100.0)) if s in quoted else float('nan')
            angular[s] = dict(q_Si_G1s=q_si, q_gray_G1s=trend['G1s'], s=s_ratio, q_gray_h0=q_gray_h0,
                              q_Si_estimated=s_ratio * q_gray_h0, R_Si_32_estimated=est, gray_trend=trend)
            print(f'      {s}: silicon on G1s q = {q_si:+.2f} %, gray on G1s {trend["G1s"]:+.2f} % -> s = {s_ratio:.3f}; '
                  f'gray at h -> 0 q = {q_gray_h0:+.2f} % -> silicon estimate q = {s_ratio * q_gray_h0:+.2f} %, '
                  f'R_Si(32 directions) about {est:+.5f} %')
        else:
            print(f'      {s}: silicon angular pair incomplete')

    # ---- fields (as F5 of the figures): the density integrates to the second-order R
    print('\nFIELDS (silicon): rectification density + contact part = second-order R (as F5 of the figures)')
    for n in sorted(FIELD_CASES & set(s2)):
        r = s2[n]
        f = r.get('field_file', {})
        if f:
            tot = f['density_sum'] + f.get('contact_part', 0.0)
            print(f'    {n}: density + contact {tot:+.6f} % vs R_2nd {r["R_2nd"]:+.6f} % ({abs(tot / r["R_2nd"] - 1):.1e}); '
                  f'R_2nd/R - 1 = {100 * (r["R_2nd"] / r["R"] - 1):+.2f} %; '
                  f'T_F {f["T_F_range"][0]:.2f}-{f["T_F_range"][1]:.2f} K')

    print('\nCOST (stage 2)')
    for n, r in sorted(s2.items(), key=lambda kv: -kv[1]['seconds']):
        print(f'    {n:24s} cells {r["cells"]:7d}  N_d {r["nd"]:2d}  {r["seconds"] / 3600:6.2f} h  {r["peak_gb"]:6.1f} GB  '
              f'estimate {estimate_gb_logged(n):6.1f} GB  matvecs {r.get("schur", {}).get("matvecs")}')
    verdict = all(rules.values())
    print('\n' + ('STAGE 2: ALL RULES PASSED' if verdict else 'STAGE 2 RULES: see FAIL lines'))
    out.update(rules=rules, rows=rows, single_pore=dict(R_Si=one_si['R'] if one_si else None,
                                                         R_gray=one_g['R'] if one_g else None, ratio=one_ratio),
               series=series, angular=angular)
    (BASE / 'arrange_stage2_summary.json').write_text(json.dumps(out, indent=1))
    if rows:
        with open(BASE / 'table_arrange_stage2.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return 0 if verdict else 1


def estimate_gb_logged(name):
    """The estimate written in the run log when the case started (for the cost table), else now."""
    log = BASE / 'logs' / 'arrange_stage2_run.txt'
    if log.exists():
        for line in log.read_text().splitlines():
            if line.strip().startswith(f'start {name} (estimated '):
                return float(line.split('(estimated ')[1].split(' GB')[0])
    return float('nan')


def cmd_plan(args):
    """Stage-2 cases, memory estimates (with what is measured so far) and the start order; no solving."""
    gray2, si2 = stage2_groups()
    print(f'p6_arrange version {VERSION}, stage 2: {len(CASES2)} cases '
          f'({len(gray2)} gray first, then {len(si2)} silicon in this order)')
    for n in gray2 + si2:
        c = ALL_CASES[n]
        done = (WORK / f'{n}.json').exists()
        print(f'    {n:24s} {c["model"]:4s} {c["geom"]:5s} {c["level"]} N_d {c["nd"]:2d}  estimate {estimate_gb(n):6.1f} GB'
              + ('  (done)' if done else ''))
    return 0


class _Tee:
    """Writes to several streams at once (the stage-2 log file and stage2.out)."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, s):
        for x in self.streams:
            x.write(s)
            x.flush()

    def flush(self):
        for x in self.streams:
            x.flush()


def cmd_stage2(args):
    """Everything of stage 2 on the instance, in one process (it replaces the bash script of stage 1):
    0 inputs, 1 check, 2 gray then silicon cases, 3 summary2, 4 results zip, 5 switch off (--shutdown)."""
    logs = BASE / 'logs'
    logs.mkdir(exist_ok=True)
    # only ONE stage-2 run at a time (two would double the memory of the largest cases): a lock with the pid
    lock = logs / 'stage2.pid'
    if lock.exists():
        other = -1
        try:
            other = int(lock.read_text().split()[0])
            cmdline = Path(f'/proc/{other}/cmdline').read_bytes().decode(errors='replace')
        except (ValueError, IndexError, OSError):
            cmdline = ''                                         # no such process: a stale lock
        if other != os.getpid() and 'p6_arrange.py' in cmdline and 'stage2' in cmdline:
            print(f'p6_arrange stage2 is ALREADY RUNNING (process {other}); nothing started. '
                  f'Look at it with: tail -8 stage2.out', flush=True)
            return 1
    lock.write_text(f'{os.getpid()}\n')
    cpus = os.cpu_count() or 2
    mem = int(open('/proc/meminfo').read().split('MemTotal:')[1].split()[0]) / 1e6 if os.path.exists('/proc/meminfo') else 8.0

    def switch_off():
        if args.shutdown:
            print('switching the instance off in 2 minutes (stop, not terminate: the disk and the results stay)', flush=True)
            subprocess.run(['sudo', 'shutdown', '-h', '+2'])

    def stop(why):
        lock.unlink(missing_ok=True)
        print(f'\nSTOPPED: {why}\nSend stage2.out (and the log named above) to Claude.', flush=True)
        part = BASE.parent / 'p6_arrange_stage2_partial.zip'
        write_zip(part, partial=True)
        print(f'partial results: {part}', flush=True)
        switch_off()
        return 1

    import scipy
    import gmsh
    print(f'host {os.uname().nodename}  start {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}  cpus {cpus}  '
          f'memory {mem:.0f} GB', flush=True)
    print(f'python {sys.version.split()[0]} | numpy {np.__version__} | scipy {scipy.__version__} | gmsh {gmsh.__version__}')
    print('\n===== 0. inputs =====')
    for f in ('p6_arrange.py', 'p6_strip.py', 'p6_chak.py', 'p6_groups.py', 'p6_fastsolve.py'):
        print(f'    {md5_12(BASE / f)}  {f}' if (BASE / f).exists() else f'    missing {f}')
    if not all((BASE / f).exists() for f in ('p6_strip.py', 'p6_chak.py', 'p6_groups.py', 'p6_fastsolve.py')):
        return stop('a script is missing (are you in ~/p6_tempmap, after unzipping p6_arrange_v3.zip?)')
    budget = args.mem_gb if args.mem_gb else mem - 6.0
    procs = args.procs if args.procs else max(1, cpus // 2)
    if budget < 100 and not args.mem_gb:
        return stop(f'this machine has {mem:.0f} GB of memory; the largest silicon case needs about 90 GB '
                    f'(use the r7i.4xlarge instance of stage 1)')

    print('\n===== 1. check =====', flush=True)
    chk = subprocess.run([sys.executable, '-u', str(BASE / 'p6_arrange.py'), 'check'], capture_output=True, text=True)
    (logs / 'arrange_stage2_check.txt').write_text(chk.stdout + chk.stderr)
    for line in (chk.stdout + chk.stderr).splitlines():
        if ('PASS' in line or 'FAIL' in line or 'Traceback' in line or 'Error' in line) and 'CHECK ALL' not in line:
            print(line)
    if 'CHECK ALL PASSED' not in chk.stdout:
        return stop('p6_arrange check failed (logs/arrange_stage2_check.txt)')
    print('    CHECK ALL PASSED', flush=True)

    print(f'\n===== 2. run (memory budget {budget:.0f} GB, at most {procs} processes) =====', flush=True)
    with open(logs / 'arrange_stage2_run.txt', 'a') as fh, contextlib.redirect_stdout(_Tee(sys.__stdout__, fh)):
        rargs = argparse.Namespace(stage=2, mem_gb=budget, procs=procs, threads=2, only=args.only)
        code = cmd_run(rargs)
    if code != 0:
        return stop('some cases failed (see the FAILED lines and work/arrange/logs/<case>.txt). '
                    'Start the same command again to retry only those')

    print('\n===== 3. summary =====', flush=True)
    sm = subprocess.run([sys.executable, '-u', str(BASE / 'p6_arrange.py'), 'summary2'], capture_output=True, text=True)
    (logs / 'arrange_stage2_summary.txt').write_text(sm.stdout + sm.stderr)
    print(sm.stdout + sm.stderr, flush=True)
    if 'Traceback' in sm.stdout + sm.stderr:
        return stop('the summary failed (logs/arrange_stage2_summary.txt)')

    print('\n===== 4. results =====', flush=True)
    path = BASE.parent / 'p6_arrange_stage2_results.zip'
    write_zip(path)
    print(f'    {path}  {path.stat().st_size / 1e6:.1f} MB  md5 {md5_12(path)}')
    print(f'P6 ARRANGE STAGE 2 COMPLETE  end {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}', flush=True)
    lock.unlink(missing_ok=True)
    switch_off()
    return 0


def write_zip(path, partial=False):
    """The stage-2 results: every stage-2 json, its log, the silicon fields, the summary files, the logs
    of this run and stage2.out (if it is in this folder)."""
    files = [WORK / f'{n}.json' for n in CASES2] + [WORK / 'logs' / f'{n}.txt' for n in CASES2]
    files += sorted((WORK / 'fields').glob('Si_*.npz')) + [BASE / 'arrange_stage2_summary.json',
                                                            BASE / 'table_arrange_stage2.csv', BASE / 'stage2.out']
    files += sorted((BASE / 'logs').glob('arrange_stage2_*'))
    if path.exists():
        path.unlink()
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as z:
        for f in files:
            if f.exists():
                z.write(f, str(f.relative_to(BASE)))
    return path


def main():
    ap = argparse.ArgumentParser(description=f'Paper 6: pore arrangements (version {VERSION}).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('check')
    p = sub.add_parser('run')
    p.add_argument('--stage', type=int, choices=(1, 2), default=2)
    p.add_argument('--mem-gb', type=float, default=110.0)
    p.add_argument('--procs', type=int, default=4)
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--only', default='', help='comma-separated subset of the cases')
    o = sub.add_parser('one')
    o.add_argument('--case', required=True, choices=list(ALL_CASES))
    sub.add_parser('summary')
    sub.add_parser('summary2')
    sub.add_parser('plan')
    s = sub.add_parser('stage2')
    s.add_argument('--shutdown', action='store_true', help='switch the instance off at the end (stop, not terminate)')
    s.add_argument('--mem-gb', type=float, default=0.0, help='memory budget (default: total memory - 6 GB)')
    s.add_argument('--procs', type=int, default=0, help='processes at most (default: cores / 2)')
    s.add_argument('--only', default='', help='a subset of the stage-2 cases (tests)')
    a = ap.parse_args()
    return {'check': cmd_check, 'run': cmd_run, 'one': cmd_one, 'summary': cmd_summary, 'summary2': cmd_summary2,
            'plan': cmd_plan, 'stage2': cmd_stage2}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
