#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_meshfamily.py  --  Paper 6: extend the curved-pore G1-G4 mesh family by two levels
==================================================================================

WHAT THIS SCRIPT DOES
---------------------
The accepted Paper 6 meshes G1-G4 are ONE systematic family of direct Gmsh meshes of the
off-centre circular pore (x_c = 0.35 L, r = 0.18 L). Each level shrinks BOTH mesh sizes by
about sqrt(2):

    level   hwall    hfar    (distfar = 0.20 for all; hwall/hfar = 0.2 for all)
    G1      0.020    0.100      670 triangles
    G2      0.014    0.070    1,331
    G3      0.010    0.050    2,535
    G4      0.007    0.035    5,025

On this family the signed rectification R rises at every level and its increments do NOT
shrink (+0.00253, +0.00247, +0.00519 percentage points), so no extrapolation is possible
from G1-G4 alone. (The manuscript's 20,100-triangle "G5" is a different object: a 1-to-4
split of the G4 polygon, which never refines the circular wall.)

This script continues the SAME recipe by two levels:

    G5c     0.005    0.025    ~9,900 triangles     ("c" = curved, same family)
    G6c     0.0035   0.0175   ~20,000 triangles
    G7c     0.0025   0.0125   ~38,800 triangles    (only if the pre-registered rule asks)

and solves each new mesh with EXACTLY the frozen driver that produced the accepted G1-G4
results (Phase 38 `run_one`: explicit pseudo-time marching of the Phase 36 `step_scaled`
update, 15 % face-local FCT, CFL 0.65, 8 directions, groupwise diffuse wall, 310/290 K, and
the same five acceptance gates). Nothing in the physics or numerics is changed.

SUBCOMMANDS (run them in this order)
------------------------------------
  selftest          seconds. Checks frozen-source and input checksums, re-evaluates the
                    archived G1 and G4 accepted states with the frozen update (residual
                    < 1e-9 K, conductivities reproduced), tests the grid-convergence routine
                    on synthetic data, and - if Gmsh imports - regenerates G1 and G4 and
                    checks they are array-identical to the archived meshes.
  selftest --full   adds a COLD-START solve of the G1 forward/reverse pair with the frozen
                    driver (a few minutes) and checks it reproduces the archived G1 values.
                    This is the smallest end-to-end run of the whole chain.
  mesh              generates G5c and G6c (or the levels you name) with the frozen Phase 38
                    mesher and writes a manifest with content hashes. Needs Gmsh 4.13.1.
  run               solves one level / one bias, resumable; stops cleanly before --hours.
  summary           collects G1-G4 (archived) + new levels, applies the PRE-REGISTERED
                    convergence rule below, writes CSV/JSON and a 300-dpi figure.

PRE-REGISTERED DECISION RULE (fixed 8 November 2026, before any new level is solved)
-----------------------------------------------------------------------------------
Quantity: signed rectification R (%) of the left (x_c = 0.35) pore. Grid measure for level k:
h_k = sqrt(A_solid / N_k), with A_solid the meshed solid area and N_k the triangle count.

  S  (sign)         R > 0 on every accepted curved-family level.
  C  (convergence)  Three-grid procedure (Celik et al. procedure for discretisation
                    uncertainty; reference to be verified at the writing stage) applied to
                    the three finest accepted curved levels (fine = 1, medium = 2, coarse = 3):
                      eps21 = R2 - R1, eps32 = R3 - R2, s = sign(eps32/eps21),
                      apparent order p from  p = |ln|eps32/eps21| + q(p)| / ln r21,
                      q(p) = ln((r21^p - s)/(r32^p - s)).
                    PASS if  s > 0 (monotone)  AND  0.5 <= p <= 3.0.
                    On PASS report R_ext = (r21^p R1 - R2)/(r21^p - 1) and the fine-grid
                    GCI = 1.25 |R1 - R2| / (r21^p - 1) (absolute, in percentage points).
                    On FAIL report R on the finest level and the band [min, max] over the
                    three finest levels; NO extrapolation; next action = solve G7c.
The same procedure is applied to kappa_F and kappa_R and reported, but the decision is R's.
The nested fixed-polygon G5 (20,100 triangles) is compared with G6c (~20,000 curved
triangles) as a diagnostic only; it does not enter rule C.
Whatever the outcome, the manuscript reports what this rule prints.

FILES / FOLDERS (all relative to this script)
---------------------------------------------
  src/        frozen Paper 6 modules (byte-identical; checked by selftest)
  inputs/     phase16_compact.zip (four-group temperature-dependent material moments)
  archive/    accepted G1-G4 left-pore meshes + result JSONs, G1/G4 checkpoints for the
              self-test, nested-G5 result JSONs
  work/       created by this script: meshes/<level>/, calculations/<level>/, summary/
Nothing outside work/ is ever written.

Author of the script: prepared with Claude for O. Soubai, 8 Nov 2026. All numbers are to be
generated by running it.
"""

# ----------------------------------------------------------------------------------------
# Standard-library imports
# ----------------------------------------------------------------------------------------
import argparse          # command-line interface
import hashlib           # SHA-256 checksums for provenance
import json              # reading/writing result and manifest files
import math              # logarithms for the convergence analysis
import os                # environment / file replacement
import sys               # module search path, exit codes
import time              # wall-clock budget for the run command
from pathlib import Path # robust path handling on Linux and Windows

# ----------------------------------------------------------------------------------------
# Locations. Everything is resolved relative to this file so the package can be unzipped
# anywhere (MARWAN home, Windows PC, Colab) without editing paths.
# ----------------------------------------------------------------------------------------
BASE = Path(__file__).resolve().parent
SRC = BASE / 'src'
INPUTS = BASE / 'inputs'
ARCHIVE = BASE / 'archive'
WORK = BASE / 'work'
MATERIAL = INPUTS / 'phase16_compact.zip'

# The frozen modules import each other by bare module name, so src/ must be on sys.path.
sys.path.insert(0, str(SRC))

# ----------------------------------------------------------------------------------------
# Frozen provenance: SHA-256 of every source module and of the material input.
# These equal the hashes in the private repository's PRODUCTION_SOURCES_SHA256.json and
# SHA256SUMS.txt (Phase 38). If any differs, the self-test fails: do not run.
# ----------------------------------------------------------------------------------------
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

# Content hash (sha256 of nodes.tobytes() + triangles.tobytes()) of the ARCHIVED left-pore
# meshes. Content hashes are used instead of .npz file hashes because the .npz container
# bytes depend on the zlib build, while the arrays themselves are what the solver sees.
ARCHIVED_MESH_CONTENT_SHA256 = {
    'G1': '23c977ba9415e8c6c79339f0d3ea29508f93fcc69f618c8b0537b2ca45c478c1',
    'G2': 'd36a72827c57a382f5c87f1359564dd997898c5b22f4e35e18606e0cfc8bb74c',
    'G3': '694efc863a4cd9b926f3e8345cf0cc95e5d971fc241c4d368002bd6542d053c8',
    'G4': '57acd1ad396a53aadbda4bf067770ebcf4ac8d53a56ee494ce140f2fa897cd39',
}

# ----------------------------------------------------------------------------------------
# The mesh family. G1-G4 are the archived Phase 40 specifications (read from their
# manifests by the self-test); G5c-G7c continue the same sqrt(2) progression with the same
# hwall/hfar = 0.2 and the same distfar = 0.20.
# ----------------------------------------------------------------------------------------
DISTFAR = 0.20
LEVELS = {
    'G1':  dict(hwall=0.020,  hfar=0.100),
    'G2':  dict(hwall=0.014,  hfar=0.070),
    'G3':  dict(hwall=0.010,  hfar=0.050),
    'G4':  dict(hwall=0.007,  hfar=0.035),
    'G5c': dict(hwall=0.005,  hfar=0.025),
    'G6c': dict(hwall=0.0035, hfar=0.0175),
    'G7c': dict(hwall=0.0025, hfar=0.0125),
}
ARCHIVED_LEVELS = ('G1', 'G2', 'G3', 'G4')
NEW_LEVELS = ('G5c', 'G6c', 'G7c')

# Frozen run configuration (identical to the accepted G1-G4 campaign).
RUN_CONFIG = dict(scale=0.15, nd=8, cfl=0.65, chunk=250)
BIASES = {'forward': (310.0, 290.0), 'reverse': (290.0, 310.0)}
GEOM = 'left_direct'   # the asymmetric (x_c = 0.35 L) pore used for R

# Pre-registered thresholds of rule C.
P_MIN, P_MAX = 0.5, 3.0
GCI_SAFETY = 1.25


# ========================================================================================
# Small helpers
# ========================================================================================
def sha256_file(path):
    """SHA-256 of a file's bytes (hex string)."""
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def mesh_content_sha256(nodes, tri):
    """Content hash of a mesh: identical arrays -> identical hash, whatever the container."""
    import numpy as np
    nodes = np.ascontiguousarray(nodes, dtype=np.float64)
    tri = np.ascontiguousarray(tri, dtype=np.int64)
    return hashlib.sha256(nodes.tobytes() + tri.tobytes()).hexdigest()


def signed_R(kf, kr):
    """Signed rectification in percent, the manuscript's Eq. (1): 100 (kF - kR) / max."""
    return 100.0 * (kf - kr) / max(abs(kf), abs(kr))


def ok(flag):
    """Uniform PASS/FAIL label for printed checks."""
    return 'PASS' if flag else 'FAIL'


def load_frozen():
    """Import the frozen modules (only after the checksum test has passed)."""
    import Paper6_Phase38_Direct_Gmsh_Research as p38          # mesher + run_one driver
    import Paper6_Phase36_Angular_Stability as p36             # step_scaled (15 % FCT)
    import Paper6_Phase33_Temperature_Dependent_FCT as p33     # Material, current
    return p38, p36, p33


# ========================================================================================
# Grid-convergence routine (three-grid apparent order + Richardson + GCI)
# ========================================================================================
def three_grid(phi, h):
    """
    Three-grid apparent-order analysis.

    phi : (phi1, phi2, phi3) values on fine, medium, coarse grids
    h   : (h1, h2, h3) representative grid sizes, h1 < h2 < h3

    Returns a dict with the apparent order p, monotonicity sign s, the extrapolated value,
    the fine-grid GCI (absolute), and PASS/FAIL against the pre-registered window.
    The fixed-point iteration for p is the standard one for non-constant refinement ratios.
    """
    phi1, phi2, phi3 = phi
    h1, h2, h3 = h
    r21, r32 = h2 / h1, h3 / h2
    eps21, eps32 = phi2 - phi1, phi3 - phi2
    out = dict(r21=r21, r32=r32, eps21=eps21, eps32=eps32)
    # A zero increment makes the ratio undefined: report and fail (no extrapolation).
    if eps21 == 0.0 or eps32 == 0.0:
        out.update(s=0, p=None, phi_ext=None, gci_abs=None, passed=False,
                   reason='zero increment: ratio undefined')
        return out
    s = 1.0 if (eps32 / eps21) > 0 else -1.0
    out['s'] = int(s)
    if s < 0:
        out.update(p=None, phi_ext=None, gci_abs=None, passed=False,
                   reason='oscillatory (increments change sign)')
        return out
    # Fixed-point iteration p_{n+1} = (ln|eps32/eps21| + q(p_n)) / ln r21, WITHOUT the outer
    # absolute value of the textbook formula: with the absolute value, a sequence whose
    # increments GROW under refinement (monotone divergence, |eps21| > |eps32| for similar
    # ratios) would return a spurious positive order. Fix of 8 Nov 2026 (before any Rule C
    # evaluation): such a sequence now gives p <= 0 and is refused as 'monotone divergence'.
    p = 1.0
    converged = False
    for _ in range(500):
        q = math.log((r21 ** p - s) / (r32 ** p - s))
        p_new = (math.log(abs(eps32 / eps21)) + q) / math.log(r21)
        if abs(p_new - p) < 1e-12:
            p, converged = p_new, True
            break
        p = p_new
    out['convergence_ratio'] = eps21 / eps32          # < 1: converging, > 1: diverging
    if not converged or p <= 0:
        out.update(p=p if converged else None, phi_ext=None, gci_abs=None, passed=False,
                   reason='monotone divergence (increments grow under refinement: '
                          'not in the asymptotic range)')
        return out
    rp = r21 ** p
    phi_ext = (rp * phi1 - phi2) / (rp - 1.0)
    gci_abs = GCI_SAFETY * abs(phi1 - phi2) / (rp - 1.0)
    passed = bool(P_MIN <= p <= P_MAX)
    out.update(p=p, phi_ext=phi_ext, gci_abs=gci_abs, passed=passed,
               reason='monotone, p inside window' if passed else
               f'monotone but p = {p:.3f} outside [{P_MIN}, {P_MAX}]')
    return out


# ========================================================================================
# Numbering-independent mesh comparison (used by self-test T5)
# ========================================================================================
def compare_meshes(nodes, tri, nref, tref, tol=1e-12):
    """
    Decide whether two meshes are the same triangulation up to node and triangle numbering.
    Returns same_triangulation, the largest node-position difference after matching, and
    cell_map[c] = index of the reference triangle equal to triangle c of the new mesh.
    """
    import numpy as np
    out = dict(same_triangulation=False, max_node_shift=float('nan'), cell_map=None, reason='')
    if nodes.shape != nref.shape or tri.shape != tref.shape:
        out['reason'] = f'counts differ: {len(nodes)}/{len(nref)} nodes, {len(tri)}/{len(tref)} triangles'
        return out
    # Match nodes by sorting both coordinate lists (x, then y).
    a = np.lexsort((nodes[:, 1], nodes[:, 0]))
    b = np.lexsort((nref[:, 1], nref[:, 0]))
    shift = float(np.max(np.abs(nodes[a] - nref[b])))
    out['max_node_shift'] = shift
    if shift > tol:
        out['reason'] = f'node positions differ by up to {shift:.2e}'
        return out
    node_map = np.empty(len(nodes), dtype=np.int64)
    node_map[a] = b                                   # new node index -> reference node index
    # Express every triangle by its sorted reference-node triple and match the two sets.
    new_keys = np.sort(node_map[tri], axis=1)
    ref_keys = np.sort(tref, axis=1)
    index = {tuple(k): i for i, k in enumerate(ref_keys)}
    cell_map = np.array([index.get(tuple(k), -1) for k in new_keys], dtype=np.int64)
    if (cell_map < 0).any() or len(set(cell_map.tolist())) != len(cell_map):
        out['reason'] = f'{int((cell_map < 0).sum())} triangles have no counterpart (edge flips)'
        return out
    out.update(same_triangulation=True, cell_map=cell_map, reason='same up to numbering')
    return out


def solver_equivalence(p38, p36, p33, g, nodes, tri, cell_map):
    """
    Evaluate the archived accepted state of level g on the renumbered mesh: one frozen update
    must leave it unchanged (< 1e-9 K) and the contact currents must reproduce the archived
    conductivity. Returns {bias: (residual, relative k difference)}.
    """
    import numpy as np
    mat, mesh = p38.make_model(str(MATERIAL), nodes, tri, nd=RUN_CONFIG['nd'])
    out = {}
    for bias, (TL, TR) in BIASES.items():
        with np.load(ARCHIVE / g / f'left_direct_nd8_fct015_{bias}_checkpoint.npz',
                     allow_pickle=False) as f:
            state = f['state'][cell_map].copy()       # archived cell values in the new order
        nxt, diag = p36.step_scaled(state, mesh, mat, TL, TR,
                                    scale=RUN_CONFIG['scale'], cfl=RUN_CONFIG['cfl'])
        J = p33.current(mesh, state, mat, TL, TR)
        k = 0.5 * (J['left'] + J['right']) * mesh['L'] / (TL - TR)
        ref = json.loads((ARCHIVE / g / f'left_direct_nd8_fct015_{bias}_result.json')
                         .read_text())['k_W_mK']
        out[bias] = (float(diag['max_update']), abs(k - ref) / abs(ref))
    return out


# ========================================================================================
# selftest
# ========================================================================================
def cmd_selftest(args):
    import numpy as np
    print('=' * 78)
    print('SELFTEST  python', sys.version.split()[0], ' numpy', np.__version__, end='')
    try:
        import scipy
        print('  scipy', scipy.__version__)
    except ImportError:
        print('  scipy MISSING');
        return 1
    print('=' * 78)
    all_ok = True

    # ---- T1: frozen source and material checksums ------------------------------------
    print('\nT1  frozen source / material checksums')
    t1 = True
    for rel, expect in FROZEN_SHA256.items():
        got = sha256_file(BASE / rel)
        good = (got == expect)
        t1 &= good
        print(f'    {ok(good)}  {rel}')
    all_ok &= t1
    if not t1:
        print('    -> a frozen file changed. STOP: do not run anything until this passes.')
        return 1

    # ---- T2: archive integrity: archived meshes have the recorded content -------------
    print('\nT2  archived G1-G4 meshes (content hash) and their Phase 40 specifications')
    t2 = True
    for g in ARCHIVED_LEVELS:
        with np.load(ARCHIVE / g / 'left_direct_mesh.npz', allow_pickle=False) as f:
            ch = mesh_content_sha256(f['nodes'], f['triangles'])
            ntri = len(f['triangles'])
        spec = json.loads((ARCHIVE / g / 'phase40_mesh_manifest.json').read_text())['mesh_spec']
        good_hash = (ch == ARCHIVED_MESH_CONTENT_SHA256[g])
        good_spec = (abs(spec['hwall'] - LEVELS[g]['hwall']) < 1e-12 and
                     abs(spec['hfar'] - LEVELS[g]['hfar']) < 1e-12 and
                     abs(spec['distfar'] - DISTFAR) < 1e-12)
        t2 &= good_hash and good_spec
        print(f'    {ok(good_hash and good_spec)}  {g}: {ntri} triangles, '
              f'hwall={spec["hwall"]}, hfar={spec["hfar"]}, distfar={spec["distfar"]}')
    # The new levels must continue the same recipe: hwall/hfar = 0.2, ratio ~ sqrt(2).
    for g in NEW_LEVELS:
        good = abs(LEVELS[g]['hwall'] / LEVELS[g]['hfar'] - 0.2) < 1e-12
        t2 &= good
    print(f'    {ok(t2)}  new levels keep hwall/hfar = 0.2 and distfar = {DISTFAR}')
    all_ok &= t2

    p38, p36, p33 = load_frozen()

    # ---- T3: solver reproduction on archived accepted states -------------------------
    # One frozen update applied to each accepted checkpoint must leave it unchanged to
    # < 1e-9 K, and the contact currents must give back the archived conductivities.
    print('\nT3  frozen update on archived accepted states (G1 and G4, both biases)')
    t3 = True
    for g in ('G1', 'G4'):
        with np.load(ARCHIVE / g / 'left_direct_mesh.npz', allow_pickle=False) as f:
            nodes, tri = f['nodes'].copy(), f['triangles'].copy()
        mat, mesh = p38.make_model(str(MATERIAL), nodes, tri, nd=RUN_CONFIG['nd'])
        ks = {}
        for bias, (TL, TR) in BIASES.items():
            with np.load(ARCHIVE / g / f'left_direct_nd8_fct015_{bias}_checkpoint.npz',
                         allow_pickle=False) as f:
                state = f['state'].copy()
            nxt, diag = p36.step_scaled(state, mesh, mat, TL, TR,
                                        scale=RUN_CONFIG['scale'], cfl=RUN_CONFIG['cfl'])
            J = p33.current(mesh, state, mat, TL, TR)
            k = 0.5 * (J['left'] + J['right']) * mesh['L'] / (TL - TR)
            ref = json.loads((ARCHIVE / g / f'left_direct_nd8_fct015_{bias}_result.json')
                             .read_text())['k_W_mK']
            rel = abs(k - ref) / abs(ref)
            good = diag['max_update'] < 1e-9 and rel < 1e-10
            t3 &= good
            ks[bias] = k
            print(f'    {ok(good)}  {g} {bias:7s} residual {diag["max_update"]:.3e} K  '
                  f'k = {k:.12f}  archived {ref:.12f}  rel.diff {rel:.1e}')
        print(f'          {g} R = {signed_R(ks["forward"], ks["reverse"]):+.9f} %')
    all_ok &= t3

    # ---- T4: convergence routine on synthetic data with known answer -----------------
    print('\nT4  three-grid routine on phi(h) = 0.15 + 0.4 h^1.3 (non-constant ratios)')
    hs = (0.010, 0.014, 0.0205)
    phis = tuple(0.15 + 0.4 * x ** 1.3 for x in hs)
    res = three_grid(phis, hs)
    good = res['passed'] and abs(res['p'] - 1.3) < 1e-8 and abs(res['phi_ext'] - 0.15) < 1e-10
    print(f'    {ok(good)}  recovered p = {res["p"]:.10f} (1.3), phi_ext = {res["phi_ext"]:.12f} (0.15)')
    osc = three_grid((1.0, 1.1, 1.05), hs)
    good2 = (not osc['passed']) and osc['s'] < 0
    print(f'    {ok(good2)}  oscillatory sequence correctly refused')
    div = three_grid((1.0, 1.006, 1.009), hs)          # increments grow towards the fine grid
    good3 = (not div['passed']) and div['s'] > 0 and 'divergence' in div['reason']
    print(f'    {ok(good3)}  monotone-divergent sequence correctly refused '
          f'(convergence ratio {div["convergence_ratio"]:.2f} > 1)')
    all_ok &= good and good2 and good3

    # ---- T5: Gmsh regeneration of archived G1 and G4 (skipped if Gmsh cannot load) ----
    print('\nT5  Gmsh regeneration of archived G1 and G4 (same mesh, up to numbering?)')
    try:
        import gmsh  # noqa: F401  (import only to test availability)
        gmsh_ok = True
    except Exception as exc:  # typically OSError: libGLU.so.1 on headless clusters
        gmsh_ok = False
        print(f'    SKIPPED  Gmsh not importable here ({type(exc).__name__}: {exc}).')
        print('             Generate meshes on a machine where it imports (PC / Colab);')
        print('             the run command needs only numpy and scipy.')
    if gmsh_ok:
        import gmsh
        gmsh.initialize()
        ver = gmsh.option.getString('General.Version')
        gmsh.finalize()
        print(f'    Gmsh version {ver}' + ('' if ver == '4.13.1' else
              '   (archived meshes were made with 4.13.1; a mismatch is reported below)'))
        t5 = True
        for g in ('G1', 'G4'):
            nodes, tri, _ = p38.mesh_direct(0.35, hwall=LEVELS[g]['hwall'],
                                            hfar=LEVELS[g]['hfar'], distfar=DISTFAR)
            ch = mesh_content_sha256(nodes, tri)
            if ch == ARCHIVED_MESH_CONTENT_SHA256[g]:
                print(f'    PASS  {g}: regenerated {len(tri)} triangles, identical to the archived mesh')
                continue
            # Not byte-identical: Gmsh may number nodes differently on another machine
            # (seen on MARWAN). Compare the meshes independently of numbering, then prove
            # that the frozen solver sees the same problem.
            with np.load(ARCHIVE / g / 'left_direct_mesh.npz', allow_pickle=False) as f:
                nref, tref = f['nodes'].copy(), f['triangles'].copy()
            cmp_ = compare_meshes(nodes, tri, nref, tref)
            if not cmp_['same_triangulation']:
                t5 = False
                print(f'    FAIL  {g}: a DIFFERENT triangulation ({cmp_["reason"]})')
                continue
            print(f'    ....  {g}: same {len(tri)} triangles and node positions (max shift '
                  f'{cmp_["max_node_shift"]:.1e}), different numbering -> solver check')
            sol = solver_equivalence(p38, p36, p33, g, nodes, tri, cmp_['cell_map'])
            for bias, (res_, rel_) in sol.items():
                good = res_ < 1e-9 and rel_ < 1e-10
                t5 &= good
                print(f'    {ok(good)}  {g} {bias:7s} archived state on the renumbered mesh: '
                      f'residual {res_:.3e} K, k rel.diff {rel_:.1e}')
        if not t5:
            print('    -> regenerated meshes differ from the archive: generate the new levels on')
            print('       Colab (where G1-G4 were made) and send me this output.')
        all_ok &= t5

    # ---- T6 (optional): cold-start G1 pair with the frozen driver --------------------
    if args.full:
        print('\nT6  cold-start G1 forward/reverse with the frozen Phase 38 driver (a few minutes)')
        tdir = WORK / 'selftest_G1'
        # Always a genuine cold start: remove any earlier self-test checkpoint first.
        # (Only this scratch folder is removed; nothing else in work/ is touched.)
        import shutil
        shutil.rmtree(tdir, ignore_errors=True)
        mdir = tdir / 'meshes'
        cdir = tdir / 'calculations'
        mdir.mkdir(parents=True, exist_ok=True)
        # Use the archived G1 mesh itself, so this test does not depend on Gmsh.
        with np.load(ARCHIVE / 'G1' / 'left_direct_mesh.npz', allow_pickle=False) as f:
            np.savez_compressed(mdir / 'left_direct_mesh.npz',
                                nodes=f['nodes'], triangles=f['triangles'])
        ks = {}
        t6 = True
        for bias in BIASES:
            t0 = time.monotonic()
            rec = p38.run_one(str(MATERIAL), mdir, cdir, GEOM, bias,
                              scale=RUN_CONFIG['scale'], nd=RUN_CONFIG['nd'],
                              seconds=1800, maxsteps=10 ** 6, chunk=RUN_CONFIG['chunk'],
                              cfl=RUN_CONFIG['cfl'])
            ref = json.loads((ARCHIVE / 'G1' / f'left_direct_nd8_fct015_{bias}_result.json')
                             .read_text())
            # PASS = accepted by the frozen gates and the conductivity agrees with the archive
            # to 1e-7 relative (the acceptance tolerance; a different CPU or numpy build may
            # round differently). Bit-identity and the step count are reported, not required.
            rel = abs(rec['k_W_mK'] - ref['k_W_mK']) / ref['k_W_mK'] if rec['converged'] else float('inf')
            good = bool(rec['converged']) and rel < 1e-7
            t6 &= good
            ks[bias] = rec['k_W_mK']
            print(f'    {ok(good)}  G1 {bias:7s} accepted={rec["converged"]} steps={rec["nsteps"]} '
                  f'(archived {ref["nsteps"]})  k = {rec["k_W_mK"]}  archived {ref["k_W_mK"]}  '
                  f'rel.diff {rel:.1e}{"  (bit-identical)" if rel == 0 else ""}  '
                  f'[{time.monotonic() - t0:.0f} s]')
        if t6:
            print(f'          cold-start G1 R = {signed_R(ks["forward"], ks["reverse"]):+.9f} % '
                  f'(archived +0.107426036 %)')
        all_ok &= t6

    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the full output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# mesh
# ========================================================================================
def cmd_mesh(args):
    import numpy as np
    for rel, expect in FROZEN_SHA256.items():          # never mesh with modified sources
        if sha256_file(BASE / rel) != expect:
            print('Frozen file changed:', rel, '-> run selftest.')
            return 1
    p38, _, _ = load_frozen()
    for level in args.levels:
        if level not in NEW_LEVELS:
            print(f'{level}: only new levels {NEW_LEVELS} are generated here '
                  '(G1-G4 are archived).')
            return 2
        out = WORK / 'meshes' / level
        if (out / 'manifest.json').exists() and not args.force:
            # A run's checkpoint fingerprint contains the mesh FILE hash, so silently
            # regenerating a mesh would orphan running calculations. Refuse unless --force.
            print(f'{level}: {out}/manifest.json already exists - not regenerating '
                  '(use --force only if no calculation has started on it).')
            continue
        spec = LEVELS[level]
        print(f'\n{level}: Gmsh OCC cut, hwall={spec["hwall"]}, hfar={spec["hfar"]}, '
              f'distfar={DISTFAR}', flush=True)
        # prepare_all is the frozen Phase 38 routine: it meshes the left, independent-right
        # and centred pores, writes the exact mirror, and REFUSES meshes whose solid-area
        # error exceeds 0.3 % or whose wall vertices leave the circle.
        records = p38.prepare_all(out, hwall=spec['hwall'], hfar=spec['hfar'],
                                  distfar=DISTFAR)
        manifest = dict(level=level, spec=dict(spec, distfar=DISTFAR),
                        recipe='Phase 38 prepare_all (frozen), Gmsh OCC Boolean cut, '
                               'Algorithm 6, RandomSeed 2026',
                        created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                        geometries={})
        try:
            import gmsh
            gmsh.initialize(); manifest['gmsh_version'] = gmsh.option.getString('General.Version'); gmsh.finalize()
        except Exception:
            manifest['gmsh_version'] = 'unknown'
        for key in ('left_direct', 'right_independent', 'center_direct', 'right_exact_mirror'):
            f = out / f'{key}_mesh.npz'
            with np.load(f, allow_pickle=False) as z:
                content = mesh_content_sha256(z['nodes'], z['triangles'])
            r = records[key]
            manifest['geometries'][key] = dict(
                file_sha256=sha256_file(f), content_sha256=content,
                triangles=r['triangles'], pore_edges=r['pore_edges'],
                solid_area=r['solid_area'],
                solid_area_error_percent=r['solid_area_error_percent'],
                perimeter_error_percent=r['perimeter_error_percent'])
            print(f'    {key:18s} {r["triangles"]:6d} triangles, {r["pore_edges"]:4d} wall edges, '
                  f'area error {r["solid_area_error_percent"]:.5f} %')
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2))
        print(f'    manifest -> {out / "manifest.json"}')
    print('\nIf you meshed on another machine: copy work/meshes/<level>/ folders to the same '
          'place on MARWAN (zip the work/meshes folder).')
    return 0


# ========================================================================================
# run
# ========================================================================================
def eta_from_history(hist_path, tol_update=1e-9, tol_flux=1e-6):
    """
    Rough remaining-step estimate from the frozen driver's history file: fit
    log10(residual) linearly in step number over the most recent ~4,000 steps and
    extrapolate to the acceptance thresholds. Advisory only; acceptance is decided by
    the frozen gates, never by this estimate.
    """
    try:
        hist = json.loads(Path(hist_path).read_text())
    except Exception:
        return None
    if len(hist) < 3:
        return None
    last = hist[-1]['nsteps']
    pts = [h for h in hist if h['nsteps'] >= last - 4000]
    if len(pts) < 3:
        pts = hist[-3:]
    need = 0.0
    for key, tol in (('update', tol_update), ('flux_mismatch', tol_flux)):
        xs = [h['nsteps'] for h in pts]
        ys = [math.log10(max(h[key], 1e-300)) for h in pts]
        n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx == 0:
            return None
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
        if ys[-1] <= math.log10(tol):
            continue
        if slope >= 0:
            return None              # not yet in the exponential tail
        need = max(need, (ys[-1] - math.log10(tol)) / (-slope))
    return need


def cmd_run(args):
    import numpy as np
    level, bias = args.level, args.bias
    if level not in NEW_LEVELS:
        print(f'run: level must be one of {NEW_LEVELS} (G1-G4 are archived and accepted).')
        return 2
    for rel, expect in FROZEN_SHA256.items():
        if sha256_file(BASE / rel) != expect:
            print('Frozen file changed:', rel, '-> run selftest.'); return 1
    mdir = WORK / 'meshes' / level
    man_path = mdir / 'manifest.json'
    if not man_path.exists():
        print(f'No mesh for {level}: run  python p6_meshfamily.py mesh --levels {level}  first.')
        return 2
    manifest = json.loads(man_path.read_text())
    mfile = mdir / f'{args.geom}_mesh.npz'
    if sha256_file(mfile) != manifest['geometries'][args.geom]['file_sha256']:
        print(f'{mfile} does not match its manifest - the mesh changed. STOP.'); return 1
    p38, _, _ = load_frozen()
    cdir = WORK / 'calculations' / level
    cdir.mkdir(parents=True, exist_ok=True)
    tag = f'{args.geom}_nd{RUN_CONFIG["nd"]}_fct{int(RUN_CONFIG["scale"] * 100):03d}_{bias}'
    hist_path = cdir / f'{tag}_history.json'

    start = time.monotonic()
    deadline = start + args.hours * 3600.0 - args.margin_seconds
    ntri = manifest['geometries'][args.geom]['triangles']
    print(f'RUN {level} {args.geom} {bias}: {ntri} triangles, budget {args.hours} h '
          f'(stops {args.margin_seconds:.0f} s early), calls of {args.call_seconds:.0f} s', flush=True)
    rec = None
    while True:
        remaining = deadline - time.monotonic()
        if remaining < 120:
            break
        call = min(args.call_seconds, remaining)
        steps_before = json.loads(hist_path.read_text())[-1]['nsteps'] if hist_path.exists() else 0
        t0 = time.monotonic()
        # The frozen driver: resumes from its checkpoint (fingerprint-checked), marches
        # in chunks of 250 steps, checkpoints after each chunk, stops on acceptance or time.
        rec = p38.run_one(str(MATERIAL), mdir, cdir, args.geom, bias,
                          scale=RUN_CONFIG['scale'], nd=RUN_CONFIG['nd'], seconds=call,
                          maxsteps=10 ** 7, chunk=RUN_CONFIG['chunk'], cfl=RUN_CONFIG['cfl'])
        dt = time.monotonic() - t0
        done = rec['nsteps'] - steps_before
        sps = dt / done if done else float('nan')
        need = eta_from_history(hist_path)
        eta = f'{need * sps / 3600:.1f} h (~{need:,.0f} steps)' if (need and sps == sps) else 'n/a yet'
        print(f'PROGRESS {level} {bias}: steps {rec["nsteps"]:,}  residual {rec["max_update"]:.2e} K  '
              f'contact {rec["contact_flux_mismatch"]:.2e}  {sps * 1e3:.1f} ms/step  '
              f'ETA {eta}  accepted={rec["converged"]}', flush=True)
        if rec['converged']:
            break
    if rec is None:
        print('Budget too small to start a call.'); return 3
    if rec['converged']:
        print(f'ACCEPTED {level} {bias}: k = {rec["k_W_mK"]:.12f} W/(m K) after {rec["nsteps"]:,} steps')
        return 0
    print(f'NOT YET ACCEPTED {level} {bias} (time budget used). Resubmit the same command: '
          'it resumes from the checkpoint.')
    return 3


# ========================================================================================
# summary
# ========================================================================================
def read_pair(folder, tag_prefix='left_direct_nd8_fct015'):
    """Return (kF, kR, triangles) if BOTH biases are accepted by the frozen gates, else None."""
    out = {}
    for bias in BIASES:
        f = folder / f'{tag_prefix}_{bias}_result.json'
        if not f.exists():
            return None
        r = json.loads(f.read_text())
        if not r.get('converged') or r.get('k_W_mK') is None:
            return None
        out[bias] = r
    return out['forward']['k_W_mK'], out['reverse']['k_W_mK'], out['forward']['triangles']


def cmd_summary(args):
    import numpy as np
    rows = []
    for level in LEVELS:
        if level in ARCHIVED_LEVELS:
            pair = read_pair(ARCHIVE / level)
            man = json.loads((ARCHIVE / level / 'phase40_mesh_manifest.json').read_text())
            area = man['geometry_validation']['left_direct']['solid_area']
            source = 'archived (Phase 43D)'
        else:
            pair = read_pair(WORK / 'calculations' / level)
            mpath = WORK / 'meshes' / level / 'manifest.json'
            area = (json.loads(mpath.read_text())['geometries'][GEOM]['solid_area']
                    if mpath.exists() else None)
            source = 'this campaign'
        if pair is None:
            continue
        kf, kr, ntri = pair
        rows.append(dict(level=level, triangles=ntri, hwall=LEVELS[level]['hwall'],
                         h=math.sqrt(area / ntri), kF=kf, kR=kr, R=signed_R(kf, kr), source=source))
    if len(rows) < 4:
        print('Fewer than four accepted levels - nothing new to analyse yet.')
    # Increments and successive ratios (descriptive).
    for i, r in enumerate(rows):
        r['dR_pp'] = r['R'] - rows[i - 1]['R'] if i else None
        r['ratio_prev_over_this'] = (rows[i - 1]['dR_pp'] / r['dR_pp']
                                     if i >= 2 and r['dR_pp'] else None)

    # Nested fixed-polygon G5 (diagnostic only).
    nested = None
    try:
        fw = json.loads((ARCHIVE / 'G5_nested' / 'G5_forward_result.json').read_text())
        rv = json.loads((ARCHIVE / 'G5_nested' / 'G5_reverse_result.json').read_text())
        if fw['accepted'] and rv['accepted']:
            # The archived nested-G5 JSONs carry no cell count; it is 4 x 5,025 by construction.
            nested = dict(triangles=int(fw.get('mesh_cells', 4 * 5025)),
                          kF=fw['k_accepted_W_mK'], kR=rv['k_accepted_W_mK'])
            nested['R'] = signed_R(nested['kF'], nested['kR'])
    except Exception as exc:
        print('Note: nested-G5 diagnostic unavailable:', exc)

    # ---- print table -------------------------------------------------------------------
    print('=' * 100)
    print(f'{"level":6s}{"tri":>8s}{"hwall":>8s}{"h":>10s}{"kF":>15s}{"kR":>15s}'
          f'{"R (%)":>13s}{"dR (pp)":>12s}{"ratio":>8s}  source')
    for r in rows:
        # Build the optional columns first (keeps the f-strings valid on Python 3.10/3.11).
        d_txt = (' %+11.9f' % r['dR_pp']) if r['dR_pp'] is not None else ' ' * 12
        q_txt = (' %8.3f' % r['ratio_prev_over_this']) if r['ratio_prev_over_this'] is not None else ' ' * 9
        print(f'{r["level"]:6s}{r["triangles"]:8d}{r["hwall"]:8.4f}{r["h"]:10.5f}{r["kF"]:15.9f}'
              f'{r["kR"]:15.9f}{r["R"]:+13.9f}{d_txt}{q_txt}  {r["source"]}')
    if nested:
        print(f'{"G5-nest":6s}{nested["triangles"]:8d}{"":8s}{"":10s}{nested["kF"]:15.9f}'
              f'{nested["kR"]:15.9f}{nested["R"]:+13.9f}   (fixed G4 polygon; diagnostic only)')
    print('=' * 100)

    # ---- pre-registered rules ------------------------------------------------------------
    verdict = {}
    S = all(r['R'] > 0 for r in rows)
    verdict['S_sign_positive_all_levels'] = S
    print(f'\nRule S (R > 0 on every accepted level): {ok(S)}')
    new_done = [r for r in rows if r['level'] in NEW_LEVELS]
    if len(rows) >= 3 and new_done:
        f1, f2, f3 = rows[-1], rows[-2], rows[-3]            # fine, medium, coarse
        # The pre-registered decision is taken once G6c is accepted; before that the
        # same rule is printed as PROVISIONAL (for monitoring only).
        final = any(r['level'] == 'G6c' for r in rows)
        verdict['final'] = final
        print(f'Rule C on the three finest levels: {f1["level"]} (fine), {f2["level"]}, {f3["level"]}'
              + ('' if final else '   [PROVISIONAL: the decision is taken after G6c]'))
        for name in ('R', 'kF', 'kR'):
            res = three_grid((f1[name], f2[name], f3[name]), (f1['h'], f2['h'], f3['h']))
            verdict[f'C_{name}'] = res
            if res['passed']:
                unit = 'pp' if name == 'R' else 'W/(m K)'
                print(f'    {name:2s}: PASS  p = {res["p"]:.3f}, extrapolated = {res["phi_ext"]:.9f}, '
                      f'GCI_fine = {res["gci_abs"]:.3g} {unit}   ({res["reason"]})')
            else:
                band = (min(f1[name], f2[name], f3[name]), max(f1[name], f2[name], f3[name]))
                print(f'    {name:2s}: FAIL  ({res["reason"]})  finest = {f1[name]:.9f}, '
                      f'band over three finest = [{band[0]:.9f}, {band[1]:.9f}]')
        decision = verdict['C_R']['passed']
        print('\nDECISION (rule C on R):',
              'PASS -> report R_ext with its GCI.' if decision else
              'FAIL -> report finest R and the band; next pre-registered action: solve G7c.')
    else:
        print('Rule C needs at least one new level beyond G4 - not evaluated yet.')
    g6 = next((r for r in rows if r['level'] == 'G6c'), None)
    if nested and g6:
        print(f'\nDiagnostic: nested fixed-polygon G5 R - curved G6c R = {nested["R"] - g6["R"]:+.6f} pp '
              f'({nested["triangles"]} vs {g6["triangles"]} triangles)')

    # ---- files ----------------------------------------------------------------------------
    sdir = WORK / 'summary'
    sdir.mkdir(parents=True, exist_ok=True)
    import csv
    with open(sdir / 'meshfamily_table.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    (sdir / 'meshfamily_summary.json').write_text(json.dumps(
        dict(rows=rows, nested_G5=nested, verdict=verdict,
             rule='pre-registered 8 Nov 2026; see script docstring'), indent=2, default=str))
    make_figure(rows, nested, sdir)
    print(f'\nWritten: {sdir}/meshfamily_table.csv, meshfamily_summary.json, '
          f'Fig_meshfamily.pdf/.png')
    return 0


def make_figure(rows, nested, sdir):
    """Two panels at 140 mm print width, all text >= 7 pt, PDF (vector) + PNG (300 dpi)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    mm = 1 / 25.4
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'pdf.fonttype': 42})
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 58 * mm), layout='constrained')
    curved = list(rows)
    h = [r['h'] for r in curved]
    # (a) signed rectification vs grid size; filled = archived G1-G4, open = this campaign
    ax[0].plot(h, [r['R'] for r in curved], '-', color='#1f4e79', lw=1.1)
    arch = [r for r in curved if r['level'] in ARCHIVED_LEVELS]
    new = [r for r in curved if r['level'] not in ARCHIVED_LEVELS]
    ax[0].plot([r['h'] for r in arch], [r['R'] for r in arch], 'o', color='#1f4e79', ms=4,
               label='curved family, archived')
    if new:
        ax[0].plot([r['h'] for r in new], [r['R'] for r in new], 'o', mfc='white',
                   mec='#1f4e79', ms=4.5, label='curved family, new levels')
    for r in curved:
        ax[0].annotate(r['level'], (r['h'], r['R']), textcoords='offset points',
                       xytext=(3, -9), fontsize=7)
    g4 = next((r for r in curved if r['level'] == 'G4'), None)
    if nested and g4:
        # The nested G5 has the G4 solid area and 4x the cells, so h = h(G4)/2 exactly.
        hn = g4['h'] * math.sqrt(g4['triangles'] / nested['triangles'])
        ax[0].plot([hn], [nested['R']], 's', mfc='none', mec='#b45309', ms=5,
                   label='nested G5 (fixed G4 polygon)')
    ax[0].set_xscale('log'); ax[0].invert_xaxis()
    ax[0].set_xlabel(r'grid size $h=\sqrt{A_\mathrm{solid}/N}$ (units of $L$)')
    ax[0].set_ylabel(r'signed rectification $\mathcal{R}$ (%)')
    ax[0].legend(frameon=False, loc='upper left')
    ax[0].set_title('(a)', loc='left', fontsize=8)
    # (b) forward and reverse conductivities
    ax[1].plot(h, [r['kF'] for r in curved], 'o-', color='#b91c1c', ms=4, lw=1.1, label=r'$\kappa_F$')
    ax[1].plot(h, [r['kR'] for r in curved], 's--', color='#1d4ed8', ms=3.5, lw=1.0, label=r'$\kappa_R$')
    ax[1].set_xscale('log'); ax[1].invert_xaxis()
    ax[1].set_xlabel(r'grid size $h$ (units of $L$)')
    ax[1].set_ylabel(r'$\kappa_\mathrm{eff}$ (W m$^{-1}$ K$^{-1}$)')
    ax[1].legend(frameon=False)
    ax[1].set_title('(b)', loc='left', fontsize=8)
    # Readable log axis: a few plain major ticks, no crowded minor labels, room for labels.
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
    ticks = [0.04, 0.02, 0.01, 0.005]
    for a in ax:
        a.xaxis.set_major_locator(FixedLocator(ticks))
        a.xaxis.set_major_formatter(FixedFormatter([str(t) for t in ticks]))
        a.xaxis.set_minor_formatter(NullFormatter())
        a.margins(x=0.08, y=0.14)
    fig.savefig(sdir / 'Fig_meshfamily.pdf')
    fig.savefig(sdir / 'Fig_meshfamily.png', dpi=300)
    plt.close(fig)


# ========================================================================================
# command-line interface
# ========================================================================================
def main():
    ap = argparse.ArgumentParser(description='Paper 6 curved-pore mesh-family extension '
                                             '(see the docstring at the top of this file).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('selftest'); s.add_argument('--full', action='store_true',
                                                   help='also cold-start the G1 pair (minutes)')
    m = sub.add_parser('mesh'); m.add_argument('--levels', nargs='+', default=['G5c', 'G6c'])
    m.add_argument('--force', action='store_true')
    r = sub.add_parser('run')
    r.add_argument('--level', required=True, choices=NEW_LEVELS)
    r.add_argument('--bias', required=True, choices=list(BIASES))
    r.add_argument('--geom', default=GEOM, choices=['left_direct', 'center_direct',
                                                    'right_independent', 'right_exact_mirror'])
    r.add_argument('--hours', type=float, default=23.5, help='wall-time budget of this job')
    r.add_argument('--margin-seconds', type=float, default=600.0)
    r.add_argument('--call-seconds', type=float, default=1800.0,
                   help='length of each frozen-driver call (progress line after each)')
    sub.add_parser('summary')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'mesh': cmd_mesh, 'run': cmd_run,
            'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
