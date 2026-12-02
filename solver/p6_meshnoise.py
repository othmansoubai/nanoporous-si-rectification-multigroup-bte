#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_meshnoise.py  --  Paper 6: mesh-to-mesh scatter ("mesh noise") of the rectification R
==========================================================================================

WHY
---
R = 100 (kF - kR)/max is a difference of two conductances that agree to 0.12 %. Every mesh
level of the Stage 0 family is a NEW, non-nested triangulation, so on top of the smooth
discretisation trend each mesh adds a small, essentially random error to R. The FCT sequence
G4 -> G7c (+0.0052, +0.0036, +0.0010, +0.0012 pp) is irregular in exactly the way such noise
would make it, and the same irregularity appears in the upwind family (identical increment
ratios). This script MEASURES that noise: at each level it solves several meshes that have
the same wall polygon and the same size field and differ only in how the interior is
triangulated, and reports their spread. The spread turns the irregular sequence into a
defensible error bar on R.

ENSEMBLE AT EACH LEVEL (same hwall, hfar, DistMin 0.02, DistMax 0.20 as Stage 0)
  L-A6   production left-pore mesh (Gmsh Frontal-Delaunay, Algorithm 6) - the Stage 0 file
  R-A6   independently meshed mirror geometry (pore at x = 0.65), Algorithm 6 - Stage 0 file;
         by mirror symmetry its R is the NEGATIVE of the left-pore R, so -R enters
  L-A5   left pore, Gmsh Delaunay (Algorithm 5)          - generated here
  L-A1   left pore, Gmsh MeshAdapt (Algorithm 1)         - generated here
  R-A5   mirror geometry, Algorithm 5 (sign flipped)     - generated here
  C-A6   CONTROL: centred pore (Stage 0 file); exact symmetry demands R = 0, so |R| is a
         direct, independent reading of the noise level.
The 1-D meshing of the pore wall is set by the size field only, so all variants of a level
share the same wall polygon (checked); only the interior triangulation changes.
All solves use the fast exact steady solver of p6_adjoint (upwind scheme, Newton/chord).

PRE-REGISTERED ANALYSIS (fixed 10 Nov 2026; N1 amended the same day after the G3/G4 script
test on Claude's machine and BEFORE any G5c-G7c ensemble was run: Algorithms 5 and 1 put 3-11 %
more triangles in the same size field, i.e. a slightly smaller h, so their values are first
moved to the level's reference h along the common trend before the spread is taken)
  N1  common slope a from an unweighted first-order fit R = c + a h of ALL off-centre ensemble
      values at the fit levels; corrected values R_i - a (h_i - h_ref), h_ref = h of L-A6;
      noise level sigma_h = their sample standard deviation (ddof = 1), ensemble mean m_h at
      h_ref. Also reported: the raw spread and the pure Algorithm-6 pair estimate
      |L-A6 - (-R-A6)|/sqrt 2 (two independent production-recipe meshes). The ensemble spread
      includes systematic algorithm-to-algorithm differences, so it is an upper bound on the
      purely random part.
      Pooled noise level sigma_pool = sqrt(mean of sigma_h^2) over the fit levels (a standard
      deviation from 5 meshes is uncertain by ~35 %, too uncertain to weight levels individually).
  N2  continuum value: first-order fit R = R_inf + a h (equal weights; point errors from
      sigma_pool) on the levels G4, G5c, G6c, G7c, done twice:
        (a) upwind: on the ensemble means (point error sigma_pool / sqrt 5),
        (b) FCT:    on the single production values from Stage 0 (point error sigma_pool).
      (a) and (b) must agree within 2 combined standard errors (consistency).
  M   Rule M ("the FCT irregularity is mesh noise"): PASS if every FCT residual from fit
      (b) satisfies |r_h| <= 2 sigma_pool, i.e. the irregular increments are what noise of the
      measured size produces around a first-order trend.
  Sensitivity (reported, not a rule): the same fits with the order p free.

SUBCOMMANDS
  selftest   recipe = frozen Gmsh routine (Algorithm 6 reproduces the production meshes),
             Algorithms 5 and 1 give valid meshes with the same wall, mirror sign
             convention exact, and the solver reproduces the Stage 2a G3 value. (~1 min)
  run        solves the ensemble for the requested levels; resumable (finished entries are
             skipped); writes after every solve.
  summary    prints the table, N1, N2 and Rule M; writes JSON/CSV and Fig_meshnoise.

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
import p6_adjoint as pa                                      # noqa: E402  (same folder)

WORK = BASE / 'work' / 'meshnoise'
DISTFAR = 0.20
# Stage 0 size specification (hwall, hfar); identical to p6_meshfamily.LEVELS
LEVELS = {'G3': (0.010, 0.05), 'G4': (0.007, 0.035), 'G5c': (0.005, 0.025),
          'G6c': (0.0035, 0.0175), 'G7c': (0.0025, 0.0125)}
FIT_LEVELS = ('G4', 'G5c', 'G6c', 'G7c')                    # pre-registered fit window
CENTRES = {'left': 0.35, 'right': 0.65, 'center': 0.50}
# (name, Stage-0 file key or None if generated here, geometry, Gmsh algorithm, sign)
VARIANTS = [('L-A6', 'left_direct', 'left', 6, +1),
            ('R-A6', 'right_independent', 'right', 6, -1),
            ('L-A5', None, 'left', 5, +1),
            ('L-A1', None, 'left', 1, +1),
            ('R-A5', None, 'right', 5, -1)]
CONTROL = ('C-A6', 'center_direct', 'center', 6, 0)
ALL = VARIANTS + [CONTROL]


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. mesh generation: the frozen Phase 38 recipe with the Gmsh 2-D algorithm as a parameter
# ========================================================================================
def mesh_variant(center_x, hwall, hfar, algorithm, distfar=DISTFAR, seed=2026):
    """
    Line-by-line copy of the frozen Paper6_Phase38 mesh_direct(), except that the Gmsh
    2-D algorithm is a parameter (frozen value: 6). The selftest proves that algorithm = 6
    reproduces the frozen routine exactly, so the variants differ ONLY in the algorithm.
    """
    import gmsh
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for k, v in [('Mesh.MeshSizeFromPoints', 0), ('Mesh.MeshSizeFromCurvature', 0),
                     ('Mesh.MeshSizeExtendFromBoundary', 0), ('Mesh.ElementOrder', 1),
                     ('Mesh.RandomFactor', 0), ('Mesh.RandomSeed', seed),
                     ('Mesh.Algorithm', algorithm)]:
            gmsh.option.setNumber(k, v)
        gmsh.model.add('p6_meshnoise_variant')
        square = gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)
        pore = gmsh.model.occ.addDisk(center_x, .5, 0, p38.RADIUS, p38.RADIUS)
        objects, _ = gmsh.model.occ.cut([(2, square)], [(2, pore)], removeObject=True, removeTool=True)
        gmsh.model.occ.synchronize()
        if len(objects) != 1 or objects[0][0] != 2:
            raise RuntimeError('Unexpected Gmsh OCC surface difference')
        edges = gmsh.model.getBoundary(objects, oriented=False, recursive=False)
        pore_tags = []
        for dim, tag in edges:
            box = gmsh.model.getBoundingBox(dim, tag)
            if box[0] > .03 and box[3] < .97 and box[1] > .03 and box[4] < .97:
                pore_tags.append(tag)
        if not pore_tags:
            raise RuntimeError('Circular wall not detected')
        gmsh.model.mesh.field.add('Distance', 1)
        gmsh.model.mesh.field.setNumbers(1, 'CurvesList', pore_tags)
        gmsh.model.mesh.field.setNumber(1, 'Sampling', 120)
        gmsh.model.mesh.field.add('Threshold', 2)
        for field, val in [('InField', 1), ('SizeMin', hwall), ('SizeMax', hfar),
                           ('DistMin', .02), ('DistMax', distfar)]:
            gmsh.model.mesh.field.setNumber(2, field, val)
        gmsh.model.mesh.field.setAsBackgroundMesh(2)
        gmsh.model.mesh.generate(2)
        tag, coords, _ = gmsh.model.mesh.getNodes()
        nodes = np.asarray(coords, float).reshape(-1, 3)[:, :2]
        types, _, node_list = gmsh.model.mesh.getElements(2)
        if set(types) != {2}:
            raise RuntimeError(f'Unexpected surface element types {types}')
        mapping = {int(t): i for i, t in enumerate(tag)}
        triangle_tags = np.asarray(node_list[0], int).reshape(-1, 3)
        tri = np.array([[mapping[int(j)] for j in t] for t in triangle_tags], int)
        return nodes, tri
    finally:
        gmsh.finalize()


def canonical(nodes, tri, tol=1e-12):
    """Numbering-independent form of a mesh (sorted nodes, sorted triangle keys)."""
    order = np.lexsort((np.round(nodes[:, 1] / tol), np.round(nodes[:, 0] / tol)))
    rank = np.empty(len(order), int)
    rank[order] = np.arange(len(order))
    keys = np.sort(rank[tri], axis=1)
    keys = keys[np.lexsort(keys.T[::-1])]
    return nodes[order], keys


def same_mesh(a, b, tol=1e-12):
    na, ka = canonical(*a)
    nb, kb = canonical(*b)
    return (na.shape == nb.shape and ka.shape == kb.shape and
            float(np.max(np.abs(na - nb))) <= 1e-10 and bool(np.array_equal(ka, kb)))


def check_mesh(nodes, tri, centre_x):
    """Frozen Phase 38 geometry checks (same acceptance as prepare_all)."""
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    info = p38.mesh_checks(nodes, tri, centre_x)
    good = info['solid_area_error_percent'] <= .3 and info['radial_wall_vertex_error'] <= .005
    return good, info


def get_mesh(level, variant, mesh_root):
    """Stage 0 file for the file-based variants, otherwise generate (and keep) the variant."""
    name, key, geom, alg, sign = variant
    if key is not None:
        nodes, tri = pa.load_mesh(level, key, mesh_root)
        return nodes, tri, f'Stage 0 file {key}'
    out = WORK / 'meshes' / level / f'{name}_mesh.npz'
    if out.exists():
        with np.load(out, allow_pickle=False) as f:
            return f['nodes'].copy(), f['triangles'].copy(), 'generated (kept from earlier run)'
    hwall, hfar = LEVELS[level]
    nodes, tri = mesh_variant(CENTRES[geom], hwall, hfar, alg)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, nodes=nodes, triangles=tri)
    return nodes, tri, f'generated here (Gmsh Algorithm {alg})'


# ========================================================================================
# 2. one exact steady solve (upwind) -> kF, kR, R
# ========================================================================================
def solve_R(nodes, tri):
    disc = pa.Discretisation(nodes, tri)
    mat = pa.ChannelMaterial(disc.mat_frozen, 'full')
    so = disc.second_order(mat)
    _, kf, inf_f = disc.newton(mat, 310.0, 290.0, x0=pa.DELTA * so['x1'], lu0=so['lu'])
    _, kr, inf_r = disc.newton(mat, 290.0, 310.0, x0=-pa.DELTA * so['x1'], lu0=so['lu'])
    out = dict(cells=int(disc.nc), h=disc.h, kF=kf, kR=kr, R=pa.signed_R(kf, kr), R_2nd=so['R'],
               converged=bool(inf_f['converged'] and inf_r['converged']))
    del disc, so
    return out


# ========================================================================================
# 3. selftest
# ========================================================================================
def cmd_selftest(args):
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    print('=' * 78)
    print('SELFTEST p6_meshnoise   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 78)
    print('\nT0  frozen sources and material')
    if not pa.check_frozen():
        return 1
    all_ok = True
    hw, hf = LEVELS['G3']

    print('\nT1  recipe with Algorithm 6 = frozen Phase 38 mesh_direct (same machine, G3 left pore)')
    mine = mesh_variant(0.35, hw, hf, 6)
    frozen = p38.mesh_direct(0.35, hwall=hw, hfar=hf, distfar=DISTFAR)[:2]
    t1 = (mine[0].shape == frozen[0].shape and np.array_equal(mine[0], frozen[0])
          and np.array_equal(mine[1], frozen[1]))
    all_ok &= t1
    print(f'    {ok(t1)}  identical arrays ({len(mine[1])} triangles)')

    print('\nT2  recipe with Algorithm 6 reproduces the archived production mesh (G3 left, up to numbering)')
    arch = pa.load_mesh('G3', 'left_direct')
    t2 = same_mesh(mine, arch)
    all_ok &= t2
    print(f'    {ok(t2)}  {len(arch[1])} archived triangles')

    print('\nT3  Algorithms 5 and 1: valid meshes, same wall polygon, different interior (G3 left)')
    _, ref = check_mesh(*mine, 0.35)
    for alg in (5, 1):
        v = mesh_variant(0.35, hw, hf, alg)
        good, info = check_mesh(*v, 0.35)
        same_wall = info['pore_edges'] == ref['pore_edges'] and \
            abs(info['solid_area'] - ref['solid_area']) < 1e-12
        different = not same_mesh(v, mine)
        t3 = good and same_wall and different
        all_ok &= t3
        print(f'    {ok(t3)}  Algorithm {alg}: {info["triangles"]} triangles (A6: {ref["triangles"]}), '
              f'wall edges {info["pore_edges"]} (A6: {ref["pore_edges"]}), '
              f'area error {info["solid_area_error_percent"]:.4f} %, different interior: {different}')

    print('\nT4  sign convention: exact mirror of the left mesh gives R_right = -R_left (G3)')
    import Paper6_Phase38_Direct_Gmsh_Research as p38m
    rl = solve_R(*arch)
    rm = solve_R(*p38m.exact_reflection(*arch))
    t4 = abs(rl['R'] + rm['R']) <= 1e-8 * abs(rl['R'])
    all_ok &= t4
    print(f'    {ok(t4)}  R_left = {rl["R"]:+.9f} %   R_mirror = {rm["R"]:+.9f} %   '
          f'sum = {rl["R"] + rm["R"]:+.1e}')

    print('\nT5  solver reproduces the Stage 2a value on G3 (R_Newton = +0.110267053 %)')
    t5 = abs(rl['R'] - 0.110267053) < 2e-9 and rl['converged']
    all_ok &= t5
    print(f'    {ok(t5)}  R = {rl["R"]:+.9f} %  (kF {rl["kF"]:.10f}, kR {rl["kR"]:.10f})')

    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# 4. run
# ========================================================================================
def results_path(level):
    """One results file per level, so that levels can run in parallel processes."""
    return WORK / f'meshnoise_results_{level}.json'


def load_results(level=None):
    files = [results_path(level)] if level else sorted(WORK.glob('meshnoise_results_*.json'))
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
        if level not in LEVELS:
            print(f'unknown level {level}')
            return 2
        res = load_results(level)
        done = {r['variant'] for r in res}
        for var in ALL:
            name, key, geom, alg, sign = var
            if name in done and not args.force:
                print(f'{level:4s} {name}: already done - skipped', flush=True)
                continue
            t1 = time.monotonic()
            nodes, tri, source = get_mesh(level, var, args.mesh_root)
            good, info = check_mesh(nodes, tri, CENTRES[geom])
            if not good:
                print(f'{level} {name}: mesh REFUSED by the frozen geometry checks: {info}')
                return 3
            out = solve_R(nodes, tri)
            row = dict(level=level, variant=name, geometry=geom, algorithm=alg, sign=sign,
                       source=source, triangles=int(len(tri)), wall_edges=int(info['pore_edges']),
                       solid_area_error_percent=info['solid_area_error_percent'], **out,
                       R_left_equivalent=(sign * out['R'] if sign else out['R']),
                       seconds=round(time.monotonic() - t1, 1))
            res = [r for r in res if r['variant'] != name] + [row]
            results_path(level).write_text(json.dumps(res, indent=2))     # after every solve
            print(f'{level:4s} {name}  {row["triangles"]:6d} tri  wall {row["wall_edges"]:4d}  '
                  f'R {row["R"]:+.6f} %  -> left-equivalent {row["R_left_equivalent"]:+.6f} %  '
                  f'({source})  [{row["seconds"]} s]', flush=True)
    print(f'\nWritten: {WORK}/meshnoise_results_<level>.json   Next: python p6_meshnoise.py summary')
    return 0


# ========================================================================================
# 5. summary
# ========================================================================================
def wfit(h, y, w, p=1.0):
    """Weighted least squares y = c0 + c1 h^p; returns c0, c1, se(c0), chi2, dof, residuals."""
    h, y, w = map(np.asarray, (h, y, w))
    A = np.vstack([np.ones_like(h), h ** p]).T
    W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    c = cov @ A.T @ W @ y
    r = y - A @ c
    chi2 = float(r @ W @ r)
    return float(c[0]), float(c[1]), float(math.sqrt(cov[0, 0])), chi2, len(y) - 2, r


def free_p_fit(h, y, w):
    """Order p free (grid search 0.3-3), for the sensitivity statement only."""
    best = None
    for p in np.linspace(0.3, 3.0, 271):
        c0, c1, se, chi2, dof, r = wfit(h, y, w, p)
        if best is None or chi2 < best[3]:
            best = (float(p), c0, se, chi2)
    return best


def read_fct(path):
    if not path or not Path(path).exists():
        return {}
    with open(path) as f:
        return {r['level']: float(r['R']) for r in csv.DictReader(f)}


def cmd_summary(args):
    res = load_results()
    if not res:
        print('no results yet - run first')
        return 1
    fct = read_fct(args.fct_csv)
    out = WORK
    print('=' * 100)
    print('MESH NOISE of R (upwind exact solver); left-equivalent R in % (right-pore values sign-flipped)')
    print('=' * 100)
    names = [v[0] for v in VARIANTS]
    by_level = {}
    for level in LEVELS:
        rows = {r['variant']: r for r in res if r['level'] == level}
        if all(n in rows for n in names):
            by_level[level] = rows
    # N1: common slope from all off-centre values at the fit levels (all levels if < 2 there)
    use = [l for l in by_level if l in FIT_LEVELS]
    if len(use) < 2:
        use = list(by_level)
    hh = [by_level[l][n]['h'] for l in use for n in names]
    yy = [by_level[l][n]['R_left_equivalent'] for l in use for n in names]
    slope = float(np.polyfit(hh, yy, 1)[0]) if len(set(use)) >= 2 else 0.0
    print(f'common slope a = {slope:+.4f} %/L from {len(yy)} ensemble values on {", ".join(use)}\n')
    print(f'{"level":5s} {"h_ref":>8s} ' + ' '.join(f'{n:>10s}' for n in names) +
          f' {"mean":>10s} {"sigma":>9s} {"raw":>9s} {"A6 pair":>9s} {"C-A6 (=0)":>10s} {"FCT":>10s}')
    stats = []
    for level, rows in by_level.items():
        href = rows['L-A6']['h']
        raw = np.array([rows[n]['R_left_equivalent'] for n in names])
        hv = np.array([rows[n]['h'] for n in names])
        cor = raw - slope * (hv - href)
        st = dict(level=level, h=href, values=dict(zip(names, cor.tolist())),
                  raw_values=dict(zip(names, raw.tolist())), h_values=dict(zip(names, hv.tolist())),
                  mean=float(cor.mean()), sigma=float(cor.std(ddof=1)), sigma_raw=float(raw.std(ddof=1)),
                  sigma_A6_pair=float(abs(raw[0] - raw[1]) / math.sqrt(2)),
                  centred=rows.get('C-A6', {}).get('R'), fct=fct.get(level))
        stats.append(st)
        print(f'{level:5s} {href:8.5f} ' + ' '.join(f'{v:+10.6f}' for v in cor) +
              f' {st["mean"]:+10.6f} {st["sigma"]:9.2e} {st["sigma_raw"]:9.2e} {st["sigma_A6_pair"]:9.2e} ' +
              (f'{st["centred"]:+10.6f}' if st['centred'] is not None else f'{"-":>10s}') +
              (f' {st["fct"]:+10.6f}' if st['fct'] is not None else f' {"-":>10s}'))
    print('(values moved to h_ref of L-A6 along the common slope; "raw" = spread before that; '
          '"A6 pair" = two independent production-recipe meshes)')
    summary = dict(levels=stats, common_slope=slope)
    fitl = [s for s in stats if s['level'] in FIT_LEVELS]
    print('\nN1  noise level sigma_h (trend-corrected sample std of the five off-centre estimates):  ' +
          ',  '.join(f'{s["level"]} {s["sigma"]:.2e}' for s in stats) + '  (pp)')
    if len(fitl) >= 3:
        h = [s['h'] for s in fitl]
        spool = math.sqrt(sum(s['sigma'] ** 2 for s in fitl) / len(fitl))
        summary['sigma_pool'] = spool
        print(f'    pooled over {", ".join(s["level"] for s in fitl)}: sigma_pool = {spool:.2e} pp')
        sig = [spool] * len(fitl)
        n = len(VARIANTS)
        # (a) upwind ensemble means
        c0, c1, se, chi2, dof, r = wfit(h, [s['mean'] for s in fitl], [n / s ** 2 for s in sig])
        summary['fit_upwind'] = dict(R_inf=c0, slope=c1, se=se, chi2=chi2, dof=dof)
        print(f'\nN2a upwind, first-order fit on {", ".join(s["level"] for s in fitl)}: '
              f'R_inf = {c0:+.5f} +/- {se:.5f} %   (chi2/dof = {chi2:.2f}/{dof})')
        pf = free_p_fit(h, [s['mean'] for s in fitl], [n / s ** 2 for s in sig])
        print(f'    sensitivity, order free: p = {pf[0]:.2f}, R_inf = {pf[1]:+.5f} +/- {pf[2]:.5f} %')
        if all(s['fct'] is not None for s in fitl):
            d0, d1, sd, chi2b, dofb, rb = wfit(h, [s['fct'] for s in fitl], [1 / s ** 2 for s in sig])
            summary['fit_fct'] = dict(R_inf=d0, slope=d1, se=sd, chi2=chi2b, dof=dofb)
            print(f'N2b FCT,    first-order fit on {", ".join(s["level"] for s in fitl)}: '
                  f'R_inf = {d0:+.5f} +/- {sd:.5f} %   (chi2/dof = {chi2b:.2f}/{dofb})')
            pf2 = free_p_fit(h, [s['fct'] for s in fitl], [1 / s ** 2 for s in sig])
            print(f'    sensitivity, order free: p = {pf2[0]:.2f}, R_inf = {pf2[1]:+.5f} +/- {pf2[2]:.5f} %')
            comb = math.sqrt(se ** 2 + sd ** 2)
            consistent = abs(c0 - d0) <= 2 * comb
            print(f'    consistency (a) vs (b): |difference| = {abs(c0 - d0):.5f} vs 2 x combined SE '
                  f'{2 * comb:.5f} -> {"CONSISTENT" if consistent else "NOT consistent"}')
            ratio = [abs(x) / s for x, s in zip(rb, sig)]
            passed = all(x <= 2.0 for x in ratio)
            summary['rule_M'] = dict(residual_over_sigma=dict(zip([s['level'] for s in fitl], ratio)),
                                     passed=passed, consistent=consistent)
            print('\nRule M  FCT residuals from the first-order fit, in units of sigma_pool: ' +
                  ',  '.join(f'{s["level"]} {x:.2f}' for s, x in zip(fitl, ratio)) +
                  f'  -> {"PASS" if passed else "FAIL"} (all <= 2)')
            print('        PASS means: the irregular FCT increments are what mesh noise of the measured '
                  'size produces around a first-order trend.')
        else:
            print('\n(FCT values not given: pass --fct-csv .../work/summary/meshfamily_table.csv for N2b and Rule M)')
    (out / 'meshnoise_summary.json').write_text(json.dumps(summary, indent=2))
    with open(out / 'meshnoise_table.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['level', 'h'] + names + ['mean', 'sigma', 'centred', 'fct'])
        for s in stats:
            w.writerow([s['level'], s['h']] + [s['values'][n] for n in names] +
                       [s['mean'], s['sigma'], s['centred'], s['fct']])
    make_figure(stats, summary, out)
    print(f'\nWritten in {out}: meshnoise_summary.json, meshnoise_table.csv, Fig_meshnoise.pdf/.png')
    return 0


def make_figure(stats, summary, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'pdf.fonttype': 42})
    mm = 1 / 25.4
    fig, ax = plt.subplots(1, 2, figsize=(140 * mm, 76 * mm), layout='constrained',
                           gridspec_kw=dict(width_ratios=[1.5, 1]))
    blue, orange, grey = '#1f4e79', '#b45309', '0.55'
    names = [v[0] for v in VARIANTS]
    for s in stats:
        ax[0].plot([s['h']] * len(names), [s['values'][n] for n in names], '.', color=grey, ms=3, zorder=1)
    hs = np.array([s['h'] for s in stats])
    ax[0].errorbar(hs, [s['mean'] for s in stats], yerr=[s['sigma'] for s in stats], fmt='o', ms=3.5,
                   color=blue, capsize=2, lw=0.9, label='upwind: ensemble mean $\\pm\\sigma$', zorder=3)
    if all(s['fct'] is not None for s in stats):
        ax[0].plot(hs, [s['fct'] for s in stats], 's', ms=3.5, mfc='none', mec=orange, mew=1.0,
                   label='FCT 0.15 (Stage 0 production)', zorder=3)
    hh = np.linspace(0, hs.max() * 1.05, 50)
    for key, col, lab in (('fit_upwind', blue, 'upwind fit'), ('fit_fct', orange, 'FCT fit')):
        if key in summary:
            f = summary[key]
            ax[0].plot(hh, f['R_inf'] + f['slope'] * hh, '-', color=col, lw=0.8, alpha=0.8)
            ax[0].errorbar([0], [f['R_inf']], yerr=[f['se']], fmt='D', ms=3.5, color=col, capsize=2,
                           lw=0.9, label=f'{lab}: $R_\\infty$ = {f["R_inf"]:.4f} $\\pm$ {f["se"]:.4f} %')
    ax[0].set_xlabel('mesh size $h$ (units of $L$)')
    ax[0].set_ylabel('$R$ (%)')
    ax[0].set_xlim(left=-0.0005)
    ax[0].set_title('(a) rectification vs mesh size', loc='left', fontsize=8)
    ax[0].legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=1, fontsize=6.4)
    ax[1].loglog(hs, [s['sigma'] for s in stats], 'o-', color=blue, ms=3.5, lw=0.9,
                 label='$\\sigma_h$ (5 meshes)')
    ax[1].loglog(hs, [s['sigma_A6_pair'] for s in stats], '^:', color='#047857', ms=3.5, lw=0.9,
                 mfc='none', label='Algorithm-6 pair')
    cen = [(s['h'], abs(s['centred'])) for s in stats if s['centred'] is not None]
    if cen:
        ax[1].loglog([c[0] for c in cen], [c[1] for c in cen], 's--', color=orange, ms=3.5, lw=0.9,
                     mfc='none', label='$|R|$ centred pore (must be 0)')
    ax[1].set_xlabel('mesh size $h$ (units of $L$)')
    ax[1].set_ylabel('scatter (percentage points)')
    ax[1].set_title('(b) mesh noise', loc='left', fontsize=8)
    ax[1].legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.2), fontsize=6.4)
    fig.savefig(out / 'Fig_meshnoise.pdf', dpi=600)
    fig.savefig(out / 'Fig_meshnoise.png', dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description='Paper 6: mesh-to-mesh scatter of the rectification R.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('selftest')
    r = sub.add_parser('run')
    r.add_argument('--levels', nargs='+', default=['G3', 'G4', 'G5c', 'G6c', 'G7c'])
    r.add_argument('--mesh-root', default=None,
                   help='folder with <level>/<geometry>_mesh.npz from Stage 0 (G5c-G7c); '
                        'G1-G4 are taken from the archive if not found there')
    r.add_argument('--force', action='store_true', help='redo entries that are already done')
    s = sub.add_parser('summary')
    s.add_argument('--fct-csv', default=None, help='Stage 0 work/summary/meshfamily_table.csv')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'run': cmd_run, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
