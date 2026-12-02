#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_design.py  --  Paper 6, Stage 3: how much can ONE circular pore rectify?
=========================================================================

QUESTION
--------
For the reference design (pore centre x_p = 0.35 L, radius r = 0.18 L) silicon rectifies
R = 0.127 % at L = 100 nm and at most 0.179 % at the best cell size (L ~ 30 nm), for a 20 K bias
around 300 K. Is the reference design special, or can moving the pore closer to a contact or
making it larger give much more? This script scans the pore position and radius with the
coupled four-group solver and finds the best single-pore design at L = 30 nm (the size optimum)
and L = 100 nm (the reference size). Together with the size scan and the bias law it gives the
design statement of the paper: an upper estimate of what a single circular pore can do.

It also generates the G8c mesh level that extends the size scan (p6_sizemap) to L = 500 nm.

GEOMETRY AND MESHES
-------------------
Unit cell [0, L] x [0, L], thermalising contacts at x = 0 (hot in forward bias) and x = L,
periodic in y, one circular pore of radius r centred at (x_p, L/2). By mirror symmetry
R(1 - x_p) = -R(x_p), so only x_p <= 0.5 is scanned (x_p = 0.5 is the R = 0 control).
Meshes: the frozen Phase 38 Gmsh recipe (OCC cut, Frontal-Delaunay, Distance+Threshold field,
DistMin 0.02, DistMax 0.20) with the pore radius as a parameter (frozen value 0.18; the selftest
proves the copy reproduces the frozen routine exactly for r = 0.18). Scan level: G6c sizing
(hwall 0.0035, hfar 0.0175); the best designs are recomputed with G7c sizing and extrapolated
to h -> 0 at first order (the order measured in Stage 0b).

PRE-REGISTERED (fixed 11 Nov 2026, before any scan was run)
  grid      radii 0.10, 0.14, 0.18, 0.22, 0.26, 0.30 (porosity 3-28 %); centres 0.15-0.50 in steps
            of 0.05 with a gap of at least 0.04 L between pore and contact; L = 30 and 100 nm.
  C1        every x_p = 0.5 control has |R| <= 0.002 % (mesh-asymmetry level).
  D         design result at each L: the grid maximum of R (G6c sizing); its top 3 designs are
            recomputed with G7c sizing; R_inf = two-point first-order extrapolation G6c -> G7c.
            Reported with the channel split and the conductance suppression S (the price paid).

SUBCOMMANDS
  selftest   recipe check, custom-radius mesh validity, mirror sign, centred control (~1 min)
  mesh-g8c   writes work/meshes/G8c/left_direct_mesh.npz (frozen recipe, hwall 0.00175, hfar 0.00875)
  scan       R(x_p, r) for one cell size (optionally a subset of radii -> parallel processes)
  verify     G7c recomputation + channel split of the top designs
  summary    tables, rule C1, design statement, Fig_design (140 mm, 300 dpi)

Prepared with Claude for O. Soubai, 11 Nov 2026. Every number comes from running it.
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
import p6_adjoint as pa                                       # noqa: E402
import p6_sizemap as sm                                       # noqa: E402

WORK = BASE / 'work' / 'design'
MESHES = BASE / 'work' / 'meshes'
SPEC = {'G3': (0.010, 0.05), 'G6c': (0.0035, 0.0175), 'G7c': (0.0025, 0.0125), 'G8c': (0.00175, 0.00875)}
DISTFAR = 0.20
RADII = [0.10, 0.14, 0.18, 0.22, 0.26, 0.30]
CENTRES = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
MIN_GAP = 0.04
REFERENCE = (0.35, 0.18)


def ok(flag):
    return 'PASS' if flag else 'FAIL'


# ========================================================================================
# 1. meshes
# ========================================================================================
def mesh_design(center_x, radius, hwall, hfar, distfar=DISTFAR, seed=2026):
    """Copy of the frozen Phase 38 mesh_direct() with the pore radius as a parameter."""
    import gmsh
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for k, v in [('Mesh.MeshSizeFromPoints', 0), ('Mesh.MeshSizeFromCurvature', 0),
                     ('Mesh.MeshSizeExtendFromBoundary', 0), ('Mesh.ElementOrder', 1),
                     ('Mesh.RandomFactor', 0), ('Mesh.RandomSeed', seed), ('Mesh.Algorithm', 6)]:
            gmsh.option.setNumber(k, v)
        gmsh.model.add('p6_design')
        square = gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)
        pore = gmsh.model.occ.addDisk(center_x, .5, 0, radius, radius)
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
        tri = np.array([[mapping[int(j)] for j in t] for t in np.asarray(node_list[0], int).reshape(-1, 3)], int)
        return nodes, tri
    finally:
        gmsh.finalize()


def check_design_mesh(nodes, tri, center_x, radius):
    """Area and wall-position checks with the actual radius (frozen acceptance limits)."""
    p = nodes[tri]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) -
                        (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    exact = 1 - math.pi * radius ** 2
    err_area = 100 * abs(area.sum() - exact) / exact
    # wall nodes = nodes of boundary edges (edges used by one triangle) that are not on the square
    edges = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, count = np.unique(edges, axis=0, return_counts=True)
    bnd = uniq[count == 1]
    xy = nodes[bnd]                                            # (nb, 2 nodes, 2 coords)
    on_square = np.zeros(len(bnd), bool)
    for k, val in ((0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0)):
        on_square |= np.all(np.abs(xy[:, :, k] - val) < 1e-9, axis=1)
    wall_nodes = np.unique(bnd[~on_square])
    rr = np.hypot(nodes[wall_nodes, 0] - center_x, nodes[wall_nodes, 1] - 0.5)
    wall = wall_nodes
    radial = float(np.max(np.abs(rr - radius))) if len(wall_nodes) else 1.0
    good = err_area <= 0.3 and radial <= 0.005 and len(wall) > 0
    return good, dict(triangles=int(len(tri)), solid_area_error_percent=err_area,
                      radial_wall_error=radial, wall_nodes=int(len(wall)))


def design_mesh(level, center_x, radius):
    out = MESHES / 'design' / level / f'x{center_x:.2f}_r{radius:.2f}_mesh.npz'
    if out.exists():
        with np.load(out, allow_pickle=False) as f:
            return f['nodes'].copy(), f['triangles'].copy()
    hw, hf = SPEC[level]
    nodes, tri = mesh_design(center_x, radius, hw, hf)
    good, info = check_design_mesh(nodes, tri, center_x, radius)
    if not good:
        raise RuntimeError(f'mesh refused: x={center_x}, r={radius}, {info}')
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, nodes=nodes, triangles=tri)
    return nodes, tri


def grid():
    return [(x, r) for r in RADII for x in CENTRES if x - r >= MIN_GAP - 1e-12]


# ========================================================================================
# 2. selftest
# ========================================================================================
def cmd_selftest(args):
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    print('=' * 78)
    print('SELFTEST p6_design   python', sys.version.split()[0], ' numpy', np.__version__)
    print('=' * 78)
    print('\nT0  frozen sources and material')
    if not pa.check_frozen():
        return 1
    all_ok = True
    hw, hf = SPEC['G3']
    print('\nT1  recipe with r = 0.18 = frozen Phase 38 mesh_direct (G3 sizing, x = 0.35)')
    mine = mesh_design(0.35, 0.18, hw, hf)
    frozen = p38.mesh_direct(0.35, hwall=hw, hfar=hf, distfar=DISTFAR)[:2]
    t1 = np.array_equal(mine[0], frozen[0]) and np.array_equal(mine[1], frozen[1])
    all_ok &= t1
    print(f'    {ok(t1)}  identical arrays ({len(mine[1])} triangles)')
    print('\nT2  custom radii give valid meshes (G3 sizing)')
    for x, r in ((0.15, 0.10), (0.35, 0.30)):
        good, info = check_design_mesh(*mesh_design(x, r, hw, hf), x, r)
        all_ok &= good
        print(f'    {ok(good)}  x = {x}, r = {r}: {info["triangles"]} triangles, area error '
              f'{info["solid_area_error_percent"]:.4f} %, wall error {info["radial_wall_error"]:.1e}')
    print('\nT3  mirror sign with a custom radius (r = 0.26, G3 sizing, L = 100 nm)')
    m = mesh_design(0.30, 0.26, hw, hf)
    a = sm.solve_size(*m, 100.0, channels=False)
    b = sm.solve_size(*p38.exact_reflection(*m), 100.0, channels=False)
    t3 = abs(a['R'] + b['R']) <= 1e-8 * abs(a['R'])
    all_ok &= t3
    print(f'    {ok(t3)}  R(x = 0.30) = {a["R"]:+.9f} %   R(mirror) = {b["R"]:+.9f} %')
    print('\nT4  centred pore, r = 0.26 (G3 sizing): |R| small (mesh asymmetry only)')
    c = sm.solve_size(*mesh_design(0.50, 0.26, hw, hf), 100.0, channels=False)
    t4 = abs(c['R']) <= 0.01
    all_ok &= t4
    print(f'    {ok(t4)}  R = {c["R"]:+.6f} %  (vs off-centre {a["R"]:+.6f} %; limit 0.01 % on this coarse mesh)')
    print('\n' + '=' * 78)
    print('SELFTEST', 'ALL PASSED' if all_ok else 'FAILED  (send me the whole output)')
    print('=' * 78)
    return 0 if all_ok else 1


# ========================================================================================
# 3. G8c mesh for the size scan
# ========================================================================================
def cmd_mesh_g8c(args):
    import Paper6_Phase38_Direct_Gmsh_Research as p38
    out = MESHES / 'G8c' / 'left_direct_mesh.npz'
    if out.exists():
        print(f'already there: {out}')
        return 0
    hw, hf = SPEC['G8c']
    t1 = time.monotonic()
    nodes, tri, _ = p38.mesh_direct(0.35, hwall=hw, hfar=hf, distfar=DISTFAR)
    info = p38.mesh_checks(nodes, tri, 0.35)
    good = info['solid_area_error_percent'] <= .3 and info['radial_wall_vertex_error'] <= .005
    if not good:
        print('G8c mesh REFUSED:', info)
        return 3
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, nodes=nodes, triangles=tri)
    print(f'G8c: {len(tri)} triangles, {info["pore_edges"]} wall edges, area error '
          f'{info["solid_area_error_percent"]:.5f} %  [{time.monotonic() - t1:.1f} s]  -> {out}')
    return 0


# ========================================================================================
# 4. scan and verify
# ========================================================================================
def scan_file(L, r):
    return WORK / f'scan_L{L:g}_r{r:.2f}.json'


def load_scan():
    out = []
    for p in sorted(WORK.glob('scan_L*.json')):
        out += json.loads(p.read_text())
    return out


def cmd_scan(args):
    WORK.mkdir(parents=True, exist_ok=True)
    if not pa.check_frozen():
        return 1
    radii = args.radii or RADII
    for r in radii:
        f = scan_file(args.L, r)
        rows = json.loads(f.read_text()) if f.exists() else []
        done = {round(x['x_p'], 4) for x in rows}
        for x, rr in grid():
            if abs(rr - r) > 1e-9 or round(x, 4) in done:
                continue
            t1 = time.monotonic()
            nodes, tri = design_mesh('G6c', x, r)
            res = sm.solve_size(nodes, tri, float(args.L), channels=False)
            row = dict(L_nm=float(args.L), x_p=x, r=r, porosity=math.pi * r * r, level='G6c',
                       triangles=int(len(tri)), seconds=round(time.monotonic() - t1, 1),
                       **{k: res[k] for k in ('R', 'R_2nd', 'kF', 'kR', 'S', 'h', 'converged')})
            rows.append(row)
            f.write_text(json.dumps(sorted(rows, key=lambda q: q['x_p']), indent=2))
            print(f'L = {args.L:g} nm  r = {r:.2f}  x_p = {x:.2f}  R {row["R"]:+.6f} %  S {row["S"]:.4f}  '
                  f'[{row["seconds"]} s]', flush=True)
    print(f'\nWritten: {WORK}/scan_L{args.L:g}_r*.json')
    return 0


def cmd_verify(args):
    WORK.mkdir(parents=True, exist_ok=True)
    scan = load_scan()
    for L in args.L:
        cand = sorted([s for s in scan if s['L_nm'] == float(L)], key=lambda s: -s['R'])[:args.top]
        ref = [s for s in scan if s['L_nm'] == float(L) and abs(s['x_p'] - REFERENCE[0]) < 1e-9
               and abs(s['r'] - REFERENCE[1]) < 1e-9]
        f = WORK / f'verify_L{L:g}.json'
        rows = json.loads(f.read_text()) if f.exists() else []
        done = {(round(q['x_p'], 4), round(q['r'], 4)) for q in rows}
        for s in cand + ref:
            key = (round(s['x_p'], 4), round(s['r'], 4))
            if key in done:
                continue
            t1 = time.monotonic()
            res7 = sm.solve_size(*design_mesh('G7c', s['x_p'], s['r']), float(L), channels=True)
            h6, h7 = s['h'], res7['h']
            Rinf = res7['R'] + (res7['R'] - s['R']) * h7 / (h6 - h7)        # first-order, two points
            row = dict(L_nm=float(L), x_p=s['x_p'], r=s['r'], R_G6c=s['R'], R_G7c=res7['R'], R_inf=Rinf,
                       S_G7c=res7['S'], MFP_share=100 * res7['R_lambda_only'] / res7['R_2nd'],
                       C_share=100 * res7['R_C_only'] / res7['R_2nd'],
                       group_shares=[100 * res7[f'R_lambda_g{g}'] / res7['R_lambda_only'] for g in (1, 2, 3, 4)],
                       reference=bool(key == (round(REFERENCE[0], 4), round(REFERENCE[1], 4))),
                       seconds=round(time.monotonic() - t1, 1))
            rows.append(row)
            done.add(key)
            f.write_text(json.dumps(rows, indent=2))
            print(f'L = {L:g} nm  x_p = {s["x_p"]:.2f}  r = {s["r"]:.2f}:  R G6c {s["R"]:+.6f}  G7c {res7["R"]:+.6f}  '
                  f'-> h->0 {Rinf:+.6f} %  (MFP {row["MFP_share"]:.1f} %, C {row["C_share"]:.1f} %, S {res7["S"]:.4f})  '
                  f'[{row["seconds"]} s]', flush=True)
    return 0


# ========================================================================================
# 5. summary
# ========================================================================================
def cmd_summary(args):
    scan = load_scan()
    if not scan:
        print('no scan results yet')
        return 1
    summary = {}
    Ls = sorted({s['L_nm'] for s in scan})
    allc1 = True
    for L in Ls:
        sub = [s for s in scan if s['L_nm'] == L]
        print('=' * 96)
        print(f'R (%) at L = {L:g} nm, 310/290 K, G6c sizing (rows: radius r/L; columns: pore centre x_p/L)')
        print('=' * 96)
        print(f'{"r":>6s} {"phi %":>6s} ' + ' '.join(f'{x:>9.2f}' for x in CENTRES))
        for r in RADII:
            row = {round(s['x_p'], 2): s for s in sub if abs(s['r'] - r) < 1e-9}
            print(f'{r:6.2f} {100 * math.pi * r * r:6.1f} ' +
                  ' '.join(f'{row[round(x, 2)]["R"]:+9.5f}' if round(x, 2) in row else f'{"":>9s}' for x in CENTRES))
        ctrl = [s for s in sub if abs(s['x_p'] - 0.5) < 1e-9]
        c1 = all(abs(s['R']) <= 0.002 for s in ctrl)
        allc1 &= c1
        print(f'\nC1  centred controls (x_p = 0.5): ' + ', '.join(f'r={s["r"]:.2f}: {s["R"]:+.5f}' for s in ctrl) +
              f'  -> {ok(c1)} (|R| <= 0.002 %)')
        best = max(sub, key=lambda s: s['R'])
        print(f'Grid maximum: R = {best["R"]:+.5f} % at x_p = {best["x_p"]:.2f}, r = {best["r"]:.2f} '
              f'(porosity {100 * best["porosity"]:.1f} %, S {best["S"]:.4f})')
        if best['x_p'] - best['r'] <= MIN_GAP + 0.05 + 1e-9:
            print(f'    note: the maximum lies at (or next to) the smallest allowed gap between pore and hot '
                  f'contact ({best["x_p"] - best["r"]:.2f} L; minimum {MIN_GAP} L) -> R keeps rising as the pore '
                  f'approaches the contact; this is a grid maximum, not an interior optimum.')
        refs = [s for s in sub if abs(s['x_p'] - REFERENCE[0]) < 1e-9 and abs(s['r'] - REFERENCE[1]) < 1e-9]
        if refs:
            print(f'Reference design (0.35, 0.18): R = {refs[0]["R"]:+.5f} %, S {refs[0]["S"]:.4f}  '
                  f'-> best / reference = {best["R"] / refs[0]["R"]:.2f}')
        vf = WORK / f'verify_L{L:g}.json'
        ver = json.loads(vf.read_text()) if vf.exists() else []
        if ver:
            print('\nD   verification (G7c sizing) and h -> 0 (first order, G6c -> G7c):')
            for v in sorted(ver, key=lambda q: -q['R_inf']):
                tag = '  (reference design)' if v['reference'] else ''
                print(f'    x_p {v["x_p"]:.2f}  r {v["r"]:.2f}:  G6c {v["R_G6c"]:+.5f}  G7c {v["R_G7c"]:+.5f}  '
                      f'h->0 {v["R_inf"]:+.5f} %   MFP {v["MFP_share"]:.1f} %  C {v["C_share"]:.1f} %  '
                      f'groups ' + '/'.join(f'{g:.0f}' for g in v['group_shares']) + f'  S {v["S_G7c"]:.4f}{tag}')
        summary[f'L{L:g}'] = dict(best=best, reference=refs[0] if refs else None, verify=ver, C1=c1)
    print('\n' + '=' * 96)
    tops = [max(json.loads((WORK / f'verify_L{L:g}.json').read_text()), key=lambda q: q['R_inf'])
            for L in Ls if (WORK / f'verify_L{L:g}.json').exists()]
    if tops:
        t = max(tops, key=lambda q: q['R_inf'])
        print(f'DESIGN STATEMENT: best single circular pore on the grid: R = {t["R_inf"]:.3f} % (h -> 0) at '
              f'L = {t["L_nm"]:g} nm, x_p = {t["x_p"]:.2f} L, r = {t["r"]:.2f} L, for 310/290 K; '
              f'with R proportional to the bias, R = {t["R_inf"] / 20:.4f} % per kelvin of bias.')
        summary['design_statement'] = t
    print(f'C1 overall: {ok(allc1)}')
    (WORK / 'design_summary.json').write_text(json.dumps(summary, indent=2))
    make_figure(scan, Ls, WORK)
    print(f'\nWritten in {WORK}: design_summary.json, Fig_design.pdf/.png')
    return 0


def make_figure(scan, Ls, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5,
                         'ytick.labelsize': 7.5, 'legend.fontsize': 6.6, 'pdf.fonttype': 42})
    mm = 1 / 25.4
    fig, ax = plt.subplots(1, len(Ls), figsize=(140 * mm, 60 * mm), layout='constrained', squeeze=False)
    cmap = plt.get_cmap('viridis')
    for i, L in enumerate(Ls):
        a = ax[0, i]
        for j, r in enumerate(RADII):
            rr = sorted([s for s in scan if s['L_nm'] == L and abs(s['r'] - r) < 1e-9], key=lambda s: s['x_p'])
            if rr:
                a.plot([s['x_p'] for s in rr], [s['R'] for s in rr], 'o-', ms=2.5, lw=0.9,
                       color=cmap(0.85 * j / (len(RADII) - 1)), label=f'$r$ = {r:.2f}$L$')
        ref = [s for s in scan if s['L_nm'] == L and abs(s['x_p'] - REFERENCE[0]) < 1e-9
               and abs(s['r'] - REFERENCE[1]) < 1e-9]
        if ref:
            a.plot([ref[0]['x_p']], [ref[0]['R']], '*', ms=8, mfc='none', mec='#b45309', mew=1.1,
                   label='reference design')
        vf = out / f'verify_L{L:g}.json'
        if vf.exists():
            ver = json.loads(vf.read_text())
            a.plot([v['x_p'] for v in ver], [v['R_inf'] for v in ver], 'D', ms=3.5, mfc='none', mec='k',
                   mew=0.8, label='$h\\to0$ (verified)')
        a.axhline(0, color='0.7', lw=0.5)
        a.set_xlabel('pore centre $x_p/L$ (hot contact at 0)')
        a.set_ylabel('$R$ (%)')
        a.set_title(f'({"ab"[i]}) $L$ = {L:g} nm, 310/290 K', loc='left', fontsize=8)
        if i == len(Ls) - 1:
            a.legend(frameon=False, loc='upper right')
    fig.savefig(out / 'Fig_design.pdf', dpi=600)
    fig.savefig(out / 'Fig_design.png', dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description='Paper 6 Stage 3: single-pore design scan (+ G8c mesh).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('selftest')
    sub.add_parser('mesh-g8c')
    s = sub.add_parser('scan')
    s.add_argument('--L', type=float, required=True)
    s.add_argument('--radii', nargs='*', type=float, default=None)
    v = sub.add_parser('verify')
    v.add_argument('--L', nargs='+', type=float, default=[30.0, 100.0])
    v.add_argument('--top', type=int, default=3)
    sub.add_parser('summary')
    a = ap.parse_args()
    return {'selftest': cmd_selftest, 'mesh-g8c': cmd_mesh_g8c, 'scan': cmd_scan,
            'verify': cmd_verify, 'summary': cmd_summary}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
