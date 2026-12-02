#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_strip.py  --  Paper 6, pore arrangements: strip cells with several pores (geometry + meshes)
=================================================================================================

WHY
    Every Paper 6 calculation so far uses a SQUARE cell (side L) with ONE pore. The frozen geometry
    routine (Paper6_Phase28 geometry / Phase29 extended_geometry) is written for the unit square:
    contacts at x = 0 and x = 1, periodic seam y = 0 <-> y = 1, contact length 1, seam length 1.
    Pore arrangements (several pores in series, staggered columns, the published structures of
    Chakraborty et al. 2019) need a RECTANGULAR cell Lx x Ly (periodic in y) and pores that may cut
    the periodic seam.

WHAT THIS MODULE DOES (nothing frozen is edited)
    1. strip_geometry(nodes, tri, H) and strip_extended_geometry(nodes, tri, H): the frozen routines
       copied line for line, with three changes only:
         - the top of the cell is y = H (H = Ly/Lx; the mesh is in units of Lx, contacts x = 0, 1);
         - the contact length must be H, and the periodic seam must pair the SOLID part of y = 0
           with the SOLID part of y = H (pores may cut the seam: the cut arcs are pore wall);
         - periodic faces are recorded by index (the frozen code recognised them by cell position,
           which only works for H = 1); their partner offset is (0, H).
       With H = 1 and no pore on the seam they return EXACTLY the frozen dictionaries (rule T1).
    2. install(H) / uninstall(): puts strip_extended_geometry inside Phase31 (the only place the
       solver reads the geometry: Phase38.make_model -> Phase31.build_mesh -> extended_geometry), the
       same way p6_fastsolve installs its solver. Everything downstream (transport operator, diffuse
       pore walls, contacts, current, Newton, second order, adjoint, Schur solver) is the frozen code.
       The current integrates the heat flux over a contact of length H, so the solver's k equals
       H * kappa_eff: kappa_eff = k / H. R is a ratio and needs no change.
    3. strip_mesh(...): Gmsh OCC mesh of the rectangle minus the pores, with the Stage 0 sizing rule
       (Distance field from the pore walls, Threshold hwall -> hfar between dmin and dmax) given in
       NANOMETRES, so that every pore of an arrangement is meshed like the production pore at
       L = 100 nm. Optional bulk coarsening far from every pore AND from both contacts:
       size = F_wall + F_bulk - hfar, where F_bulk grows hfar -> hbulk between dbulk0 and dbulk1.
    4. check_strip_mesh(...): solid area against the exact value, wall nodes on their circles,
       seam solid lengths equal at y = 0 and y = H, contact lengths equal to H.

Prepared with Claude for O. Soubai, 27 November 2026.
"""

import math
from collections import defaultdict

import numpy as np

import Paper6_Phase31_Local_FCT_Prototype as p31
import Paper6_Phase29_Unstructured_Reconstruction as p29

_FROZEN_EXT = p31.extended_geometry          # the frozen function, restored by uninstall()
STATE = dict(H=None)


# =====================================================================================================
# 1. geometry (copies of the frozen Phase28 geometry and Phase29 extended_geometry, with height H)
# =====================================================================================================
def strip_geometry(nodes, triangles, H, tol=1e-8):
    nodes = np.asarray(nodes, float)
    triangles = np.asarray(triangles, int)
    cell_nodes = nodes[triangles]
    centers = cell_nodes.mean(axis=1)
    vec1 = cell_nodes[:, 1] - cell_nodes[:, 0]
    vec2 = cell_nodes[:, 2] - cell_nodes[:, 0]
    area = 0.5 * np.abs(vec1[:, 0] * vec2[:, 1] - vec1[:, 1] * vec2[:, 0])
    if np.min(area) < 1e-15:
        raise ValueError('Degenerate triangle')
    conn = defaultdict(list)
    for c, t in enumerate(triangles):
        for ia, ib in ((0, 1), (1, 2), (2, 0)):
            aa, bb = int(t[ia]), int(t[ib])
            key = tuple(sorted((aa, bb)))
            p = nodes[aa]
            q = nodes[bb]
            tang = q - p
            L = float(np.linalg.norm(tang))
            N = np.array([tang[1], -tang[0]])
            if np.dot(N, (p + q) / 2 - centers[c]) < 0:
                N = -N
            if np.dot(N, (p + q) / 2 - centers[c]) <= -1e-10:
                raise ValueError('Normal not outward')
            conn[key].append((c, N, L, p, q))
    faces = []
    bc = {'left': [], 'right': [], 'bottom': [], 'top': [], 'pore': []}
    for key, adj in conn.items():
        if len(adj) == 2:
            a, Na, L, _, _ = adj[0]
            b, Nb, L2, _, _ = adj[1]
            if np.linalg.norm(Na + Nb) > 1e-9:
                raise ValueError('Internal normal mismatch')
            faces.append((a, b, Na))
            continue
        if len(adj) != 1:
            raise ValueError('Nonmanifold edge')
        c, N, L, p, q = adj[0]
        xs = (p[0], q[0])
        ys = (p[1], q[1])
        if max(abs(xs[0]), abs(xs[1])) < tol:
            side = 'left'
        elif max(abs(xs[0] - 1), abs(xs[1] - 1)) < tol:
            side = 'right'
        elif max(abs(ys[0]), abs(ys[1])) < tol:
            side = 'bottom'
        elif max(abs(ys[0] - H), abs(ys[1] - H)) < tol:          # CHANGED: top at y = H
            side = 'top'
        else:
            side = 'pore'
        bc[side].append((c, N, L, p, q))
    # Flux-unique, conservative nonmatching periodic seam y = 0 -> y = H (same algorithm as frozen)
    bottom = sorted([(min(p[0], q[0]), max(p[0], q[0]), c) for c, N, L, p, q in bc['bottom']])
    top = sorted([(min(p[0], q[0]), max(p[0], q[0]), c) for c, N, L, p, q in bc['top']])
    periodic = []                                                 # CHANGED: indices of seam faces
    if bottom and top:
        i = j = 0
        span = 0.
        while i < len(bottom) and j < len(top):
            x0, x1, a = bottom[i]
            y0, y1, b = top[j]
            overlap = max(0., min(x1, y1) - max(x0, y0))
            if overlap > 1e-13:
                periodic.append(len(faces))
                faces.append((a, b, np.array([0., -overlap])))
                span += overlap
            if x1 <= y1 + 1e-12:
                i += 1
            if y1 <= x1 + 1e-12:
                j += 1
        solid_bottom = sum(z[2] for z in bc['bottom'])            # CHANGED: the solid seam length
        solid_top = sum(z[2] for z in bc['top'])                  # (1 without pores on the seam)
        if abs(solid_bottom - solid_top) > 1e-8:
            raise ValueError(f'Periodic seam: solid lengths differ {solid_bottom} {solid_top}')
        if abs(span - solid_bottom) > 1e-8:
            raise ValueError(f'Periodic seam lost length {span} of {solid_bottom}')
    elif bottom or top:
        raise ValueError('Missing periodic partner')
    for side in ('left', 'right'):
        aperture = sum(z[2] for z in bc[side])
        if abs(aperture - H) > 1e-8:                                 # CHANGED: contact length H
            raise ValueError(f'Contact {side} length wrong: {aperture}')
    pore_len = sum(z[2] for z in bc['pore'])
    return {'centers': centers, 'area': area, 'faces': faces, 'boundaries': bc,
            'total_solid_area': float(area.sum()), 'perimeter_pore': pore_len,
            'n_cells': len(area), 'n_internal_periodic_faces': len(faces),
            'n_wall_faces': len(bc['pore']), 'periodic_faces': periodic, 'H': float(H)}


def strip_extended_geometry(nodes, triangles, H=None):
    """Frozen Phase29 extended_geometry with the seam faces taken from strip_geometry (by index)
    and the periodic partner offset (0, H)."""
    if H is None:
        H = STATE['H']
    geo = strip_geometry(nodes, triangles, H)
    nds = np.asarray(nodes, float)
    tri = np.asarray(triangles, int)
    centers = geo['centers']
    faces = []
    seam = set(geo['periodic_faces'])
    for k, (a, b, N) in enumerate(geo['faces']):
        N = np.asarray(N, float)
        if k in seam:
            # periodic seam: two partner faces need not share vertices
            bot = []
            top = []
            for c, nn, length, p, q in geo['boundaries']['bottom']:
                if c == a:
                    bot.append((min(p[0], q[0]), max(p[0], q[0])))
            for c, nn, length, p, q in geo['boundaries']['top']:
                if c == b:
                    top.append((min(p[0], q[0]), max(p[0], q[0])))
            ov = [(max(x0, y0), min(x1, y1)) for x0, x1 in bot for y0, y1 in top if min(x1, y1) - max(x0, y0) > 1e-13]
            if not ov:
                raise ValueError('Periodic overlap missing')
            xmid = sum((lo + hi) * (hi - lo) / 2 for lo, hi in ov) / sum(hi - lo for lo, hi in ov)
            mid_a = np.array([xmid, 0.])
            mid_b = np.array([xmid, float(H)])
            # periodic row b is copied below row a
            d_ab = centers[b] - centers[a] - np.array([0., float(H)])
        else:
            shared = list(set(tri[a].tolist()) & set(tri[b].tolist()))
            if len(shared) != 2:
                raise ValueError(f'Unrecognized interior face {a},{b}')
            mid_a = mid_b = np.mean(nds[shared], axis=0)
            d_ab = centers[b] - centers[a]
        faces.append((a, b, N, mid_a, mid_b, d_ab))
    return geo, faces


def install(H):
    """Make the solver (Phase31.build_mesh) use the strip geometry of height H (units of Lx)."""
    STATE['H'] = float(H)
    p31.extended_geometry = lambda nodes, tri: strip_extended_geometry(nodes, tri, STATE['H'])


def uninstall():
    STATE['H'] = None
    p31.extended_geometry = _FROZEN_EXT


def same_geometry(g1, f1, g2, f2):
    """Exact comparison of two (geometry, extended faces) results; extra keys of the strip version
    ('periodic_faces', 'H') are ignored. Returns (identical, description of the first difference)."""
    for key in ('centers', 'area'):
        if not np.array_equal(g1[key], g2[key]):
            return False, key
    for key in ('total_solid_area', 'perimeter_pore', 'n_cells', 'n_internal_periodic_faces', 'n_wall_faces'):
        if g1[key] != g2[key]:
            return False, key
    if len(g1['faces']) != len(g2['faces']):
        return False, 'number of faces'
    for (a1, b1, n1), (a2, b2, n2) in zip(g1['faces'], g2['faces']):
        if a1 != a2 or b1 != b2 or not np.array_equal(n1, n2):
            return False, 'faces'
    for side in ('left', 'right', 'bottom', 'top', 'pore'):
        e1, e2 = g1['boundaries'][side], g2['boundaries'][side]
        if len(e1) != len(e2):
            return False, side
        for x1, x2 in zip(e1, e2):
            if x1[0] != x2[0] or x1[2] != x2[2] or any(not np.array_equal(u, v) for u, v in zip(x1[1:2] + x1[3:], x2[1:2] + x2[3:])):
                return False, side
    if len(f1) != len(f2):
        return False, 'extended faces'
    for t1, t2 in zip(f1, f2):
        if t1[0] != t2[0] or t1[1] != t2[1] or any(not np.array_equal(u, v) for u, v in zip(t1[2:], t2[2:])):
            return False, 'extended faces'
    return True, ''


# =====================================================================================================
# 2. meshes
# =====================================================================================================
def periodic_images(pores, H_nm):
    """Each pore plus its image shifted by -/+ H if it cuts y = H or y = 0 (circles in nm)."""
    out = []
    for (x, y, r) in pores:
        out.append((x, y, r))
        if y + r > H_nm:
            out.append((x, y - H_nm, r))
        if y - r < 0:
            out.append((x, y + H_nm, r))
    return out


def validate_pores(Lx_nm, H_nm, pores, min_gap_nm=1.0):
    """Pores inside 0 < x < Lx with a gap to both contacts, 0 <= y < H, no two pores (or images)
    closer than min_gap; the cell must stay connected along x (checked later by the mesh)."""
    for (x, y, r) in pores:
        if not (x - r >= min_gap_nm and x + r <= Lx_nm - min_gap_nm):
            raise ValueError(f'pore ({x}, {y}, {r}) too close to a contact')
        if not (0 <= y < H_nm):
            raise ValueError(f'pore centre y = {y} outside [0, H)')
        if 2 * r >= H_nm - min_gap_nm:
            raise ValueError('pore diameter not smaller than the period')
    allp = periodic_images(pores, H_nm)
    for i in range(len(allp)):
        for j in range(i + 1, len(allp)):
            xi, yi, ri = allp[i]
            xj, yj, rj = allp[j]
            if abs(abs(yi - yj) - H_nm) < 1e-9 and abs(xi - xj) < 1e-9:
                continue                                         # a pore and its own image
            if math.hypot(xi - xj, yi - yj) < ri + rj + min_gap_nm:
                raise ValueError(f'pores {allp[i]} and {allp[j]} closer than {min_gap_nm} nm')


def strip_mesh(Lx_nm, H_nm, pores, hwall_nm, hfar_nm, dmin_nm, dmax_nm, hbulk_nm=None, dbulk_nm=(40.0, 120.0),
               seed=2026):
    """Mesh (units of Lx) of [0, Lx] x [0, H] minus the pores (circles in nm, periodic images added).
    Sizing as Stage 0 (Threshold hwall -> hfar between dmin and dmax from the pore walls); with
    hbulk_nm the size then grows hfar -> hbulk between dbulk[0] and dbulk[1] from every pore wall and
    from both contacts. Returns nodes (n, 2) in units of Lx, triangles (m, 3), info."""
    import gmsh
    validate_pores(Lx_nm, H_nm, pores)
    circles = periodic_images(pores, H_nm)
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for k, v in [('Mesh.MeshSizeFromPoints', 0), ('Mesh.MeshSizeFromCurvature', 0),
                     ('Mesh.MeshSizeExtendFromBoundary', 0), ('Mesh.ElementOrder', 1),
                     ('Mesh.RandomFactor', 0), ('Mesh.RandomSeed', seed), ('Mesh.Algorithm', 6)]:
            gmsh.option.setNumber(k, v)
        gmsh.model.add('p6_strip')
        rect = gmsh.model.occ.addRectangle(0, 0, 0, Lx_nm, H_nm)
        disks = [(2, gmsh.model.occ.addDisk(x, y, 0, r, r)) for (x, y, r) in circles]
        objects, _ = gmsh.model.occ.cut([(2, rect)], disks, removeObject=True, removeTool=True)
        gmsh.model.occ.synchronize()
        if len(objects) != 1 or objects[0][0] != 2:
            raise RuntimeError(f'Unexpected Gmsh OCC surface difference: {objects}')
        edges = gmsh.model.getBoundary(objects, oriented=False, recursive=False)
        wall, contact = [], []
        eps = 1e-5 * max(Lx_nm, H_nm)        # OCC bounding boxes are padded by its tolerance (~1e-7)
        for dim, tag in edges:
            x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(dim, tag)
            vertical = abs(x1 - x0) < eps and (abs(x0) < eps or abs(x0 - Lx_nm) < eps)
            horizontal = abs(y1 - y0) < eps and (abs(y0) < eps or abs(y0 - H_nm) < eps)
            if vertical:
                contact.append(tag)
            elif not horizontal:
                wall.append(tag)
        if not wall:
            raise RuntimeError('no pore wall detected')
        f = gmsh.model.mesh.field
        f.add('Distance', 1)
        f.setNumbers(1, 'CurvesList', wall)
        f.setNumber(1, 'Sampling', 120)
        f.add('Threshold', 2)
        for name, val in [('InField', 1), ('SizeMin', hwall_nm), ('SizeMax', hfar_nm),
                          ('DistMin', dmin_nm), ('DistMax', dmax_nm)]:
            f.setNumber(2, name, val)
        if hbulk_nm is None:
            f.setAsBackgroundMesh(2)
        else:
            if dbulk_nm[0] < dmax_nm:
                raise ValueError('bulk coarsening must start beyond dmax')
            f.add('Distance', 3)
            f.setNumbers(3, 'CurvesList', wall + contact)
            f.setNumber(3, 'Sampling', 120)
            f.add('Threshold', 4)
            for name, val in [('InField', 3), ('SizeMin', hfar_nm), ('SizeMax', hbulk_nm),
                              ('DistMin', dbulk_nm[0]), ('DistMax', dbulk_nm[1])]:
                f.setNumber(4, name, val)
            f.add('MathEval', 5)
            f.setString(5, 'F', f'F2 + F4 - {hfar_nm!r}')
            f.setAsBackgroundMesh(5)
        gmsh.model.mesh.generate(2)
        tag, coords, _ = gmsh.model.mesh.getNodes()
        nodes = np.asarray(coords, float).reshape(-1, 3)[:, :2]
        types, _, node_list = gmsh.model.mesh.getElements(2)
        if set(types) != {2}:
            raise RuntimeError(f'Unexpected surface element types {types}')
        mapping = {int(t): i for i, t in enumerate(tag)}
        tri = np.array([[mapping[int(j)] for j in t] for t in np.asarray(node_list[0], int).reshape(-1, 3)], int)
    finally:
        gmsh.finalize()
    # nodes on the right contact and on the top: exact values after scaling (x = Lx/Lx = 1 exactly)
    nodes = nodes / float(Lx_nm)
    H = float(H_nm) / float(Lx_nm)
    nodes[np.abs(nodes[:, 0] - 1.0) < 1e-12, 0] = 1.0
    nodes[np.abs(nodes[:, 0]) < 1e-12, 0] = 0.0
    nodes[np.abs(nodes[:, 1] - H) < 1e-12, 1] = H
    nodes[np.abs(nodes[:, 1]) < 1e-12, 1] = 0.0
    info = dict(Lx_nm=float(Lx_nm), H_nm=float(H_nm), H=H, pores=[list(map(float, p)) for p in pores],
                hwall_nm=hwall_nm, hfar_nm=hfar_nm, dmin_nm=dmin_nm, dmax_nm=dmax_nm, hbulk_nm=hbulk_nm,
                dbulk_nm=list(dbulk_nm) if hbulk_nm else None, triangles=int(len(tri)), nodes=int(len(nodes)),
                gmsh=gmsh.__version__ if hasattr(gmsh, '__version__') else 'unknown')
    return nodes, tri, info


def check_strip_mesh(nodes, tri, Lx_nm, H_nm, pores):
    """Geometry acceptance (limits as the frozen check_design_mesh: area 0.3 %, wall 0.005 L at
    L = 100 nm, i.e. 0.5 nm): solid area, wall nodes on their circles, seam solid lengths equal,
    contact lengths H. Returns (good, info)."""
    H = H_nm / Lx_nm
    p = nodes[tri]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) -
                        (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    exact = (Lx_nm * H_nm - sum(math.pi * r * r for (_, _, r) in pores)) / Lx_nm ** 2
    err_area = 100 * abs(area.sum() - exact) / exact
    edges = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, count = np.unique(edges, axis=0, return_counts=True)
    bnd = uniq[count == 1]
    xy = nodes[bnd]
    on = {}
    for name, k, val in (('left', 0, 0.0), ('right', 0, 1.0), ('bottom', 1, 0.0), ('top', 1, H)):
        on[name] = np.all(np.abs(xy[:, :, k] - val) < 1e-9, axis=1)
    length = np.linalg.norm(xy[:, 1] - xy[:, 0], axis=1)
    lens = {k: float(length[v].sum()) for k, v in on.items()}
    is_wall = ~(on['left'] | on['right'] | on['bottom'] | on['top'])
    wn = np.unique(bnd[is_wall])
    circ = periodic_images(pores, H_nm)
    d = np.min(np.stack([np.abs(np.hypot(nodes[wn, 0] * Lx_nm - x, nodes[wn, 1] * Lx_nm - y) - r)
                         for (x, y, r) in circ]), axis=0) if len(wn) else np.array([1e9])
    radial_nm = float(d.max())
    chords = 0.0
    for (x, y, r) in circ:
        for yl in (0.0, H_nm):
            if abs(y - yl) < r:
                chords += 2 * math.sqrt(r * r - (y - yl) ** 2)
    seam_exact = (Lx_nm - chords / 2) / Lx_nm           # each cut counted once at y = 0 and once at H
    good = (err_area <= 0.3 and radial_nm <= 0.5 and abs(lens['left'] - H) < 1e-9 and abs(lens['right'] - H) < 1e-9
            and abs(lens['bottom'] - lens['top']) < 1e-8 and abs(lens['bottom'] - seam_exact) < 2e-3)
    return good, dict(triangles=int(len(tri)), solid_area_error_percent=err_area, wall_radial_error_nm=radial_nm,
                      contact_left=lens['left'], contact_right=lens['right'], seam_bottom=lens['bottom'],
                      seam_top=lens['top'], seam_exact=seam_exact, wall_nodes=int(len(wn)))


# =====================================================================================================
# 3. gray material with a prescribed mean-free-path law (the scattering model of a publication)
# =====================================================================================================
def gray_material_rows(base_zip, lam300_nm, exponent, csv_name):
    """One group: heat capacity C(T) = sum of the groups of base_zip (silicon), speed v = heat-
    capacity-weighted group speed of base_zip at 300 K, mean free path Lambda(T) = lam300 (T/300)^-n.
    The other columns follow the solver's definitions (tau = Lambda/v, W = C/tau, kappa = C v^2 tau/2).
    Returns the CSV text of the solver's material table (same columns as the base table)."""
    import io
    import zipfile
    with zipfile.ZipFile(base_zip) as z:
        txt = z.read(csv_name).decode()
    rec = np.genfromtxt(io.StringIO(txt), delimiter=',', names=True, encoding='utf8')
    header = txt.splitlines()[0]
    cols = header.split(',')
    Ts = sorted({int(t) for t in rec['temperature_K']})
    r300 = rec[rec['temperature_K'] == 300]
    v = float(np.sum(r300['C_J_m3K'] * r300['speed_eff_m_s']) / np.sum(r300['C_J_m3K']))
    lines = [header]
    for T in Ts:
        r = rec[rec['temperature_K'] == T]
        C = float(np.sum(r['C_J_m3K']))
        lam = lam300_nm * (T / 300.0) ** (-exponent)
        tau_ps = lam * 1e-9 / v * 1e12
        W = C / (tau_ps * 1e-12)
        k = C * v * v * tau_ps * 1e-12 / 2.0
        row = dict(temperature_K=T, group=1, n_modes=int(np.sum(r['n_modes'])), C_J_m3K=C, collision_W_J_m3K_s=W,
                   kappa_x_W_mK=k, tau_eff_ps=tau_ps, speed_eff_m_s=v, MFP_eff_nm=lam, kappa_share=1.0,
                   group_C_fraction=1.0, group_W_fraction=1.0, geometric_MFP_nm_diagnostic=lam, zero_tau_mode_count=0)
        lines.append(','.join(str(int(row[c])) if isinstance(row[c], int) else repr(float(row[c])) for c in cols))
    return '\n'.join(lines) + '\n', v


def write_gray_material(base_zip, lam300_nm, exponent, out_zip, csv_name, note=''):
    import json
    import zipfile
    text, v = gray_material_rows(base_zip, lam300_nm, exponent, csv_name)
    meta = dict(model='gray, prescribed MFP law', lam300_nm=lam300_nm, exponent=exponent, speed_m_s=v,
                heat_capacity='sum of the groups of ' + str(base_zip), note=note)
    with zipfile.ZipFile(out_zip, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr(zipfile.ZipInfo(csv_name, (2026, 11, 27, 0, 0, 0)), text)
        z.writestr(zipfile.ZipInfo('p6_groups_metadata.json', (2026, 11, 27, 0, 0, 0)), json.dumps(meta, indent=2))
    return out_zip
