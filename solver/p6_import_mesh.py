#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_import_mesh.py  --  use YOUR Stage 0 mesh in p6_tempmap on a machine whose Gmsh builds another one
=====================================================================================================

WHY
---
Phase B of the temperature map (level G7c) must run on the SAME G7c mesh as Stage 0 and the size
scan, so that the 300 K row can be compared with the size scan value by value (rule X).
On MARWAN, Gmsh 4.13.1 builds a G7c mesh with 38,780 triangles instead of the 38,782 of Stage 0
(job 533107, 14 Nov 2026): the mesher is sensitive to the processor at this resolution. The
job stopped at its mesh check, as designed. This script does not generate anything. It copies
the Stage 0 mesh that you archived (p6_G7c_results.zip, from the AWS run of 10 Nov 2026) into
the place where p6_tempmap.py looks for its meshes.

USAGE (in the p6_tempmap folder, with the p6_env environment active)
    python p6_import_mesh.py ../p6_G7c_results.zip
The argument can be the zip, a folder, or the file left_direct_mesh.npz itself.

CHECKS (fixed 16 Nov 2026; the mesh is installed only if I1, I3 and one of I2/I4 pass)
  I1  the mesh has the Stage 0 number of triangles (G7c: 38,782)
  I2  its content hash equals the one written in the Stage 0 manifest.json stored next to it
      (your own record from the day the mesh was made)
  I3  geometry: the frozen checks of p6_design.check_design_mesh for the reference design
      (pore centre 0.35 L, radius 0.18 L)
  I4  its content hash equals the hash of the mesh regenerated independently with the
      same recipe (adeee36c...); information if I2 passes, sufficient if no manifest is found

WHAT IT WRITES
  work/meshes/design/<level>/x0.35_r0.18_mesh.npz
  This REPLACES the mesh that Gmsh generated on this machine; that file is first renamed to
  x0.35_r0.18_mesh_local_gmsh.npz and is not used any more.

Prepared for O. Soubai, 16 Nov 2026.
"""

import argparse
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))

STAGE0_TRIANGLES = {'G5c': 9875, 'G6c': 19995, 'G7c': 38782}
REFERENCE_MESH_CONTENT_SHA256 = {'G7c': 'adeee36c432a2e13863e13e78f8afc0da6a318f611e9b0d39fffeb33026bf1e4'}
REFERENCE = (0.35, 0.18)


def ok(flag):
    return 'PASS' if flag else 'FAIL'


def content_sha256(nodes, tri):
    """Same definition as p6_meshfamily.py: sha256 of nodes.tobytes() + triangles.tobytes()."""
    return hashlib.sha256(nodes.tobytes() + tri.tobytes()).hexdigest()


def read_npz(data):
    with np.load(io.BytesIO(data), allow_pickle=False) as f:
        return f['nodes'].copy(), f['triangles'].copy()


def find_in_zip(path, level):
    """(description, mesh bytes, manifest dict or None) from a results zip."""
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        hits = [n for n in names if n.endswith(f'{level}/left_direct_mesh.npz')]
        if not hits:
            npz = [n for n in names if n.endswith('.npz')][:15]
            raise FileNotFoundError(f'no {level}/left_direct_mesh.npz in {path}. Mesh-like files found: {npz}')
        member = sorted(hits, key=len)[0]
        man_name = member.rsplit('/', 1)[0] + '/manifest.json'
        manifest = json.loads(z.read(man_name)) if man_name in names else None
        return f'{path} :: {member}', z.read(member), manifest


def find_source(src, level):
    src = Path(src)
    if src.is_file() and zipfile.is_zipfile(src) and src.suffix.lower() == '.zip':
        return find_in_zip(src, level)
    if src.is_dir():
        hits = sorted(src.rglob(f'{level}/left_direct_mesh.npz'), key=lambda p: len(str(p)))
        if not hits:
            raise FileNotFoundError(f'no {level}/left_direct_mesh.npz under {src}')
        src = hits[0]
    if not src.is_file():
        raise FileNotFoundError(f'{src} not found')
    man = src.parent / 'manifest.json'
    return str(src), src.read_bytes(), json.loads(man.read_text()) if man.exists() else None


def main():
    ap = argparse.ArgumentParser(description='Install the archived Stage 0 mesh for p6_tempmap.py.')
    ap.add_argument('source', help='p6_G7c_results.zip, a folder, or left_direct_mesh.npz')
    ap.add_argument('--level', default='G7c', choices=sorted(STAGE0_TRIANGLES))
    a = ap.parse_args()
    level = a.level
    print('=' * 92)
    print(f'Import of the Stage 0 {level} mesh of the reference design')
    print('=' * 92)
    try:
        where, data, manifest = find_source(a.source, level)
    except (FileNotFoundError, zipfile.BadZipFile, KeyError) as exc:
        print(f'STOPPED: {exc}')
        return 1
    print(f'source: {where}')
    nodes, tri = read_npz(data)
    chash = content_sha256(nodes, tri)
    print(f'        {len(nodes)} nodes, {len(tri)} triangles, content sha256 {chash}')

    i1 = len(tri) == STAGE0_TRIANGLES[level]
    print(f'I1  {ok(i1)}  triangles {len(tri)} (Stage 0: {STAGE0_TRIANGLES[level]})')

    i2 = None
    if manifest is not None:
        rec = manifest.get('geometries', {}).get('left_direct', {})
        i2 = rec.get('content_sha256') == chash and rec.get('triangles') == len(tri)
        print(f'I2  {ok(i2)}  content hash against the Stage 0 manifest '
              f'(level {manifest.get("level")}, created {manifest.get("created_utc")}, '
              f'Gmsh {manifest.get("gmsh_version")})')
    else:
        print('I2  -     no manifest.json next to the mesh')

    import p6_design as pd                                    # frozen geometry checks (no Gmsh needed)
    i3, info = pd.check_design_mesh(nodes, tri, REFERENCE[0], REFERENCE[1])
    shown = ', '.join(f'{k} {float(v):.3g}' for k, v in info.items()) if isinstance(info, dict) else str(info)
    print(f'I3  {ok(i3)}  geometry of the reference design ({shown})')

    i4 = chash == REFERENCE_MESH_CONTENT_SHA256.get(level)
    print(f'I4  {"PASS" if i4 else "different"}  content hash against the independently regenerated '
          f'mesh ({REFERENCE_MESH_CONTENT_SHA256.get(level, "-")[:16]}...)')

    good = i1 and i3 and (i2 is True or (i2 is None and i4))
    if not good:
        print('\nNOT INSTALLED. Review checks I1 through I4 above.')
        return 1

    out = BASE / 'work' / 'meshes' / 'design' / level / f'x{REFERENCE[0]:.2f}_r{REFERENCE[1]:.2f}_mesh.npz'
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        with np.load(out, allow_pickle=False) as f:
            old_n, old_hash = len(f['triangles']), content_sha256(f['nodes'], f['triangles'])
        if old_hash == chash:
            print(f'\nThe mesh in {out} is already this Stage 0 mesh. Nothing to do.')
            return 0
        backup = out.with_name(out.stem + '_local_gmsh.npz')
        out.replace(backup)
        print(f'\nreplaced: the mesh generated on this machine ({old_n} triangles) was renamed to {backup.name}')
    tmp = out.with_name(out.stem + '_import_tmp.npz')
    np.savez_compressed(tmp, nodes=nodes, triangles=tri)
    tmp.replace(out)
    with np.load(out, allow_pickle=False) as f:               # read back: the installed file is the Stage 0 mesh
        back = content_sha256(f['nodes'], f['triangles']) == chash
    print(f'installed: {out}   (read back {ok(back)})')
    print('\nMESH IMPORTED' if back else '\nREAD-BACK FAILED. Check the installed mesh before continuing.')
    print('Next:  python p6_tempmap.py meshes      (must end with MESHES READY)')
    return 0 if back else 1


if __name__ == '__main__':
    sys.exit(main())
