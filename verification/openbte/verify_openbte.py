#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_openbte.py  --  check the archived OpenBTE cross-code comparisons (Table 1 of the paper)
===============================================================================================

WHAT IT DOES (read-only; OpenBTE itself is not run)
    1. Pore-free slab, 100 x 100 nm, four groups at 300 K, eight directions, 44 and 164 triangles
       (phase52/): checks the SHA-256 of the group material and of the frozen transport module against
       the run summary, checks that OpenBTE and the frozen solver used the SAME node and triangle arrays,
       recomputes the largest difference of the two collision-temperature fields and the difference of
       the contact conductivities, and prints the independent one-dimensional reference.
    2. Off-centre pore, 566 triangles, groupwise wall (phase54_porous/): replays the analysis script on
       the archived OpenBTE run (verify_and_plot_phase54.py) into a temporary folder and checks that the
       recomputed metrics are byte-identical to the stored ones.

USAGE
    python verify_openbte.py            (numpy and matplotlib; a few seconds)
"""
import hashlib
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S = HERE / 'phase52'                      # inputs and code of the slab comparison
R = S / 'results'                         # its results (OpenBTE and frozen solver fields)
P = HERE / 'phase54_porous'               # the porous comparison


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check(cond, msg):
    print(('PASS  ' if cond else 'FAIL  ') + msg)
    if not cond:
        sys.exit(1)


def slab():
    s = json.loads((R / 'phase52_summary.json').read_text())
    check(sha256(S / 'inputs/paper6_phase16_bulk_reduction_results.zip') == s['material_SHA256'],
          'slab: group material = the one recorded by the run (SHA-256)')
    check(sha256(S / 'code/Paper6_Phase28_Gmsh_Linear_BTE_FROZEN.py') == s['phase28_source_SHA256'],
          'slab: frozen transport module = the one recorded by the run (SHA-256)')
    frozen = (HERE.parents[1] / 'solver/src/Paper6_Phase28_Gmsh_Linear_BTE.py')
    if frozen.is_file():
        check(sha256(frozen) == s['phase28_source_SHA256'],
              'slab: it is the same file as solver/src/Paper6_Phase28_Gmsh_Linear_BTE.py')
    for c in s['cases']:
        step = 'mesh_25nm' if c['mesh_triangles'] == 44 else 'mesh_12.5nm'
        a = np.load(R / step / 'phase52_openbte_fields.npz', allow_pickle=False)
        b = np.load(R / step / 'phase52_paper6_linear_fields.npz', allow_pickle=False)
        same = np.array_equal(a['nodes_nm'], b['nodes_nm']) and np.array_equal(a['triangles'], b['triangles'])
        check(same and len(a['triangles']) == c['mesh_triangles'],
              f"slab, {c['mesh_triangles']} triangles: identical mesh arrays in both codes")
        dT = float(np.max(np.abs(a['collision_temperature_K'] - b['collision_temperature_K'])))
        check(np.isclose(dT, c['same_mesh_openbte_vs_phase28_collision_temp_Linf_K'], rtol=1e-5, atol=1e-12),
              f"slab, {c['mesh_triangles']} triangles: largest temperature difference {dT:.2e} K (recomputed)")
        kO, kP = c['openbte_kappa_cold_contact_W_mK'], c['frozen_phase28_kappa_W_mK']
        print(f"      conductivity: OpenBTE {kO:.9f}, this solver {kP:.9f} W/mK, "
              f"difference {100 * (kO / kP - 1):+.2e} %")
    ref = json.loads((R / 'independent_1d_reference.json').read_text())
    k1d = ref['kappa_left_W_mK']
    k164 = [c for c in s['cases'] if c['mesh_triangles'] == 164][0]['frozen_phase28_kappa_W_mK']
    print(f"      one-dimensional reference ({ref['cells']} cells, exact characteristics): {k1d:.6f} W/mK;"
          f" upwind on 164 triangles is {100 * (k164 / k1d - 1):.1f} % higher")


def porous():
    sys.path.insert(0, str(P))
    import verify_and_plot_phase54 as v                        # the analysis script of the run
    with tempfile.TemporaryDirectory() as tmp:
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()):
            v.main(str(P / 'Paper6_Phase54_Colab_Results.zip'), tmp)
        for name in ('phase55_comparison.csv', 'phase55_independently_verified_metrics.json'):
            same = (Path(tmp) / 'data' / name).read_bytes() == (P / 'data' / name).read_bytes()
            check(same, f'porous: {name} recomputed from the archived run = stored file')
    m = json.loads((P / 'data/phase55_independently_verified_metrics.json').read_text())
    print(f"      {m['mesh_elements']} triangles; groupwise wall: relative difference of the contact "
          f"conductivities {m['cross_code']['relative_contact_difference_percent']:.2e} %")
    for line in (P / 'data/phase55_comparison.csv').read_text().splitlines()[1:]:
        f = line.split(',')
        print(f'      {f[0]:32s} contact conductivity {float(f[1]):.8f} W/mK')


if __name__ == '__main__':
    slab()
    porous()
    print('ALL CHECKS PASSED')
