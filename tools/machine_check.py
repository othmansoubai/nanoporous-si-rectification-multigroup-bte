#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
machine_check.py  --  one-minute check that this machine computes the numbers of the paper
==========================================================================================

WHAT IT DOES
    Solves one case with the production solver and compares the result with the value recorded in
    every production run (the "machine check" that preceded each run on Colab, MARWAN and AWS):

        cell            single circular pore, reference design x_p = 0.35 L, r = 0.18 L
        size            L = 100 nm
        mesh            archived Stage 0 mesh G3 (solver/archive/G3/left_direct_mesh.npz)
        material        four-group silicon model at T_m = 300 K (data/materials/Si_Tm300_tm.zip)
        bias            310 / 290 K, Newton pair started from the second-order solution
        expected        R = 100 (kF - kR) / max(kF, kR) = +0.110267053 %   (tolerance 2e-9 %)

    The value does not depend on Gmsh (the mesh is read from the file). It does depend on the linear
    algebra (SciPy's SuperLU); with the versions of requirements.txt the agreement is to about 1e-12.

USAGE (from the repository folder)
    python tools/machine_check.py

    Exit status 0 = PASS. Run time: about 10-60 s.
"""
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOLVER = ROOT / 'solver'
MATERIAL = ROOT / 'data' / 'materials' / 'Si_Tm300_tm.zip'
EXPECTED = 0.110267053          # %, recorded in Stage 2a (9 Nov 2026) and checked before every run
TOL = 2e-9                      # %, the tolerance used by the production runners

sys.path.insert(0, str(SOLVER))
sys.path.insert(0, str(SOLVER / 'src'))

import numpy as np                                              # noqa: E402
import scipy                                                    # noqa: E402
import p6_adjoint as pa                                         # noqa: E402
import p6_tempmap as tm                                         # noqa: E402


def main():
    print(f'python {sys.version.split()[0]} | numpy {np.__version__} | scipy {scipy.__version__}')
    if not MATERIAL.is_file():
        sys.exit(f'FAIL  material file missing: {MATERIAL}')
    t0 = time.time()
    nodes, tri = pa.load_mesh('G3', 'left_direct')              # archived mesh (no Gmsh needed)
    print(f'mesh G3: {len(nodes)} nodes, {len(tri)} triangles')
    r = tm.solve_case(nodes, tri, 100.0, MATERIAL, channels=False)
    good = bool(r['converged']) and abs(r['R'] - EXPECTED) < TOL
    print(f"R = {r['R']:+.9f} %   (expected {EXPECTED:+.9f} %)   converged: {r['converged']}   "
          f"time {time.time() - t0:.1f} s")
    print('machine check ' + ('PASS' if good else 'FAIL'))
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
