# Cross-code check against OpenBTE (Table 1 of the paper)

The discrete equations of the solver were compared with OpenBTE 3.0.16 (G. Romano, OpenBTE: a solver for
ab-initio phonon transport in multidimensional structures, arXiv:2106.02764) on identical inputs: the
same Gmsh triangles passed to both codes, the same four silicon groups at 300 K, the same eight
directions, the same collision weights and the same thermalising contacts. Both codes are linear in these
tests; they check the discretisation and its implementation, not the nonlinear rectification or the
continuum limit.

| Case | OpenBTE (W/mK) | This solver (W/mK) |
|---|---:|---:|
| pore-free slab, 44 triangles | 63.41104334 | 63.41104397 |
| pore-free slab, 164 triangles | 57.22569019 | 57.22569146 |
| off-centre pore, groupwise wall, 566 triangles | 41.38855850 | 41.38855847 |

On the slab the one-dimensional reference computed independently with exact characteristics (384 cells)
is 50.774 W/mK: the first-order upwind conductivity on 164 triangles is 12.7 % higher. This is the
discretisation error that the paper quantifies separately (mesh family, Section 4.1).

**Check:** `python verify_openbte.py` (numpy, matplotlib; a few seconds). It does not run OpenBTE; it
verifies the archived runs (checksums of the inputs, identical meshes, recomputed field and conductivity
differences, and a replay of the analysis of the porous case that must give byte-identical metrics).

## Files

```
phase52/                       pore-free slab
  code/run_phase52_matched_fourgroup.py      the run (OpenBTE + frozen solver on the same meshes; Colab)
  code/phase52_1d_multigroup_reference.py    independent 1D reference (no OpenBTE)
  code/build_phase52_offline_reference.py    offline checks of the inputs
  code/Paper6_Phase28_Gmsh_Linear_BTE_FROZEN.py   = solver/src/Paper6_Phase28_Gmsh_Linear_BTE.py
  inputs/                      four-group silicon model at 300 K (archived reduction and its CSV)
  offline_checks/, notebooks/  input checks; the Colab notebook used for the run
  results/                     summary, per-mesh results, meshes, both temperature fields, 1D reference
phase54_porous/                off-centre pore, 566 triangles
  Paper6_Phase54_Colab_Results.zip           the archived run: mesh, fields of both codes, log, summary,
                                             and the groupwise-wall patch of OpenBTE (source_patch/)
  verify_and_plot_phase54.py                 analysis of the archived run (no solver is run)
  data/                        metrics recomputed from the archive
  figures/                     fields and flux comparison drawn from the archive
```

In the porous case OpenBTE's native wall (one common wall temperature for all groups) gives a
conductivity 0.55 % higher; the comparison above uses a groupwise wall, the boundary condition of this
solver, implemented in OpenBTE by the patch in `source_patch/`. That patched module is derived from
OpenBTE 3.0.16 and remains under the OpenBTE licence. The OpenBTE runs stopped at their 200-iteration cap
with a temperature-update norm of 1.2-1.4e-11 (requested 1e-11), which does not affect the digits above.
