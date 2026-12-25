# Provenance: which version of each script produced which result

The short MD5 values below identify the historical script versions. For the current
files, use [MANIFEST.md5](../MANIFEST.md5). Relative to commit `33030ff`, the
study scripts, runners and plotting scripts have revised comments and diagnostics.
The mesh import check uses a more descriptive constant name for the same reference
hash. The numerical methods, acceptance criteria and archived inputs are unchanged.
The manuscript declaration describes the assistance used to develop the code.

Each script states in its header the acceptance rules that were fixed before it was run; a run was used
only if its rules passed. Dates are 2026, times UTC.

## Solver core (`solver/src/`)

The seven `Paper6_Phase*.py` modules are the frozen core (geometry and mesh generation with Gmsh, upwind
discretisation on triangles, temperature-dependent group material, bounded face-correction scheme). No
study script modifies them; extensions (Newton solver, second order and adjoint, N groups, Schur
solver, strip cells) are separate modules that import them.

| Module | md5 |
|---|---|
| `Paper6_Phase28_Gmsh_Linear_BTE.py` | `5fa80dcf` |
| `Paper6_Phase29_Unstructured_Reconstruction.py` | `9c265c35` |
| `Paper6_Phase31_Local_FCT_Prototype.py` | `04a5c4c3` |
| `Paper6_Phase33_Temperature_Dependent_FCT.py` | `a3d7d8e1` |
| `Paper6_Phase34_Asymmetric_Pore_Control.py` | `70312e4a` |
| `Paper6_Phase36_Angular_Stability.py` | `f6eb0d0c` |
| `Paper6_Phase38_Direct_Gmsh_Research.py` | `5e7be2d1` |

## Study scripts (`solver/`)

| Script | md5 | What it computes | Official run(s) |
|---|---|---|---|
| `p6_meshfamily.py` | `a1947725` | Stage 0: mesh family G1-G7c, production scheme, signed three-grid order | Colab and AWS c7i.xlarge, 8-10 Nov |
| `p6_meshnoise.py` | `ced96acd` | Stage 0b: five meshes per level (Gmsh algorithms 6, 5, 1), mesh-noise standard deviation | 10 Nov |
| `p6_kernel.py` | `169c0327` | Stage 1: gray rectification kernel K(Kn) by pseudo-time marching | 8 Nov |
| `p6_adjoint.py` | `92fd88c5` | Stage 2a: Newton pair, second-order response, adjoint, channels, density maps, kernel by the second-order route | AWS, 9-10 Nov |
| `p6_sizemap.py` | `a2584b86` | four-group size scan and bias scan | 10-11 Nov |
| `p6_design.py` | `9eeb923d` | four-group design scan (pore position and radius) and mesh recipes | Colab, 11 Nov |
| `p6_alma.py` | `331b34cd` | almaBTE build (commit 504ed8c7 of github.com/mrm24/almaBTE with a C++11 patch), 32^3 phonon file, mode tables at 100-750 K; checks A1, A2 (byte identity with the October tables) | Colab 12 Nov; AWS 23 Nov (both byte-identical) |
| `p6_tempmap.py` | `e6a5ee1e` | four-group model at each mean temperature, temperature map | Colab 12-13 Nov (phase A), AWS 19 Nov (phase B) |
| `p6_import_mesh.py` | `83265216` | installs an archived Stage 0 mesh after content checks (used on MARWAN, 16 Nov) | — |
| `p6_groups.py` | `ba6f33fa` | version 2: N-group materials (quartiles, log-MFP bins), group-number study, rule NB | AWS, 23-24 Nov (in `run_p6_aws.sh`) |
| `p6_fastsolve.py` | `1ab3867c` | Schur complement on the collision temperature + GMRES + residual check | used by all converged-spectrum runs |
| `p6_specmap.py` | `aa4eecd1` | converged map R(L, T_m), peaks on G7c, bias law | AWS, 23-24 Nov (in `run_p6_aws.sh`) |
| `p6_specdesign.py` | `a1494a89` | converged design scan, G7c verification, density maps | AWS, 24-25 Nov |
| `p6_angular.py` | `8eeb4ade` | angular convergence, 8-64 directions | AWS, 26 Nov |
| `p6_fields.py` | `db8db10a` | temperature and heat-flux fields, phonon non-equilibrium | AWS, 26 Nov |
| `p6_strip.py` | `534f9e69` | rectangular strip cells with several pores (frozen geometry routines extended; rule T1: unit cell reproduced exactly) | used by `p6_arrange.py` |
| `p6_chak.py` | `8eabe8ac` | the published pore arrangements (geometry) | used by `p6_arrange.py` |
| `p6_arrange.py` | `1caf9ed6` | version 3: pore arrangements, gray and silicon, stage 2 | AWS r7i.4xlarge, 28-29 Nov |
| `provenance/p6_arrange_v2_stage1.py` | `6707dc57` | version 2: stage 1 of the arrangements | AWS r7i.4xlarge, 27-28 Nov |

Version 3 of `p6_arrange.py` keeps every stage-1 case, rule and number of version 2 (its `summary`
reproduces the stage-1 summary) and fixes two issues that did not affect stage 1: the install order of the
direction set (rule V3: two stage-1 cases re-run with version 3 are identical to 1e-12) and a GMRES
restart cap.

## Figure and table scripts

| Script | md5 | Notes |
|---|---|---|
| `figures/p6_figures.py` | see `MANIFEST.md5` | version 9 of the figure script (27 Nov, md5 `566a2b81`) with the code of one figure that belongs to a separate study removed (two options, checks F2 and F3, two pinned inputs, two helpers). The code of Figs. 1-8 and of the CSV tables is unchanged: the figures are pixel-identical and the tables byte-identical to those of version 9 (only the script md5 printed on line 2 of `figures_numbers.txt` differs). Checks F0-F10 pin the md5 of its inputs and reproduce numbers printed by the runs. |
| `figures/p6_arrange_figures.py` | `89e4c1ec` | version 4 (1 Dec). Version 3 (md5 `e5216967`) was run on MARWAN on 30 Nov (output `p6_arrange_figures_v3_out.zip`); version 4 changes only Fig. S1 (panel b drawn on the G4s mesh, the only level of that variant). Tables and numbers are identical. |
| `supplement_tables/make_supplement_tables.py` | see `MANIFEST.md5` | the table script of the project with the tables of a separate study removed; the code of Tables S1, S2, S5, S11 is unchanged and writes byte-identical files. |

## Environment of the production runs

Python 3.11-3.12, numpy 2.1.3, scipy 1.16.3, matplotlib 3.9.2, gmsh 4.13.1; Ubuntu 24.04 on AWS (r7i
instances, eu-west-3), Google Colab, and the MARWAN cluster (CNRST, Morocco; modules GCCcore/12.3.0,
Python/3.11.3). Before each production run the runner solved the reference cell on the archived G3 mesh
and required R = +0.110267053 % within 2e-9 % (`tools/machine_check.py`).

Figures of the paper: Figs. 1-8 drawn by `p6_figures.py` version 9 with Python 3.13, numpy 2.5.3,
matplotlib 3.11.2; Figs. 9-11 and S1-S3 drawn by `p6_arrange_figures.py` (version 3 on MARWAN, version 4
for Fig. S1) with Python 3.11, numpy 2.1.3, matplotlib 3.9.2.
