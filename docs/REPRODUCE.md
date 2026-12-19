# Reproducing the results from scratch

For the revised plots use [the V17 workflow](../figures/v17/README.md).
For the earlier figures and associated tables, see section 3 of the main README.
The steps below describe the original production calculations.

All study scripts live in `solver/` and are run from that folder. Each writes only below `solver/work/`,
`solver/logs/` and (for `p6_alma.py`) `solver/alma/`. Each has a `selftest` or `check` command; its
header gives the acceptance rules (fixed before the official run), the options, the run time and the
memory per case. `python <script> <command> --help` lists the options. Runs are resumable: an interrupted
command is restarted with the same line, and finished cases are skipped.

Threads: the production runs used two threads per process
(`export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MPLBACKEND=Agg`) and several processes in parallel
(options `--part i/n`, `--cpus`, or one process per level).

## 0. Environment

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python tools/machine_check.py                       # R = +0.110267053 %  ->  PASS
```

`p6_alma.py` additionally installs, with `apt` (Ubuntu 22.04/24.04, root or sudo), the libraries needed to
compile almaBTE: a C++ compiler, CMake, Boost, Eigen, HDF5, MPI.

## 1. Silicon phonon data (about 1 h on 8-24 cores, 10 GB of disk)

```bash
cd solver
python p6_alma.py all          # build, smoke (A1), h5 (32^3 phonon file), sweep (27 tables), check (A2)
```

It downloads almaBTE (github.com/mrm24/almaBTE, commit 504ed8c7), applies the C++11 patch written in
the script, downloads the silicon inputs of the almaBTE database (Si.tar.xz), builds the 32 x 32 x 32
phonon file (1,452,386,954 bytes) and writes the mode tables at 100, 125, ..., 750 K to
`work/phononinfo/`. Rule A1: the 8^3 table at 300 K is byte-identical to the archived October table;
rule A2: the five 32^3 tables at 250-350 K are byte-identical to the archived October tables. Both rules
passed on Colab (12 Nov) and on AWS (23 Nov).

## 2. Group materials and meshes

```bash
python p6_tempmap.py selftest      # M1-M4: the reduction reproduces the archived four-group model
python p6_tempmap.py materials     # four-group model at T_m = 150 ... 700 K (work/materials/)
python p6_tempmap.py meshes        # G5c, G6c, G7c with Gmsh, compared with the Stage 0 meshes
python p6_groups.py selftest       # N0, N1, F0 (fast solver = direct solver, split invariance)
python p6_groups.py materials      # all groupings at 150, 300, 700 K (work/materials_groups/)
python p6_groups.py spectral       # independent-channel spectral map
python p6_specmap.py materials     # log-MFP materials at all 12 mean temperatures
```

`meshes` prints `MESHES READY` only if every level has the triangle count of Stage 0 (G5c 9875,
G6c 19,995, G7c 38,782). Gmsh does not always reproduce the finest level on another machine (on MARWAN
G7c had 38,780 triangles); then install the archived mesh and run `meshes` again:

```bash
python p6_import_mesh.py ../../archives/p6_G7c_results.zip --level G7c
python p6_tempmap.py meshes
```

## 3. Single cell, four-group model (Stages 0-3; the comparison model of the paper)

| Stage | Commands |
|---|---|
| 0 mesh family | `python p6_meshfamily.py selftest --full`; `python p6_meshfamily.py mesh --levels G5c G6c G7c`; for each level and bias `python p6_meshfamily.py run --level G5c --bias forward` (and `reverse`; levels G5c, G6c, G7c); `python p6_meshfamily.py summary` |
| 0b mesh noise | `python p6_meshnoise.py selftest`; `python p6_meshnoise.py run --mesh-root work/meshes` (levels G3-G7c); `python p6_meshnoise.py summary` |
| 1 gray kernel (marching) | `python p6_kernel.py selftest --full`; `python p6_kernel.py scan --cpus 8`; `python p6_kernel.py summary` |
| 2a Newton, adjoint, maps, kernel | `python p6_adjoint.py selftest`; `python p6_adjoint.py maps --levels G3 G4 G5c G6c --mesh-root work/meshes`; `python p6_adjoint.py kernel --levels G5c G6c --mesh-root work/meshes` |
| 2b size and bias | `python p6_sizemap.py selftest`; `python p6_sizemap.py run --levels G5c` (one process per level: G5c, G6c, G7c); `python p6_sizemap.py bias --level G6c`; `python p6_sizemap.py summary` |
| 3 design | `python p6_design.py selftest`; `python p6_design.py scan --L 30` and `--L 100`; `python p6_design.py verify --L 30 100`; `python p6_design.py summary` |
| temperature map | `python p6_tempmap.py run --levels G5c G6c` (phase A), `--levels G7c` (phase B, `runners/run_phaseB.sh`); `python p6_tempmap.py summary` |

Memory per case with four groups: G5c 2.2 GB, G6c 5.9 GB, G7c 11.9 GB; a G7c case takes about 6 min with
four processes on an 8-vCPU machine. The other costs are given in the script headers.

## 4. Single cell, converged spectrum (36-39 log-MFP groups; the results of the paper)

The AWS run of 23-24 Nov did steps 1, 2 and the first two lines below in one go (`runners/run_p6_aws.sh`).

```bash
python p6_groups.py selftest --solver-only
python p6_groups.py run --part 1/4                  # ... 4/4 in parallel: 108 runs (group-number study)
python p6_groups.py summary                         # rule NB: log8 converged (log16 within 0.3 %)
python p6_specmap.py check
python p6_specmap.py run --stage map --part 1/4     # ... 4/4: 124 points x (G5c, G6c)
python p6_specmap.py run --stage peak --part 1/4    # G7c at the maxima
python p6_specmap.py run --stage bias
python p6_specmap.py summary
python p6_specdesign.py check
python p6_specdesign.py run --stage scan --part 1/4     # 2 models x 2 sizes x 35 designs on G6c
python p6_specdesign.py run --stage verify --part 1/4   # 16 G7c runs
python p6_specdesign.py run --stage maps                # density maps, off-centre and centred pore
python p6_specdesign.py summary
python p6_angular.py check
python p6_angular.py pool                               # 42 runs, 8-64 directions
python p6_angular.py summary
python p6_fields.py check
python p6_fields.py run --case 30_8                     # and 100_8, 100_32 (one process each)
python p6_fields.py summary
```

Costs (log8, two threads per process): G5c 3 min / 2.9 GB, G6c 7 min / 5.6 GB, G7c 20 min / 11-13 GB per
case; 32 directions on G6c 24 GB, 64 directions 30 GB. The `runners/` scripts show how the parts were
distributed on 8-16 vCPU machines.

## 5. Pore arrangements

```bash
python p6_arrange.py check                     # T1, T2, every mesh (about 10 min)
python p6_arrange.py run --mem-gb 110 --procs 4 --threads 2   # memory budget (GB) and processes: adapt to the machine
python p6_arrange.py summary                   # stage 1: arrange_summary.json, table_arrange.csv
python p6_arrange.py stage2                    # check + stage-2 run + summary2 (silicon arrays)
```

Stage 1 ran with version 2 of the script (`provenance/p6_arrange_v2_stage1.py`); version 3, in `solver/`,
reproduces it (rule V3). The silicon cases on G5s need 80-90 GB each; `python p6_arrange.py plan` prints
the cases, their memory estimates and the start order without solving.

## 6. Sources of Table 1 (verification)

| Row | Source |
|---|---|
| mode tables reduced to groups | `p6_tempmap.py selftest` (M1-M4); `make_supplement_tables.py` (bulk conductivity 160.4765 W/mK) |
| OpenBTE on the same meshes; slab vs 1D solution | `verification/openbte/` (`python verify_openbte.py`) |
| mesh family, five meshes per level | `p6_meshfamily.py`, `p6_meshnoise.py`, `p6_adjoint.py maps` (Table S4) |
| directions | `p6_angular.py` (Table S5) |
| Newton vs marching; second order | `p6_adjoint.py selftest` (A2, A3) and `maps` |
| Schur solver vs direct LU | `p6_groups.py selftest` (F0) |
| strip vs unit cell | `p6_arrange.py check` (T3) |
| mirrored pore, centred pore | `p6_meshfamily.py` (right mirror), `p6_specdesign.py` maps (centred controls) |
| temperature-independent mean free path | `p6_adjoint.py selftest` (A7) |

## 7. Section 5.2 (two segments in series)

The numbers of Section 5.2 are evaluations of the closed forms derived there and in the Supplement
(R_max = 25 (gamma_B - gamma_A) delta / T_m %), with the bulk-conductivity exponent of the silicon model
(gamma_A = d ln kappa / d ln T across 310/290 K) and the heat capacities of the model; no separate
simulation is involved.
