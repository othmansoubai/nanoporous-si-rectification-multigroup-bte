# Geometric thermal rectification in nanoporous silicon — nonlinear multigroup phonon BTE

Code, input data and scripts behind the paper

> O. Soubai, Y. Abouelhanoune, M. Taibi, *Geometric Thermal Rectification in Nanoporous Silicon: Bounds and Mechanisms from the Nonlinear Phonon Boltzmann Transport Equation* (manuscript, 2026).

This repository contains the transport solver, study scripts, selected inputs and
processed results. To regenerate the 14 revised figures, use the
[versioned plotting workflow](figures/v17/README.md). It reads six original
archives and the kernel CSV in this repository. Download the
[six figure archives](https://github.com/othmansoubai/nanoporous-si-rectification-multigroup-bte/releases/tag/v17-data) from the V17 data release.
Additional validation materials are available from the corresponding author on reasonable request.
See [Data](#data).

**Related repositories.** Two earlier studies of the same line have their own repositories:
[othmansoubai/nanoporous-bte-rectification-reference](https://github.com/othmansoubai/nanoporous-bte-rectification-reference)
(gray phonon-BTE reference model; ASME J. Heat Mass Transfer, 2026) and
[othmansoubai/nanoporous-si-rectification](https://github.com/othmansoubai/nanoporous-si-rectification)
(pore-wall specularity; Int. J. Therm. Sci. 229, 2026, 111084). This repository contains only the code and
data of the present study (real silicon, multigroup BTE).

---

## 1. Contents

```
solver/                 the solver and all study scripts (one folder, as in the production runs)
  src/                  frozen core modules (geometry, discretisation, temperature-dependent groups)
  p6_*.py               study scripts: mesh family, kernel, adjoint, spectral groups, maps, design,
                        angular convergence, fields, pore arrangements, almaBTE chain (see table 3)
  inputs/, reference/   four-group model of the October chain, reference values used by the checks
  archive/              archived meshes and accepted states of the mesh family G1-G4
figures/v17/            revised figures 1-11 and S1-S3, input checks and print checks
figures/                earlier plotting scripts and table generation
supplement_tables/      make_supplement_tables.py (Tables S1, S2, S5, S11) and its small inputs
data/                   source data: the summary files of every study and the tables written by
                        the figure scripts (CSV, JSON, LaTeX); materials/Si_Tm300_tm.zip
verification/openbte/   cross-code check against OpenBTE on identical meshes (Table 1)
runners/                launch scripts used for the official runs (AWS, MARWAN HPC, Colab)
provenance/             the stage-1 version of p6_arrange.py
docs/                   REPRODUCE.md, ARCHIVES.md, PROVENANCE.md
tools/                  machine_check.py, check_archives.py
MANIFEST.md5            md5 of every file of the repository
```

## 2. Quick start (about 5 minutes)

**Requirements.** Python 3.11 or newer and the packages of `requirements.txt`
(numpy 2.1.3, scipy 1.16.3, matplotlib 3.9.2; gmsh 4.13.1 only to make new meshes).

```bash
git clone https://github.com/othmansoubai/nanoporous-si-rectification-multigroup-bte.git
cd nanoporous-si-rectification-multigroup-bte
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python tools/machine_check.py
```

`machine_check.py` solves the reference cell (L = 100 nm, 310/290 K, four-group silicon model, archived
mesh G3) and must print `R = +0.110267053 %` and `machine check PASS`. The same value was checked before
every production run, on every machine.

## 3. Rebuild the figures and tables

For the revised artwork, follow [the V17 instructions](figures/v17/README.md).
They include a separate environment and a single build command. They also
explain which original results to obtain for each figure.

### Earlier artwork and associated tables

The following commands reproduce the earlier analysis outputs using
the original archive set. The earlier Figure 3 now also uses a 0.02% lower
limit to include both low points. For the additional benchmarks in
Supplement Tables S13–S15, contact the corresponding author.

1. Put the result archives in a folder, for example `archives/`
   next to the repository, and check them:

   ```bash
   python tools/check_archives.py ../archives
   ```

2. Draw the figures and write the tables (each script checks the md5 of its inputs and stops if a check
   fails; run times 10 s to 1 min):

   ```bash
   cd figures
   python p6_figures.py --converged ../../archives/p6_aws_results.zip \
       --specdesign ../../archives/p6_specdesign_results.zip \
       --angular ../../archives/p6_angular_results.zip \
       --fields ../../archives/p6_fields_results.zip \
       --adjoint ../../archives/p6_adjoint_results_G5c_G6c.zip
   python p6_arrange_figures.py --zip ../../archives/p6_arrange_results.zip \
       --meshes ../../archives/p6_arrange_meshes.zip \
       --stage2 ../../archives/p6_arrange_stage2_results.zip
   cd ../supplement_tables
   cp ../../archives/p6_arrange_meshes.zip inputs/       # Windows: copy ..\..\archives\p6_arrange_meshes.zip inputs\
   python make_supplement_tables.py
   ```

   Each script ends with `ALL CHECKS PASSED`. Outputs: `figures/p6_figures_out/`,
   `figures/arrange_figs/`, `supplement_tables/tables/`.

The table below maps the earlier scripts to their inputs and outputs.
The versioned workflow generates numbered PDFs for the revised manuscript.

| Paper item | Script | Inputs (result archives) | Output |
|---|---|---|---|
| Fig. 1 model, groups, mesh | `p6_figures.py` | `p6_aws_results`, `p6_fields_results` | `Fig_model` |
| Fig. 2 gray kernel | `p6_figures.py` | `p6_adjoint_results_G5c_G6c`, `p6_specdesign_results` | `Fig_kernel_adjoint` |
| Fig. 3 spectral convergence | `p6_figures.py` | `p6_aws_results` | `Fig_groups` |
| Fig. 4 rectification density | `p6_figures.py` | `p6_specdesign_results` | `Fig_density_map` |
| Fig. 5 temperature fields | `p6_figures.py` | `p6_fields_results` | `Fig_fields` |
| Fig. 6 size dependence | `p6_figures.py` | `p6_aws_results` | `Fig_sizemap` |
| Fig. 7 temperature dependence | `p6_figures.py` | `p6_aws_results` | `Fig_tempmap` |
| Fig. 8 pore position and radius | `p6_figures.py` | `p6_specdesign_results` | `Fig_design` |
| Fig. 9 meshes of the arrangements | `p6_arrange_figures.py` | `p6_arrange_results`, `p6_arrange_meshes` | `Fig_arrange_mesh` |
| Fig. 10 arrangements | `p6_arrange_figures.py` | + `p6_arrange_stage2_results` | `Fig_arrange` |
| Fig. 11 maps of the arrangements | `p6_arrange_figures.py` | + `p6_arrange_stage2_results` | `Fig_arrange_maps` |
| Table 1 verification | see `docs/REPRODUCE.md`, section 6 | several | — |
| Table 2, rows "This work" | `p6_arrange_figures.py`; closed form of Section 5.2 | `p6_arrange_*` | `tab_arrange.tex` |
| Fig. S1 mesh variants | `p6_arrange_figures.py` | `p6_arrange_meshes` | `FigS6_meshes_variants` |
| Fig. S2 directions in the arrays | `p6_arrange_figures.py` | `p6_arrange_results` | `FigS5b_directions` |
| Fig. S3 silicon maps | `p6_arrange_figures.py` | `p6_arrange_stage2_results` | `FigS7_arrange_maps_silicon` |
| Tables S1, S2 spectral groups | `make_supplement_tables.py` | in the repository | `tabS3a_four.tex`, `tabS3b_log8.tex` |
| Table S3 spectral convergence | `p6_figures.py` | `p6_aws_results` | `table_groups.csv` |
| Table S4 mesh family | `p6_meshfamily.py`, `p6_adjoint.py`, `p6_meshnoise.py` summaries | Stage 0 archives | — |
| Table S5 angular convergence | `make_supplement_tables.py` | in the repository | `tabS5_angular.tex` |
| Tables S6, S7, S8 single-cell data | `p6_figures.py` | `p6_aws_results`, `p6_specdesign_results` | `table_size_300K.csv`, `table_temperature.csv`, `table_design.csv` |
| Table S9 published arrangements | `p6_arrange_figures.py` | `p6_arrange_results` | `tab_arrange.tex` |
| Table S10 structures | geometry in `solver/p6_chak.py` | — | — |
| Table S11 meshes of the arrangements | `make_supplement_tables.py` | `p6_arrange_meshes` | `tabS6_meshes.tex` |
| Table S12 silicon in the arrays | `p6_arrange_figures.py` | `p6_arrange_stage2_results` | `tab_arrange_si.tex` |

The file names are those of the working drafts (`FigS6`, `tabS3a`, ...); the Supplementary Material numbers
its figures and tables itself.

## 4. Recompute the results from scratch

`docs/REPRODUCE.md` gives the complete chain: the almaBTE build and the silicon mode tables at 27
temperatures (`p6_alma.py`), the spectral groups (`p6_tempmap.py`, `p6_groups.py`), and every study with
its commands, run time and memory. Every script has a `selftest` or `check` command, fixed acceptance
rules written in its header before it was run, and resumable runs. The production runs used AWS r7i
instances (8-16 vCPU, 64-128 GB of memory), Google Colab and the MARWAN cluster; the largest single cases
(silicon arrays on the finest mesh, 37 groups, 16 directions) need 80-90 GB of memory.

Production meshes are never regenerated: Gmsh does not reproduce the finest meshes bit for bit across
machines, so all meshes used in the paper are archived and installed from the archives.

## 5. The method in brief

Two-dimensional periodic cells (side L = 5-700 nm) with a cylindrical pore, diffuse adiabatic pore walls,
thermalising contacts at T_L and T_R; silicon phonon data from almaBTE (32^3 q-grid, three-phonon and
isotope scattering, relaxation-time approximation) reduced to groups with equal bins of 1/8 decade in mean
free path (36-39 groups), temperature-dependent through piecewise-linear tables; upwind finite volumes on
unstructured triangles with 8-64 discrete directions; forward and reverse states by Newton's method with
a Schur complement on the collision temperature (one sparse LU per group plus GMRES); the second-order
response and its adjoint give the rectification density. Rectification R = 100 (kF - kR) / max(kF, kR) %.

## Additional spectral material tables (December 2026)

The complete 32^3 log8 material set for T_m = 150, 200, ..., 700 K is provided in
[`solver/reference/angular/`](solver/reference/angular/README_log8_tables.md), with a combined CSV,
checksums and the archived T5 verification summary. The original three tables and the numerical implementation are unchanged.
See [the run record](docs/PROVENANCE.md) for historical script checksums. The exact-text reproduction test T2 failed at floating-point
round-off level; T5 passed at all twelve temperatures. The additional validation scripts and
raw outputs are available from the corresponding author on reasonable request. The original
figure scripts retain the historical labels; the revised manuscript's Fig. 10 uses the label
"conditional benchmark" instead of "bound", without changing the plotted data.

## Data

| What | Where | Licence |
|---|---|---|
| Code (all `.py`, `.sh`) | this repository | MIT (`LICENSE`) |
| Inputs, reference files, source data (`solver/inputs`, `solver/reference`, `solver/archive`, `data/`, `supplement_tables/inputs`, `verification/`) | this repository | CC BY 4.0 (`LICENSE-DATA.md`) |
| Six archives used to reproduce the 14 figures | [V17 data release](https://github.com/othmansoubai/nanoporous-si-rectification-multigroup-bte/releases/tag/v17-data) | CC BY 4.0 |
| Other production archives | Available from the corresponding author on reasonable request | CC BY 4.0 |

`docs/ARCHIVES.md` lists each archive with its md5, size, the script and run that produced it, and the
figures and tables it feeds.

**Third-party software.** The phonon data are computed with almaBTE (Carrete et al., Comput. Phys.
Commun. 220 (2017) 351; Apache License 2.0), which `p6_alma.py` downloads and builds; it is not
redistributed here. The cross-code check uses OpenBTE (Romano, 2021); one modified OpenBTE module inside
`verification/openbte/phase54_porous/Paper6_Phase54_Colab_Results.zip` remains under the OpenBTE licence.

## Citation

Please cite the paper (reference above; the journal reference will be added on publication).
`CITATION.cff` gives the same citation in machine-readable form ("Cite this repository" on GitHub).

## Contact

Othman Soubai, ELLIT Lab, EST Tetouan, Abdelmalek Essaadi University, Morocco —
othman.soubai@etu.uae.ac.ma
