# Result archives

Download the [six V17 figure archives](https://github.com/othmansoubai/nanoporous-si-rectification-multigroup-bte/releases/tag/v17-data) to
[rebuild the 14 figures](../figures/v17/README.md). The table below also lists earlier
and additional runs. Other archives are available from the corresponding author on
reasonable request. Run `python tools/check_archives.py <folder>` to identify the files by MD5.

"Figures" marks the eight archives read by the figure and table scripts (`figures/`,
`supplement_tables/`). The other archives hold the runs whose numbers are quoted in the text and in the
tables written by hand (Table 1, Table S4, Section 4.1); their summary files are copied in
`data/summaries/`.

| Archive | md5 | Size (bytes) | Produced by (script, machine, date) | Used for |
|---|---|---:|---|---|
| `p6_meshfamily_results.zip`, `p6_G7c_results.zip` | printed by `check_archives.py` | | `p6_meshfamily.py`, Colab + AWS, 8-10 Nov 2026 (Stage 0) | mesh family G1-G7c: Table 1, Table S4; the archived meshes G5c, G6c, G7c used by all later runs |
| `p6_meshnoise_results.zip` | printed by `check_archives.py` | | `p6_meshnoise.py`, 10 Nov 2026 (Stage 0b) | mesh-noise uncertainty: Table S4, error bars of Fig. 6 |
| `p6_kernel_results.zip` | printed by `check_archives.py` | | `p6_kernel.py`, 8 Nov 2026 (Stage 1) | gray kernel by pseudo-time marching (Section 4.2) |
| `p6_adjoint_results_G5c_G6c.zip` | `d6259b2be798b2fa62ff945d2a0cd11f` | 5,716,823 | `p6_adjoint.py`, AWS, 9-10 Nov 2026 (Stage 2a) | **figures**: Fig. 2; Newton vs marching and second order (Table 1) |
| `p6_sizemap_results.zip` | `907cca6ae49b04d492a5d746366477a8` | 217,760 | `p6_sizemap.py`, 10-11 Nov 2026 | four-group size scan and bias law |
| `p6_design_results.zip` | `330c8ed74114c6231ea69c130f4c87a9` | 14,023,503 | `p6_design.py`, Colab, 11 Nov 2026 | four-group design scan (verified maxima reproduced by check F8d of `p6_figures.py`) |
| `p6_tempmap_results_phaseA.zip` | `479dc20d59e603df19f0fdafb3e6ce5b` | 353,536 | `p6_alma.py` + `p6_tempmap.py`, Colab, 12-13 Nov 2026 | almaBTE chain checks A1, A2; four-group temperature map on G5c, G6c |
| `p6_tempmap_results_phaseB.zip` | `ec766b11bde83c330c09e7b3fcb028cf` | 396,106 | `p6_tempmap.py` (`runners/run_phaseB.sh`), AWS, 19 Nov 2026 | four-group temperature map on G7c |
| `p6_aws_results.zip` | `29c323210dd03dadc69ed5577bd756b3` | 876,675 | `runners/run_p6_aws.sh`: `p6_alma.py`, `p6_groups.py`, `p6_specmap.py`; AWS r7i.2xlarge, 23-24 Nov 2026 | **figures**: Figs. 1, 3, 6, 7; Tables S3, S6, S7 |
| `p6_specdesign_results.zip` | `9ea372deae23e202ddef90d690417784` | 5,058,160 | `p6_specdesign.py` (`runners/run_p6_aws_design.sh`), AWS, 24-25 Nov 2026 | **figures**: Figs. 2, 4, 8; Table S8 |
| `p6_angular_results.zip` | `c5f35e6d0adb7fc3c4cfbb4b3718c62f` | 38,531,953 | `p6_angular.py` (`runners/run_p6_aws_angular.sh`), AWS, 26 Nov 2026 | **figures**: Section 4.1, Table S5 |
| `p6_fields_results.zip` | `ecb49e7a2f1f7042284dc271927f702b` | 21,001,375 | `p6_fields.py` (`runners/run_p6_aws_fields.sh`), AWS, 26 Nov 2026 | **figures**: Fig. 5, mesh panels of Fig. 1 |
| `p6_arrange_results.zip` | `35d9273b766798aba8a71f1928227d06` | 75,268,945 | `p6_arrange.py` version 2 (`provenance/`), `runners/run_p6_aws_arrange.sh`, AWS r7i.4xlarge, 27-28 Nov 2026 (stage 1) | **figures**: Figs. 9-11, Fig. S2, Tables S9, Table 2 |
| `p6_arrange_meshes.zip` | `8c0c1d2a74cdfd23f92f9ca8f5aa80c7` | 41,665,763 | same run (meshes of stage 1) | **figures**: Fig. 9, Fig. S1, Table S11 |
| `p6_arrange_stage2_results.zip` | `54593bd942adf3d3186f1af26324227c` | 15,791,007 | `p6_arrange.py` version 3 (`solver/`), AWS r7i.4xlarge, 28-29 Nov 2026 (stage 2) | **figures**: silicon in Figs. 10-11, Fig. S3, Table S12 |
| `p6_arrange_figures_v3_out.zip` | `ead189b42f9584d6baa00cde9bf5b300` | 13,364,406 | `p6_arrange_figures.py` version 3, MARWAN, 30 Nov 2026 | the arrangement figures and tables as first drawn (optional) |

## What is inside

Each archive contains the `work/` tree written by its script (one JSON file per case with the
converged forward and reverse conductances, the residuals and the diagnostics; summaries in JSON and
CSV; figures drawn by the run), the logs of the run (`logs/`, the console output) and, where the run
produced them, field files (`.npz`: node coordinates, triangles, cell temperatures) and meshes. The
units and conventions are written in the header of the script that produced the archive.

Field files of the arrangement runs store coordinates scaled by 1/L_x: multiply `centers` and
`nodes` by `Lx_nm` to obtain nanometres.
