# Source data

Small files that let the numbers of the paper be read without the result archives.
Everything here is either copied byte for byte out of a result archive (`summaries/`, `materials/`) or
written by the figure and table scripts from those archives (`outputs/`). Licence: CC BY 4.0.

## `summaries/` — summary files of each study (copied from the archives of `docs/ARCHIVES.md`)

| Folder | Archive | Content |
|---|---|---|
| `adjoint/` | `p6_adjoint_results_G5c_G6c.zip` | gray kernel K(Kn) and conductance suppression S(Kn) (G5c, G6c); superposition test; four-group density maps and channel split |
| `converged_spectrum/` | `p6_aws_results.zip` | group-number study (rule NB), independent-channel spectral map and peaks, converged map R(L, T_m) on G5c/G6c/G7c with maxima and bias law, bulk properties of every grouping |
| `design_converged/` | `p6_specdesign_results.zip` | design scan (pore position x radius) at L = 30 and 100 nm, G7c verification, density maps |
| `angular/` | `p6_angular_results.zip` | 8, 16, 32, 64 directions: rectification and conductivity errors, extrapolation |
| `fields/` | `p6_fields_results.zip` | temperature fields and phonon non-equilibrium, energy balance |
| `arrangements_stage1/` | `p6_arrange_results.zip` | published arrangements (gray model with their mean free paths), series cells, directions |
| `arrangements_stage2/` | `p6_arrange_stage2_results.zip` | silicon arrays and silicon cells in series |
| `four_group_size/` | `p6_sizemap_results.zip` | four-group size scan and bias scan |
| `four_group_design/` | `p6_design_results.zip` | four-group design scan and verification |
| `four_group_temperature_phaseA/`, `_phaseB/` | `p6_tempmap_results_phase{A,B}.zip` | four-group temperature map (G5c, G6c; then G7c), model properties at each mean temperature |

Units and conventions are those of the script that wrote each file (see its header):
R = 100 (kF - kR) / max(kF, kR) in %, conductivities in W/(m K), lengths in nm, temperatures in K.

## `materials/` — the four-group silicon model at each mean temperature

`Si_Tm<T>_tm.zip` (T_m = 150 ... 700 K, quartile groups at T_m) and `Si_Tm<T>_f300.zip` (the 300 K
grouping at 150, 500, 700 K), from `p6_tempmap_results_phaseA.zip`. Each contains the group table on
five temperature knots and its metadata. The converged (log-MFP) materials for all twelve mean temperatures from 150 to 700 K are in
[`solver/reference/angular/`](../solver/reference/angular/). The original 150, 300 and 700 K tables
are unchanged; the other nine were regenerated from the original 32^3 phonon data. See
[table provenance and verification](../solver/reference/angular/README_log8_tables.md).

## `outputs/` — files written by the figure and table scripts

`figures/` (by `p6_figures.py`): the CSV tables behind Tables S3, S6, S7, S8 and the single-cell
figures, and `figures_numbers.txt` (every check and every number quoted from the figures).
`arrangements/` (by `p6_arrange_figures.py`): `tab_arrange.tex`, `tab_arrange_si.tex`, `tab_meshes.tex`,
`arrange_numbers.txt`, `arrange_figures_checks.txt`.
`supplement_tables/` (by `make_supplement_tables.py`): Tables S1, S2, S5, S11 as LaTeX.
Running the scripts as in the main README rewrites these files identically.
