# Converged-spectrum (log8) group tables, silicon, 32x32x32 grid

One table per mean temperature T_m = 150, 200, ..., 700 K (`Si_Tm<T_m>_log8.zip`), the tables
behind the converged-spectrum results of the paper. Each zip holds

* `four_group_physical_moments_2D_EXPLORATORY.csv` - the group moments read by the solver (the file
  name is historical; the number of groups is that of the log8 grouping, 36-39);
* `p6_groups_metadata.json` - grouping, bin edges (nm), true knot temperatures, mode counts.

Grouping: bins of equal width in log10(mean free path), 8 per decade, edges 10^(j/8) nm, fixed at
T_m; bins carrying less than 1e-5 of kappa_x merged. Moments per group (heat capacity C, collision
rate W, kappa_x, tau_eff = C/W, v_eff = sqrt(2 kappa_x / (C tau_eff)), MFP = v_eff tau_eff) at the
five knots T_m - 50, T_m - 25, T_m, T_m + 25, T_m + 50 K, stored with the labels 250 ... 350 K
(label = true temperature + 300 - T_m). Source: AlmaBTE mode tables (32^3 q-points, 196,608 modes)
from the AlmaBTE silicon database.

Provenance and verification (see `manifest.json`):

* 150, 300, 700 K: the tables already in `solver/reference/angular/`, unchanged.
* the nine other T_m: regenerated on 9 Dec 2026 from the original 32^3 mode tables with
  `p6_log8_tables.py build` (the five tables at 250-350 K are byte-identical to the archived
  Phase 15 files). Regenerating the three tables above gives the same numbers to round-off
  (largest relative difference 4.4e-16), but not the same files: the regenerated versions have
  different MD5 checksums and are not released here. The released 150, 300 and 700 K files are
  the original repository versions used for all published results (`manifest.json` lists both
  checksums).
* every table conserves the totals of the four-group table of the same T_m (`data/materials/`);
* with every table, the solver reproduces the archived converged-spectrum map (R and k at
  L = 10 nm, mesh levels G5c and G6c) within 5e-12 (`verify_T5.json`).

`log8_tables_all_Tm.csv` lists all twelve tables in one file with the true and label temperatures.
