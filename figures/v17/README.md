# Rebuild the 14 V17 figures

Run from the repository root with Python 3.11 to 3.13. Use an empty output
folder. The build reads archived results and the repository's
`data/summaries/adjoint/kernel_adjoint.csv` for Figure 2. No solver run is needed.

## Inputs

Download the six ZIP files listed below from the [V17 data release](https://github.com/othmansoubai/nanoporous-si-rectification-multigroup-bte/releases/tag/v17-data).
Place them together in one directory. Keep each ZIP intact. The build verifies their SHA-256
checksums against [inputs.sha256](inputs.sha256).

| Input | Main use |
| --- | --- |
| `p6_aws_results.zip` | Spectral groups, size and temperature scans |
| `p6_specdesign_results.zip` | Reference map, density maps and design scan |
| `p6_fields_results.zip` | Mesh and field panels |
| `p6_arrange_results.zip` | Gray arrays |
| `p6_arrange_stage2_results.zip` | Silicon arrays |
| `p6_arrange_meshes.zip` | Array meshes and geometry |

## Windows Command Prompt

Replace the two example paths with the locations of the archives and a
new output directory.

```bat
py -3.13 -m venv .venv
.venv\Scripts\python.exe -m pip install -r figures\v17\requirements.txt
.venv\Scripts\python.exe -X utf8 figures\v17\build_v17.py "C:\p6_archives" --out "C:\p6_v17_build"
```

## Linux or macOS

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r figures/v17/requirements.txt
.venv/bin/python -X utf8 figures/v17/build_v17.py ../p6_archives --out ../p6_v17_build
```

## Outputs and scope

The build creates `for_manuscript_v17.zip`, a `figures` folder containing
11 main and three supplementary PDFs plus `widths.csv`, the intermediate
plots and the two layout reports. The Figure 2 layout check is printed to
the terminal. The target widths are 168 mm for main figures, 154.56 mm
for Figure 9 and 161 mm for supplementary figures.

The plotting modules combine the V15 layouts with the final V17 changes
to Figures 8 and 10. The historical version labels inside the modules
describe their development. Figure 3(a,b) starts at 0.02% to include
the 0.030% and 0.046% points. Figure 8 repeats the vertical scale and
the manuscript caption identifies the nearly overlapping values.
The benchmark in Figure 10 is conditional. No data points were changed.

All 14 plots have been compared with the Windows PDFs using extracted text
and full-page rasterisation at 180 dpi. PDF metadata and rendering can
vary across environments. The tests check the artwork at the intended
widths. Verify the final typeset pages after scaling.
