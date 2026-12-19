"""Draw Fig. 2 from the archived kernel CSV and the map summary made by p6_figures.py."""
import csv
from pathlib import Path
import sys
import p6_figures as p
import layout_audit

def main(out):
    with (Path(__file__).resolve().parents[2]/'data'/'summaries'/'adjoint'/'kernel_adjoint.csv').open() as src:
        kernel = list(csv.DictReader(src))
    with (out / 'table_maps.csv').open() as src:
        maps = list(csv.DictReader(src))
    row = next(r for r in maps if r['map'] == 'conv_x0.35_r0.18')
    band = (0.1, 1.0, float(row['MFPshare_10-100 nm']))
    save = p.save
    def check(fig, out, name):
        save(fig, out, name)
        probs, _ = layout_audit.audit(fig, ())
        print(name, 'layout issues', len(probs), probs)
        if probs: raise SystemExit("Check the Fig. 2 layout")
    p.save = check
    try:
        print(p.fig_kernel(kernel, None, str(out), band))
        print(p.ARTWORK[-1])
    finally:
        p.save = save

if __name__ == '__main__':
    main(Path(sys.argv[1]))
