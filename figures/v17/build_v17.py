"""Rebuild the numbered IJHMT figures with the original six result archives."""
from pathlib import Path
import shutil
import sys
import os
import subprocess
import argparse, hashlib, re, zipfile
import pymupdf

HERE = Path(__file__).resolve().parent
NAMES = ['Fig_model', 'Fig_kernel_adjoint', 'Fig_groups', 'Fig_density_map', 'Fig_fields',
         'Fig_sizemap', 'Fig_tempmap', 'Fig_design', 'Fig_arrange_mesh', 'Fig_arrange',
         'Fig_arrange_maps', 'FigS6_meshes_variants', 'FigS5b_directions', 'FigS7_arrange_maps_silicon']
TAGS = [str(i) for i in range(1,12)] + ['S1','S2','S3']


def collect(single, arrays, out):
    out.mkdir(exist_ok=True, parents=True)
    shutil.copyfile(HERE/'widths.csv', out/'widths.csv')
    for index, (tag, stem) in enumerate(zip(TAGS, NAMES)):
        dest = out / ('Fig' + tag + '.pdf')
        src = (single if index < 8 else arrays) / (stem + '.pdf')
        shutil.copyfile(src, dest)


def run(script, *args):
    subprocess.run([sys.executable, str(HERE/script), *map(str, args)], check=True,
                   env=dict(os.environ, MPLBACKEND='Agg', PYTHONUTF8='1'))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('data', type=Path, help='Directory containing the six p6 result ZIP archives')
    ap.add_argument('--out', type=Path, default=Path('v17_rebuild'), help='New working directory')
    args = ap.parse_args()
    data = args.data.resolve()
    root = args.out.resolve()
    files = [data / f'p6_{n}.zip' for n in ['aws_results','specdesign_results','fields_results',
                                           'arrange_results','arrange_stage2_results','arrange_meshes']]
    for path in files:
        if not path.is_file():
            ap.error(f'Missing {path}')
    for row in (HERE/'inputs.sha256').read_text().splitlines():
        checksum, name = row.split('  ')
        with (data/name).open('rb') as source:
            if hashlib.file_digest(source, 'sha256').hexdigest() != checksum:
                ap.error('Archive differs from the original input ' + name)
    if root.exists() and any(root.iterdir()):
        ap.error('Choose an empty --out directory to protect earlier figures.')
    root.mkdir(exist_ok=True, parents=True)
    single, arrays = root/'single', root/'arrays'
    single.mkdir()
    arrays.mkdir()
    run('run_audit.py', HERE/'p6_figures.py', root/'layout_single.txt', '--converged', files[0],
        '--specdesign',files[1], '--fields', files[2], '--out', single)
    run('kernel_from_csv.py', single)
    run('run_audit.py', HERE/'p6_arrange_figures.py', root/'layout_arrays.txt', '--zip', files[3],
        '--stage2', files[4], '--meshes', files[5], '--out', arrays)
    collect(single, arrays, root/'figures')
    run('measure_pdf.py','--widths',root/'figures'/'widths.csv')
    layouts = ''.join((root/n).read_text(encoding='utf-8') for n in ['layout_single.txt','layout_arrays.txt'])
    found = dict(re.findall(r'^== (\w+): (\d+) problems', layouts, re.M))
    for name in NAMES:
        if name != 'Fig_kernel_adjoint' and found.get(name) != '0':
            raise SystemExit('Review layout for '+name)
    with pymupdf.open(root/'figures'/'Fig8.pdf') as f:
        tokens = f[0].get_text().split()
        if any(tokens.count(tick) < 2 for tick in ['0.0','0.1','0.2','0.3']):
            raise SystemExit('Check the repeated vertical scales in Fig. 8')
    with zipfile.ZipFile(root/'for_manuscript_v17.zip','w',zipfile.ZIP_DEFLATED) as z:
        for tag in TAGS:
            name = 'Fig'+tag+'.pdf'
            z.write(root/'figures'/name, name)
        z.write(root/'figures'/'widths.csv', 'widths.csv')
    print('Numbered figures saved in', root/'figures')

if __name__ == '__main__':
    main()
