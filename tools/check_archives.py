#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_archives.py  --  identify and check the result archives by their md5
==========================================================================================

WHAT IT DOES
    Computes the md5 of every .zip file in the folder you give and matches it against the archives
    recorded in docs/ARCHIVES.md (the match is by content, so a renamed file is still recognised). It
    prints, for each recorded archive, whether it is present, under which file name, and whether the
    name differs from the canonical one; then the .zip files it does not know (with their md5, so they
    can be recorded).

    The eight archives marked "figures" are the ones the figure and table scripts read; the command
    exits with status 0 only if all eight are present.

USAGE
    python tools/check_archives.py <folder with the zip files>
"""
import hashlib
import sys
from pathlib import Path

# canonical name: (md5, size in bytes, needed by the figure/table scripts)
KNOWN = {
    'p6_adjoint_results_G5c_G6c.zip':  ('d6259b2be798b2fa62ff945d2a0cd11f', 5716823, True),
    'p6_aws_results.zip':              ('29c323210dd03dadc69ed5577bd756b3', 876675, True),
    'p6_specdesign_results.zip':       ('9ea372deae23e202ddef90d690417784', 5058160, True),
    'p6_angular_results.zip':          ('c5f35e6d0adb7fc3c4cfbb4b3718c62f', 38531953, True),
    'p6_fields_results.zip':           ('ecb49e7a2f1f7042284dc271927f702b', 21001375, True),
    'p6_arrange_results.zip':          ('35d9273b766798aba8a71f1928227d06', 75268945, True),
    'p6_arrange_meshes.zip':           ('8c0c1d2a74cdfd23f92f9ca8f5aa80c7', 41665763, True),
    'p6_arrange_stage2_results.zip':   ('54593bd942adf3d3186f1af26324227c', 15791007, True),
    'p6_sizemap_results.zip':          ('907cca6ae49b04d492a5d746366477a8', 217760, False),
    'p6_design_results.zip':           ('330c8ed74114c6231ea69c130f4c87a9', 14023503, False),
    'p6_tempmap_results_phaseA.zip':   ('479dc20d59e603df19f0fdafb3e6ce5b', 353536, False),
    'p6_tempmap_results_phaseB.zip':   ('ec766b11bde83c330c09e7b3fcb028cf', 396106, False),
    'p6_arrange_figures_v3_out.zip':   ('ead189b42f9584d6baa00cde9bf5b300', 13364406, False),
}


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def main():
    if len(sys.argv) != 2 or not Path(sys.argv[1]).is_dir():
        sys.exit('usage: python tools/check_archives.py <folder with the zip files>')
    folder = Path(sys.argv[1])
    found = {}                                  # md5 -> file
    for p in sorted(folder.glob('*.zip')):
        found.setdefault(md5(p), p)
    by_md5 = {v[0]: k for k, v in KNOWN.items()}
    missing_needed = 0
    print(f'{"archive":34s} {"status":10s} file')
    for name, (ref, size, needed) in KNOWN.items():
        p = found.get(ref)
        if p is None:
            status = 'MISSING' + (' (needed)' if needed else '')
            missing_needed += needed
            print(f'{name:34s} {status:10s}')
        else:
            note = '' if p.name == name else f'   <- rename to {name}'
            print(f'{name:34s} {"OK":10s} {p.name}{note}')
    extra = [(h, p) for h, p in found.items() if h not in by_md5]
    if extra:
        print('\nnot recorded in docs/ARCHIVES.md (md5, size, file):')
        for h, p in extra:
            print(f'  {h}  {p.stat().st_size:>11,d}  {p.name}')
    print()
    if missing_needed:
        print(f'{missing_needed} archive(s) needed by the figure scripts are missing')
        sys.exit(1)
    print('all archives needed by the figure and table scripts are present (md5 as recorded)')


if __name__ == '__main__':
    main()
