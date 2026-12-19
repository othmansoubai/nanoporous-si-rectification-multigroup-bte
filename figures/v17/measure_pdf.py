#!/usr/bin/env python3
# =====================================================================================================
# measure_pdf.py - independent check of figure PDFs against the IJHMT artwork rules, measured in the
# PDF files themselves (not in the plotting code), at the width each figure is printed in the paper.
#
#   For every PDF page the script reads:
#     text      every capital letter and digit actually drawn (sub- and superscripts included); its ink
#               height = font size x glyph height of that character in the embedded font (STIX or
#               DejaVu, read from the font files shipped with matplotlib); rule: >= 2.0 mm printed
#     strokes   every stroked vector path (curves, axes, ticks, outlines, arrows, marker edges); its
#               width in the PDF x print scale; rule: >= 0.18 mm printed (target 0.22 mm); white
#               strokes (separation rims of filled markers) are reported apart
#     images    raster parts (mesh pictures and colour maps drawn as images): pixels per inch at the
#               printed size; rule for combination artwork: >= 500 dpi
#     fonts     all fonts embedded (pdffonts, if installed)
#   print scale = printed width / page width of the PDF.
#
# USAGE
#   python measure_pdf.py --width 168 Fig1.pdf Fig2.pdf ...      (one printed width for all files)
#   python measure_pdf.py --widths widths.csv                   (lines "file,printed width in mm")
#   Needs: pymupdf (pip install pymupdf), fonttools, matplotlib.  Exit status 0 only if every file passes.
#
# Prepared with Claude for O. Soubai, 18 December 2026.
# =====================================================================================================
import argparse
import os
import string
import subprocess
import sys

try:
    import pymupdf as fitz
except ImportError:
    import fitz
import matplotlib
from fontTools.pens.boundsPen import BoundsPen
from fontTools.ttLib import TTFont

PT_MM = 25.4 / 72.0                           # 1 PostScript point in mm
RULE = {'cap_mm': 2.0, 'stroke_mm': 0.18, 'stroke_target_mm': 0.22, 'image_dpi': 500.0}
FONT_DIR = os.path.join(os.path.dirname(matplotlib.__file__), 'mpl-data', 'fonts', 'ttf')
FONT_FILES = {                                # PDF font name fragment -> font file shipped with matplotlib
    'STIXGeneral-BoldItalic': 'STIXGeneralBolIta.ttf', 'STIXGeneral-Bold': 'STIXGeneralBol.ttf',
    'STIXGeneral-Italic': 'STIXGeneralItalic.ttf', 'STIXGeneral-Regular': 'STIXGeneral.ttf',
    'STIXNonUnicode-Italic': 'STIXNonUniIta.ttf', 'STIXNonUnicode-Regular': 'STIXNonUni.ttf',
    'STIXSizeOneSym': 'STIXSizOneSymReg.ttf', 'DejaVuSans-Bold': 'DejaVuSans-Bold.ttf',
    'DejaVuSans-Oblique': 'DejaVuSans-Oblique.ttf', 'DejaVuSans': 'DejaVuSans.ttf'}
_HEIGHTS = {}


def glyph_heights(pdf_font_name):
    """Ink height (in em) of every capital letter and digit of the font, read from its font file."""
    key = next((k for k in FONT_FILES if k.lower() in pdf_font_name.lower()), None)
    if key is None:                           # unknown font: assume the STIX regular face
        key = 'STIXGeneral-Regular'
    if key not in _HEIGHTS:
        f = TTFont(os.path.join(FONT_DIR, FONT_FILES[key]))
        upm, cmap, gs = f['head'].unitsPerEm, f.getBestCmap(), f.getGlyphSet()
        h = {}
        for c in string.digits + string.ascii_uppercase:
            g = cmap.get(ord(c))
            if g is None:
                continue
            pen = BoundsPen(gs)
            gs[g].draw(pen)
            if pen.bounds:                    # from the baseline (or the glyph bottom, if above it) to the top
                h[c] = (pen.bounds[3] - max(pen.bounds[1], 0.0)) / upm
        _HEIGHTS[key] = h
    return _HEIGHTS[key]


def measure(path, printed_mm):
    """Measure one PDF file; return (passed, report lines)."""
    doc = fitz.open(path)
    page = doc[0]
    page_mm = page.rect.width * PT_MM
    scale = printed_mm / page_mm
    # --- text: every capital and digit drawn on the page -------------------------------------------
    caps = []                                 # (printed height in mm, character, font size in pt, font)
    for span in page.get_texttrace():
        heights = glyph_heights(span['font'])
        for ch in span['chars']:
            c = chr(ch[0])
            if c in heights:
                caps.append((span['size'] * heights[c] * PT_MM * scale, c, span['size'], span['font']))
    # --- strokes: every stroked vector path ----------------------------------------------------------
    dark, white = [], []
    for d in page.get_drawings():
        if d.get('width') is None or 's' not in (d.get('type') or ''):
            continue
        col = d.get('color') or (0, 0, 0)
        w_mm = d['width'] * PT_MM * scale
        (white if min(col) > 0.97 else dark).append(w_mm)
    # --- raster parts ---------------------------------------------------------------------------------
    dpis = []
    for info in page.get_image_info():
        bw_in = (info['bbox'][2] - info['bbox'][0]) / 72.0 * scale
        if bw_in > 0:
            dpis.append(info['width'] / bw_in)
    # --- fonts embedded -------------------------------------------------------------------------------
    emb = None
    try:
        out = subprocess.run(['pdffonts', path], capture_output=True, text=True, check=True).stdout
        rows = [r.split() for r in out.splitlines()[2:] if r.strip()]
        emb = all('yes' in r[-5:-3] for r in rows) if rows else True
    except (OSError, subprocess.CalledProcessError):
        pass
    # --- verdict --------------------------------------------------------------------------------------
    lines, ok = [], True
    name = os.path.basename(path)
    lines.append(f'{name}: page {page_mm:.1f} mm wide, printed at {printed_mm:g} mm (scale {scale:.4f})')
    if caps:
        lo = min(caps)
        good = lo[0] >= RULE['cap_mm'] - 1e-9
        ok &= good
        lines.append(f'  smallest capital/digit  {lo[0]:.2f} mm  ("{lo[1]}" at {lo[2]:.2f} pt, {lo[3]})  '
                     f'{len(caps)} glyphs  {"PASS" if good else "FAIL"}')
        small = sorted({(round(c[0], 2), c[1], round(c[2], 2)) for c in caps if c[0] < RULE['cap_mm'] - 1e-9})
        if small:
            lines.append('    below 2 mm: ' + ', '.join(f'"{c}" {s} pt ({h} mm)' for h, c, s in small[:12]))
    if dark:
        lo = min(dark)
        good = lo >= RULE['stroke_mm'] - 1e-9
        ok &= good
        lines.append(f'  thinnest dark stroke    {lo:.3f} mm  ({len(dark)} strokes; '
                     f'{sum(w < RULE["stroke_target_mm"] - 1e-9 for w in dark)} below the 0.22 mm target)  '
                     f'{"PASS" if good else "FAIL"}')
    if white:
        lines.append(f'  thinnest white rim      {min(white):.3f} mm  ({len(white)} marker rims)')
    if dpis:
        good = min(dpis) >= RULE['image_dpi']
        ok &= good
        lines.append(f'  raster parts            {len(dpis)}, lowest resolution {min(dpis):.0f} dpi printed  '
                     f'{"PASS" if good else "FAIL"}')
    if emb is not None:
        ok &= emb
        lines.append(f'  fonts embedded          {"all" if emb else "NOT ALL"}  {"PASS" if emb else "FAIL"}')
    lines.append(f'  {"PASS" if ok else "FAIL"}')
    return ok, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('pdfs', nargs='*')
    ap.add_argument('--width', type=float, help='printed width in mm for all files')
    ap.add_argument('--widths', help='CSV file: pdf file, printed width in mm')
    a = ap.parse_args()
    jobs = [(p, a.width) for p in a.pdfs]
    if a.widths:
        base = os.path.dirname(os.path.abspath(a.widths))
        for row in open(a.widths, encoding='utf-8'):
            if row.strip() and not row.startswith('#'):
                f, w = row.rsplit(',', 1)
                jobs.append((os.path.join(base, f.strip()), float(w)))
    allok = True
    for p, w in jobs:
        ok, lines = measure(p, w)
        allok &= ok
        print('\n'.join(lines))
    print('ALL FILES PASS' if allok else 'SOME FILES FAIL')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
