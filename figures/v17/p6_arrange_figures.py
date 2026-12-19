#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
IJHMT artwork v16. Compact in-panel keys, unchanged data and print widths.
Version history below describes the original scripts before the v15 and v16 layout changes.

p6_arrange_figures.py  --  Paper 6, Section 4.8 (pore arrangements): figures, tables and numbers from
                           the stage-1 and stage-2 results of p6_arrange.py          (script VERSION 2)
=================================================================================================
VERSION 8 (19 December 2026, afternoon) REPLACES version 7 (md5 f139062d). Only the drawing changes (review of
    the authors and a full referee-style review); every input, check, table and number is unchanged:
      - all figures: legends framed (thin grey frame, opaque white, square corners); minor ticks only on the
        bottom and left axes;
      - Fig_arrange_mesh, FigS6: the window size of each zoom written without a white box (white outline
        only), so that it hides less of the mesh; the colour bar centred under the gallery;
      - FigS6: triangle counts named by level ('triangles G5s: 68 902'; the dash for a level not computed
        is gone) and centred under the narrow panels;
      - Fig_arrange: the key names the scale bar ('200 nm (scale)'); 'BTE not computed';
      - Fig_arrange_maps, FigS7: the empty band above the colour bars removed.
    VERSION 7 (19 December 2026) REPLACES version 6 (md5 c35c1af4). Only the layout changes (legends inside the
    panels, no label on top of data); the artwork rules of version 6 are kept, and every input, check, table and
    number is unchanged (arrange_numbers.txt differs only in its version line):
      - Fig_arrange: (b) legend inside the panel, lower left (was above it; the axis starts at 0.05 for room);
        'bound 28 %' left of its line (it ran out of the panel); (c) the values beside or under their points,
        clear of the lines (axis to N = 6.5);
      - Fig_arrange_maps, FigS7: 'hot' and 'cold' under the first temperature strip, in the colours of the
        contacts (on the strip they covered a pore); the 100 nm scale bar and its label in the band between the
        two rows of pores; the 200 nm labels clear of their bars.
VERSION 6 (18 December 2026, evening) REPLACES version 5 (md5 4ca758b9). Only the drawing changes, after a stricter
    reading of point 1 of the journal's initial check, with every size measured at the width the figure is printed
    in the paper (Fig. 9 at 154.56 mm, Figs 10-11 at 168 mm, Supplement figures at 161 mm; the files are 160 mm
    wide); every input, check, table and number is unchanged (arrange_numbers.txt differs only in its version line;
    arrange_figures_checks.txt in block A1):
      - sub- and superscripts at 97 % of the text size (was 70 %): kappa_F/kappa_R, W m^-1 K^-1, W m^-2, ...
        at least 2 mm high printed;
      - no open symbols: Monte Carlo values (Fig_arrange b) and the staggered series (FigS5b) are filled;
        every data marker at least 1 mm across printed, white rims 0.65 pt;
      - all lines at least 0.65 pt (0.22 mm printed at 154.56 mm; were at least 0.5 pt): pore outlines,
        zoom boxes and their connecting lines, colour-bar outlines, ticks and axes; the mesh pictures stay
        raster images of the grid at 600 dpi;
      - check A1 lays out every text (sub- and superscripts included) and measures it at the printed width.
VERSION 5 (18 December 2026) REPLACES version 4 (md5 89e4c1ec, the run of 5 December 2026 that gave Figs 9-11
    of the submission HMT-D-26-09307). Only the drawing changes, to meet point 1 of the journal's initial check
    (artwork rules, see ARTWORK RULES below); every input, check, table and number is unchanged
    (arrange_numbers.txt differs only in its version line; arrange_figures_checks.txt gains check A1):
      - all text at least 9 pt (was 6.5-8 pt; panel letters 10 pt); layouts adjusted for the larger text;
      - all lines at least 0.5 pt, no transparency (the orange lines joining the zoom boxes to their insets);
      - no shading: the 10-90 % range of element sizes (Fig_arrange_mesh j, FigS6) is drawn as two dotted
        lines (was a light-blue band); the mesh pictures stay raster images of the grid (exempt, reported);
      - check A1: every saved figure is measured (text, lines, markers, shading); a figure that breaks a
        rule makes A1 fail.
VERSION 4 (1 December 2026) REPLACES version 3 (md5 e5216967, official MARWAN run 30 Nov ~03:20, output
    ead189b4). Only FigS6_meshes_variants changes: panel (b), the four-row variant of their Fig. 1, was left out
    because that variant has a G4s mesh only (the panel asked for G5s); it is now drawn on G4s and labelled so.
    Every other figure, table and number is unchanged (only the version line of arrange_numbers.txt).
VERSION 3 (30 November 2026, night) REPLACES version 2 (md5 2e775f63, official MARWAN run 30 Nov ~02:55,
output 73b40daa). Only Fig_arrange_maps (Fig. 11) changes, at Othman's request ("the best for me": the silicon
maps in the main text): with --stage2 it has EIGHT rows, the silicon basic and staggered arrays each directly
under its gray row, on the SAME colour scales, which are still set by the six gray rows exactly as before (so
the gray rows, the scales and arrange_numbers.txt are unchanged except the version line); the arrays of period
100 nm are shown over 300 nm of height (three periods; 500 nm before) so that the figure fits one page with its
caption; row labels horizontal (structure, then model; 'silicon' in the colour of Fig. 10); R printed under a
column heading. FigS7 (all three silicon rows) stays in the Supplement. Everything else as version 2.

VERSION 2 (30 November 2026) REPLACES version 1 (md5 fa8703cf, the version of the official MARWAN run of
28 Nov). Without --stage2 it gives the same tables and numbers as version 1 (checked: tab_arrange.tex
7ecc6ae3, tab_meshes.tex 0df1c7c6); what changes:
  - the mesh figures: two thin orange lines join each zoomed box to its inset (Othman, 30 Nov: they show
    which region each inset enlarges); the thousands separator is a plain space (the thin space is missing
    from STIXGeneral in matplotlib 3.9);
  - with --stage2 p6_arrange_stage2_results.zip (silicon, 29 Nov):
      Fig_arrange (b): silicon diamonds for the basic and staggered arrangements (x = 100 nm, h -> 0, their
                       convention); (c): the silicon cells in series (16 directions) next to the gray ones
      FigS7_arrange_maps_silicon.pdf/.png   Supplement S7: the silicon maps (basic, staggered, four cells),
                       same layout as Fig_arrange_maps, density scale from their own 99th percentile
      tab_arrange_si.tex                    the rows of Table 8 of the draft (silicon)
      arrange_numbers.txt                   gains a SILICON block (every silicon number of Section 4.8)
    and the checks G1-G5 (below).
    python3 p6_arrange_figures.py --zip p6_arrange_results.zip --meshes p6_arrange_meshes.zip \
                                  --stage2 p6_arrange_stage2_results.zip --out arrange_figs

WHAT IT DOES
    Reads p6_arrange_results.zip (written by run_p6_aws_arrange.sh) WITHOUT unzipping it, checks it,
    and writes into the output folder:
        Fig_arrange.pdf/.png         (a) the published arrangements drawn to scale, (b) rectification of
                                     this work (gray model, h -> 0) against the Monte Carlo values,
                                     (c) N reference cells in series against the law R1/N
        Fig_arrange_maps.pdf/.png    temperature, heat-flux magnitude and rectification density of the
                                     six arrangements whose fields were saved
        Fig_arrange_mesh.pdf/.png    the strip meshes (G5s) as solved: whole period of the basic arrangement,
                                     the 12.5 nm neck, a pore cut by the periodic boundary, element size
                                     against distance to the nearest wall
        with --meshes: Fig_arrange_mesh becomes the full-page main-text figure (the seven published
                                     arrangements coloured by element size, each with a zoom of the real
                                     triangles at its narrowest neck, plus three details), FigS6_meshes_variants
                                     (the interpretation variants and the cells in series), tab_meshes.tex
        FigS5b_directions.pdf/.png   Supplement S5b: kappa_eff and R of the basic and staggered
                                     arrangements against the number of directions (G4s)
        tab_arrange.tex              the rows of Table 7 of the draft
        arrange_numbers.txt          every number quoted in Section 4.8, with its source
        arrange_figures_checks.txt   the checks below, PASS/FAIL
    PDF at 600 dpi (vector text, rasterised maps), PNG at 300 dpi.

HOW TO RUN  (Python 3 with numpy and matplotlib; nothing else)
    python3 p6_arrange_figures.py --zip p6_arrange_results.zip --meshes p6_arrange_meshes.zip --out arrange_figs
        (--meshes is optional: the zip of work/arrange/meshes from the instance, for the Supplement figures)
    python3 p6_arrange_figures.py --selftest          # synthetic data; tests the script itself

CHECKS (fixed 27 November 2026, before the stage-1 results were seen)
    F1  presence: the 42 case files of stage 1, the 6 field files, arrange_summary.json, table_arrange.csv
    F2  every case converged, Schur residual <= 1e-10
    F3  each case consistent with itself: R = 100 (kF - kR)/max(kF, kR) and the convention of
        Chakraborty et al. 100 (kF/kR - 1) recomputed within 1e-9 (relative); kappa_eff = k / (H/Lx)
    F4  the h -> 0 values recomputed here (two-level, first order in h) equal table_arrange.csv
        within 1e-9, and the published values in that table equal the ones copied below
    F5  each field file: rectification density + contact part = the case's R_2nd within 1e-8
        (relative); temperatures within the contact temperatures (290 - 310 K, 1e-6 K tolerance);
        domain integral of the x heat flux, times Lx, over the bias within 5 % of kF (units and the
        right field; the cell-centred flux is not exactly the face flux of the upwind scheme: about
        2 % on the coarse test meshes)
    F6  the pores stored with each published case: their number and radius as in p6_chak.py
    F7  the figures are written and every quoted number is finite
    F9  (with --meshes) each mesh file has exactly the number of triangles of every case that used it
    F8  each published structure: |R(G5s)/R(G4s) - 1| <= 5 % (the two levels must agree far better
        than 8 and 32 directions do, about 20 % for these arrays; a level run with the wrong number
        of directions would fail here)
    G1-G5 (version 2, fixed 30 Nov 2026 before any silicon figure was drawn; with --stage2):
    G1  presence: the 22 stage-2 case files, the 3 silicon field files, arrange_stage2_summary.json,
        table_arrange_stage2.csv
    G2  every stage-2 case converged, residual <= 1e-10, and nd_used = nd (the solver used the planned
        number of directions)
    G3  each stage-2 case consistent with itself (as F3)
    G4  the silicon h -> 0 values (R, their convention, kappa_eff) and the gray 16-direction h -> 0 values
        (stage 1) recomputed here equal table_arrange_stage2.csv within 1e-9; every rule of
        arrange_stage2_summary.json passed
    G5  the silicon field files consistent with their cases (as F5)
    Expected missing (decided 28 Nov 2026 from the run logs, before the figures were drawn): the graded
    triangle on both levels (gray_G100_G4s_nd16, gray_G100_G5s_nd16). SciPy's SuperLU could not store the
    factors of its 3.7 and 7.2 million unknowns ("Can't expand MemType ... jcol 3698445" of 3705024 on G4s);
    F1, F4, F6 and F8 count it as missing by decision, not as a failure.
    A failed check is reported; the figures are still drawn (marked nowhere) so that the failure can
    be inspected, and the script ends with exit status 1.

Prepared with Claude for O. Soubai (ELLIT Lab, EST Tetouan, Abdelmalek Essaadi University), 27 November 2026;
version 2: 30 November 2026.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import sys
import zipfile

import numpy as np

VERSION = 8

# ---------------------------------------------------------------------------------------------------
# what stage 1 contains (copied from p6_arrange.py version 2 and p6_chak.py; F1, F4, F6 compare)
# ---------------------------------------------------------------------------------------------------
PUBLISHED = {'A200': 11.0, 'A100': 18.0, 'B200': 20.0, 'B100': 28.0, 'C200': 24.0, 'C100': 35.0,
             'D200': 31.0, 'D100': 44.0, 'E100': 22.0, 'F100': 45.0, 'G100': 31.0}
PUBLISHED_STRUCTS = ['A100', 'A200', 'B100', 'B200', 'C100', 'C200', 'D100', 'D200', 'E100', 'F100', 'G100']
TRIANGULAR = ('E100', 'F100', 'G100')
ND_PUB = {s: (16 if s in TRIANGULAR else 32) for s in PUBLISHED_STRUCTS}
PORES = {'A': 4, 'B': 4, 'C': 4, 'D': 4, 'E': 15, 'F': 15, 'G': 36}       # per period (F6)
R_PORE = 25.0
NAMES = {'A': 'Basic', 'B': 'Compressed', 'C': 'Staggered', 'D': 'Compr.-staggered',
         'E': 'Right triangle', 'F': 'Triangle', 'G': 'Graded triangle'}


def stage1_cases():
    c = ['T3', 'T4', 'T5', 'S1']
    c += [f'gray_{s}_G4s_nd{nd}' for s in ('A100', 'C100') for nd in (8, 16, 32, 64)]
    for s in PUBLISHED_STRUCTS:
        for lev in ('G4s', 'G5s'):
            k = f'gray_{s}_{lev}_nd{ND_PUB[s]}'
            if k not in c:
                c.append(k)
    c += ['gray_A100c_G5s_nd32', 'gray_A100s_G4s_nd16']
    c += [f'gray_{s}_G5s_nd32' for s in ('ref1', 'N2', 'N4', 'S1')]
    c += [f'gray_{s}_G5s_nd16' for s in ('A100', 'C100', 'N2', 'N4')]
    return c


CASES = stage1_cases()
EXPECTED_MISSING = {'gray_G100_G4s_nd16': 'SuperLU could not store the factors (3.7 million unknowns)',
                    'gray_G100_G5s_nd16': 'SuperLU could not store the factors (7.2 million unknowns)'}
FIELD_CASES = ['gray_A100_G5s_nd32', 'gray_C100_G5s_nd32', 'gray_D100_G5s_nd32', 'gray_E100_G5s_nd16',
               'gray_F100_G5s_nd16', 'gray_N4_G5s_nd32']
MAP_ROWS = [('gray_A100_G5s_nd32', 'Basic', 'gray'), ('gray_C100_G5s_nd32', 'Staggered', 'gray'),
            ('gray_D100_G5s_nd32', 'Compr.-stagg.', 'gray'), ('gray_E100_G5s_nd16', 'Right triangle', 'gray'),
            ('gray_F100_G5s_nd16', 'Triangle', 'gray'), ('gray_N4_G5s_nd32', 'Four cells', 'gray')]
TL, TC = 310.0, 290.0
# ---- stage 2 (p6_arrange version 3, run 28-29 Nov 2026): silicon (log8, 37 groups) -- version 2 of this script
STAGE2_CASES = ([f'Si_{s}_{lev}_nd16' for s in ('A100', 'C100') for lev in ('G4s', 'G5s')]
                + [f'Si_{s}_G5s_nd16' for s in ('ref1', 'N2', 'N4')]
                + [f'Si_{s}_G1s_nd{nd}' for s in ('A100', 'C100') for nd in (16, 32)]
                + ['T4_v3', 'gray_ref1_G5s_nd16']
                + [f'gray_{s}_{lev}_nd{nd}' for s in ('A100', 'C100') for lev in ('G1s', 'G2s') for nd in (16, 32)]
                + ['gray_A100_G4s_nd16_v3'])
SI_FIELD_CASES = ['Si_A100_G5s_nd16', 'Si_C100_G5s_nd16', 'Si_N4_G5s_nd16']
SI_MAP_ROWS = [('Si_A100_G5s_nd16', 'Basic', 'silicon'), ('Si_C100_G5s_nd16', 'Staggered', 'silicon'),
               ('Si_N4_G5s_nd16', 'Four cells', 'silicon')]
# version 3: Fig. 11 with stage 2 = each silicon array under its gray row (same colour scales, set by MAP_ROWS)
MAP_ROWS_WITH_SI = [MAP_ROWS[0], SI_MAP_ROWS[0], MAP_ROWS[1], SI_MAP_ROWS[1]] + MAP_ROWS[2:]
BOUND_OURS = 22.0      # Eq. (bound) of the paper with the mean free paths of Chakraborty et al., our convention (%)

# ---------------------------------------------------------------------------------------------------
# style: the palette and fonts of p6_figures.py (same paper)
# ---------------------------------------------------------------------------------------------------
CAT = ['#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#e87ba4', '#008300', '#eda100']
BLUE, ORANGE, AQUA, VIOLET = CAT[:4]
SILICON = AQUA                         # version 2: the silicon results (diamonds)
HOT, COLD = '#e34948', '#2a78d6'
INK, INK2, INK3, HAIR = '#000000', '#3d3c39', '#7d7b75', '#d9d8d2'
SEQ = ['#86b6ef', '#6da7ec', '#5598e7', '#3987e5', '#2a78d6', '#256abf', '#1c5cab', '#184f95',
       '#104281', '#0d366b']
DIV = ['#0d366b', '#1c5cab', '#3987e5', '#86b6ef', '#cde2fb', '#f0efec', '#f9cfc9', '#ef9389',
       '#e34948', '#b42a2a', '#7a1a1a']
MM = 1 / 25.4


def mpl():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib._mathtext as _mathtext       # version 11 / 6: sub- and superscripts at 97 % of
    _mathtext.SHRINK_FACTOR = SCRIPT_SCALE          # the text size (>= 2 mm printed; matplotlib: 70 %)
    plt.rcParams.update({
        'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 9,
        'axes.labelsize': 9.5, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
        'legend.frameon': True, 'legend.framealpha': 1.0, 'legend.fancybox': False,   # v13: framed legends
        'legend.edgecolor': INK3, 'legend.borderpad': 0.4, 'legend.handlelength': 2.2,
        'legend.labelspacing': 0.3, 'legend.handletextpad': 0.5, 'legend.borderaxespad': 0.5,
        'pdf.fonttype': 42, 'axes.linewidth': 0.65, 'axes.edgecolor': INK, 'axes.labelcolor': INK,
        'axes.labelpad': 2.5, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True,
        'ytick.right': True, 'xtick.minor.visible': True, 'ytick.minor.visible': True, 'xtick.color': INK,
        'xtick.minor.top': False, 'ytick.minor.right': False,     # v8: minor ticks on the bottom and left only
        'ytick.color': INK, 'xtick.major.size': 3.2, 'ytick.major.size': 3.2, 'xtick.minor.size': 1.8,
        'ytick.minor.size': 1.8, 'xtick.major.width': 0.65, 'ytick.major.width': 0.65,
        'xtick.minor.width': 0.65, 'ytick.minor.width': 0.65, 'xtick.major.pad': 2.5, 'ytick.major.pad': 2.5,
        'lines.linewidth': 1.1, 'lines.markersize': 3.8, 'savefig.facecolor': 'white',
        'axes.titlesize': 10, 'axes.titleweight': 'bold'})
    return plt


def panel(ax, letter, text=None):
    ax.set_title(f'({letter})', loc='left', fontsize=10, fontweight='bold', color=INK, pad=3)
    if text:
        ax.text(1.0, 1.0, text, transform=ax.transAxes, ha='right', va='bottom', fontsize=9, color=INK2)


# =====================================================================================================
# ARTWORK RULES OF THE JOURNAL (check A1; added 18 December 2026, tightened the same evening)
#   International Journal of Heat and Mass Transfer, initial check of manuscript HMT-D-26-09307
#   (18 Dec 2026), point 1: "Make the height of the smallest capital letters and numerals at least 2 mm
#   and make the diameter of each data point at least 1 mm. Make a curve's linewidth at least 0.18 mm
#   (0.5 point). Avoid small open symbols, shading, and cross-hatching in figures."
#
#   Every figure is checked when it is saved, AT THE WIDTH IT IS PRINTED IN THE PAPER (PRINT_MM below;
#   the PDF pages are 160 mm wide and the paper scales them to 168 mm in the main text, 161 mm in the
#   Supplement and 154.56 mm for Fig. 9):
#     capitals and digits  >= 2.0 mm high, sub- and superscripts included: the glyphs of every text are
#                          laid out (mathtext too) and each capital or digit is measured as
#                          font size x 0.653 em (the lowest capital of the STIX fonts used: italic 'B');
#                          sub- and superscripts are set at SCRIPT_SCALE = 97 % of the text size
#                          (matplotlib uses 70 %, which gave 1.5-1.6 mm)
#     data markers         filled only (open symbols are not used); visible diameter >= 1.0 mm printed;
#                          a white rim around a filled marker (>= 0.65 pt) is not counted in the diameter
#     lines                >= 0.65 pt in the file (0.22 mm printed at 154.56 mm, 0.24 mm at 168 mm):
#                          curves, axes, ticks, outlines, error bars, arrows, contour lines, marker rims
#     no shading           no filled bands or tinted areas, no transparency, no hatching; colour maps of
#                          computed fields and colour bars are data, not shading
#   Mesh pictures (thousands of triangle edges) and the colour maps are raster images at 600 dpi in the
#   PDF (>= 500 dpi at the printed size, the journal's rule for combination artwork); they are reported
#   and not measured as lines.
#   save() lays the figure out, raises any line width, white rim or text size below the minimum (a safety
#   net; the drawing code already uses these sizes), then checks again; open markers, shading, hatching
#   and transparency are not repaired automatically and make A1 fail.
# =====================================================================================================
MM_PT = 25.4 / 72.0                        # one point in mm
ART_MIN = {'cap_mm': 2.0, 'line_pt': 0.65, 'marker_mm': 1.0}
GLYPH_EM = 0.653                           # lowest capital/digit height of the STIX fonts used (italic 'B')
SCRIPT_SCALE = 0.97                        # size of sub- and superscripts relative to their text
PRINT_MM = {'Fig_arrange_mesh': 154.56,                 # Fig. 9 (0.92 of the main text width)
            'FigS6_meshes_variants': 161.0, 'FigS5b_directions': 161.0,   # Figs S1, S2
            'FigS7_arrange_maps_silicon': 161.0}           # Fig. S3 (Supplement text width)
DEFAULT_PRINT_MM = 168.0                   # main text width of the manuscript
LINE_MARKERS = {'_', '|', 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11}      # tick and cap markers (strokes, not points)
ARTWORK = []                               # one entry per saved figure, reported as check A1


def _rgba(c):
    """Colour as an (r, g, b, a) tuple; anything that is not a colour counts as transparent."""
    from matplotlib.colors import to_rgba
    try:
        return to_rgba(c)
    except (ValueError, TypeError):
        return (0.0, 0.0, 0.0, 0.0)


def _blank(s):
    """True for the 'no line' / 'no marker' values of matplotlib."""
    return s is None or (isinstance(s, str) and s.strip().lower() in ('', 'none', ' '))


def _whiteish(c):
    r, g, b, a = _rgba(c)
    return a == 0.0 or min(r, g, b) > 0.97


def _glyph_sizes(t):
    """Font sizes (pt) of the capitals and digits a text object draws, sub- and superscripts included."""
    s = t.get_text()
    if not s.strip():
        return []
    s2, ismath = t._preprocess_math(s)
    if ismath:                                 # lay the formula out as matplotlib draws it
        from matplotlib.mathtext import MathTextParser
        vp = MathTextParser('path').parse(s2, dpi=72, prop=t.get_fontproperties())
        return [g[1] for g in vp.glyphs if chr(g[2]).isdigit() or chr(g[2]).isupper()]
    return [t.get_fontsize()] if any(ch.isdigit() or ch.isupper() for ch in s) else []


def _marker_diameter(ms, mew, fc, ec):
    """Visible diameter (pt) of a filled marker: a white rim is not counted, a coloured rim is."""
    if _rgba(ec)[3] == 0.0 or mew <= 0:
        return ms
    return ms - mew if _whiteish(ec) else ms + mew


def _artwork(fig, scale, fix):
    """Walk every element of the figure.  scale = printed width / file width.  fix=True raises line widths,
    rims and text sizes that are below the minima; fix=False only measures.  Returns (problems, smallest
    sizes found, raster images)."""
    import matplotlib.collections as mcoll
    import matplotlib.lines as mlines
    import matplotlib.patches as mpatches
    import matplotlib.text as mtext
    need_glyph = ART_MIN['cap_mm'] / (GLYPH_EM * MM_PT * scale)       # smallest glyph size allowed (pt)
    need_marker = ART_MIN['marker_mm'] / (MM_PT * scale)               # smallest visible marker (pt)
    problems, low, raster = [], {'glyph': 99.0, 'line': 99.0, 'marker': 99.0}, 0
    ticklines, cbar_axes = set(), set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            for t in axis.get_major_ticks() + axis.get_minor_ticks():
                ticklines.update((id(t.tick1line), id(t.tick2line)))
        if getattr(ax, '_colorbar', None) is not None:
            cbar_axes.add(id(ax))
    skip = {id(fig.patch)} | {id(ax.patch) for ax in fig.axes}

    def line_width(w, what, setter):
        if fix and 0 < w < ART_MIN['line_pt']:
            setter(ART_MIN['line_pt'])
            w = ART_MIN['line_pt']
        if w > 0:
            low['line'] = min(low['line'], w)
            if w < ART_MIN['line_pt'] - 1e-9:
                problems.append(f'{what} {w:.2f} pt')

    def marker(o, ms, mew, fc, ec, set_ms, set_mew, what):
        if not _whiteish(fc):                                  # filled marker
            if fix and _rgba(ec)[3] > 0 and 0 < mew < ART_MIN['line_pt']:
                set_mew(ART_MIN['line_pt'])
                mew = ART_MIN['line_pt']
            d = _marker_diameter(ms, mew, fc, ec)
            if fix and d < need_marker:
                ms += need_marker - d
                set_ms(ms)
                d = need_marker
            low['marker'] = min(low['marker'], d)
            if d < need_marker - 1e-9:
                problems.append(f'{what} {d * MM_PT * scale:.2f} mm')
            if _rgba(ec)[3] > 0 and 0 < mew < ART_MIN['line_pt'] - 1e-9:
                problems.append(f'{what} rim {mew:.2f} pt')
        elif not _whiteish(ec):
            problems.append(f'open {what}')

    for o in fig.findobj():
        if not o.get_visible():
            continue
        if o.get_gid() == 'mesh' or (not isinstance(o, mtext.Text) and o.get_rasterized()):
            raster += 1                                        # mesh pictures and colour maps: 600 dpi images
            continue
        if isinstance(o, mtext.Text):
            g = _glyph_sizes(o)
            if not g:
                continue
            if fix and min(g) < need_glyph:
                o.set_fontsize(o.get_fontsize() * need_glyph / min(g) + 1e-6)
                g = _glyph_sizes(o)
            low['glyph'] = min(low['glyph'], min(g))
            if min(g) < need_glyph - 1e-9:
                problems.append(f'text {o.get_text()[:24]!r} {min(g) * GLYPH_EM * MM_PT * scale:.2f} mm')
        elif isinstance(o, mlines.Line2D):
            if id(o) in ticklines:                                    # tick marks: their stroke width
                line_width(o.get_markeredgewidth(), 'tick', o.set_markeredgewidth)
                continue
            if o.get_alpha() is not None and o.get_alpha() < 1.0:
                problems.append('transparent line or marker')
            if not _blank(o.get_linestyle()) and o.get_linewidth() > 0:
                line_width(o.get_linewidth(), 'line', o.set_linewidth)
            m = o.get_marker()
            if m is None or (isinstance(m, str) and _blank(m)):
                continue
            if m in LINE_MARKERS:                                       # error-bar caps and the like
                line_width(o.get_markeredgewidth(), 'cap', o.set_markeredgewidth)
                continue
            marker(o, o.get_markersize(), o.get_markeredgewidth(), o.get_markerfacecolor(),
                   o.get_markeredgecolor(), o.set_markersize, o.set_markeredgewidth, 'marker')
        elif isinstance(o, mpatches.Patch):
            if id(o) in skip:
                continue
            if o.get_hatch():
                problems.append('hatching')
            fc, ec = _rgba(o.get_facecolor()), _rgba(o.get_edgecolor())
            in_cbar = o.axes is not None and id(o.axes) in cbar_axes
            if fc[3] > 0 and not in_cbar:
                if fc[3] < 1.0:
                    problems.append('transparent fill')
                elif not _whiteish(fc) and min(fc[:3]) > 0.75:
                    problems.append(f'shaded area (fill {fc[0]:.2f},{fc[1]:.2f},{fc[2]:.2f})')
            if ec[3] > 0 and o.get_linewidth() > 0:
                line_width(o.get_linewidth(), 'outline', o.set_linewidth)
        elif isinstance(o, mcoll.Collection):
            if o.get_hatch():
                problems.append('hatching')
            ecs = o.get_edgecolors()
            lws = list(o.get_linewidths())
            stroked = len(ecs) and max(c[3] for c in ecs) > 0 and len(lws) and max(lws) > 0
            if stroked and (isinstance(o, mcoll.LineCollection) or o.get_array() is None):
                w = float(min(x for x in lws if x > 0))      # contour lines, error bars, dividers, rims
                line_width(w, 'line', lambda v: o.set_linewidths([max(x, v) if x > 0 else x for x in lws]))
            if o.get_array() is not None:                               # colour map of a computed field
                continue
            if isinstance(o, mcoll.PathCollection):                     # scatter markers
                s = o.get_sizes()
                if len(s):
                    fcs = o.get_facecolors()
                    filled = len(fcs) and not all(_whiteish(c) for c in fcs)
                    marker(o, float(np.sqrt(min(s))), float(min(lws)) if len(lws) else 0.0,
                           fcs[0] if filled else 'none', ecs[0] if len(ecs) else 'none',
                           lambda v: o.set_sizes(np.maximum(s, v ** 2)), lambda v: o.set_linewidths([v]),
                           'scatter marker')
            elif not isinstance(o, mcoll.LineCollection):
                fcs = o.get_facecolors()
                if len(fcs) and max(c[3] for c in fcs) > 0:
                    problems.append('shaded area (filled collection)')
    return problems, low, raster


def artwork_check(fig, name):
    """Lay the figure out, raise anything below the minima, check it again and record the verdict (A1)."""
    import matplotlib.legend as mlegend
    for lg in fig.findobj(mlegend.Legend):                  # v13: every legend framed alike (0.65 pt, grey)
        if lg.get_frame_on():
            lg.get_frame().set_linewidth(0.65)
            lg.get_frame().set_edgecolor(INK3)
    w_mm = fig.get_size_inches()[0] * 25.4
    p_mm = PRINT_MM.get(name, DEFAULT_PRINT_MM)
    scale = p_mm / w_mm
    fig.canvas.draw()
    _artwork(fig, scale, fix=True)
    fig.canvas.draw()
    problems, low, raster = _artwork(fig, scale, fix=False)
    cap = low['glyph'] * GLYPH_EM * MM_PT * scale
    txt = (f'{name:<28} printed {p_mm:g} mm (x{scale:.3f}): smallest capital/digit {cap:.2f} mm '
           f'(sub/superscripts included), thinnest line {low["line"] * MM_PT * scale:.3f} mm, smallest marker '
           + (f'{low["marker"] * MM_PT * scale:.2f} mm' if low['marker'] < 99 else '-') + ', open markers 0'
           + (f'; {raster} raster images (600 dpi)' if raster else ''))
    uniq = sorted(set(problems))
    if any(u.startswith('open') for u in uniq):
        txt = txt.replace(', open markers 0', ', OPEN MARKERS')
    ARTWORK.append((name, not uniq, txt + ('' if not uniq else '; PROBLEMS: ' + '; '.join(uniq[:6]))))



# v15. Keep keys within the axes and preserve the original page dimensions.

def _inside(ax, handles, labels, loc, length=1.28, inset=0.48, **kwargs):
    """Compact unboxed legend with a fixed inset from the panel edge."""
    return ax.legend(handles, labels, loc=loc, frameon=False, fontsize=9,
                     handlelength=length, handletextpad=0.32, labelspacing=0.18,
                     borderpad=0.05, borderaxespad=inset, columnspacing=0.8, **kwargs)


def save(fig, out, name):
    """Check the artwork rules (A1), then write the figure as PDF (vector text, raster parts at 600 dpi)
    and PNG (300 dpi)."""
    artwork_check(fig, name)
    fig.savefig(os.path.join(out, name + '.pdf'), dpi=600)
    fig.savefig(os.path.join(out, name + '.png'), dpi=300)


def cmap_from(colours, name):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(name, colours)


def minus(s):
    return s.replace('-', '−')


# ---------------------------------------------------------------------------------------------------
# reading
# ---------------------------------------------------------------------------------------------------
class Results:
    """The results zip (or a folder with the same layout): case json files, field files, summary."""

    def __init__(self, path):
        self.path = path
        self.zip = zipfile.ZipFile(path) if os.path.isfile(path) else None
        self.names = set(self.zip.namelist()) if self.zip else None

    def _find(self, rel):
        if self.zip is None:
            p = os.path.join(self.path, rel)
            return p if os.path.exists(p) else None
        for n in (rel, 'p6_tempmap/' + rel):
            if n in self.names:
                return n
        return None

    def read(self, rel):
        n = self._find(rel)
        if n is None:
            return None
        if self.zip is None:
            with open(n, 'rb') as f:
                return f.read()
        return self.zip.read(n)

    def case(self, name):
        b = self.read(f'work/arrange/{name}.json')
        return json.loads(b) if b else None

    def field(self, name):
        b = self.read(f'work/arrange/fields/{name}.npz')
        if b is None:
            return None
        with np.load(io.BytesIO(b), allow_pickle=False) as f:
            return {k: f[k] for k in f.files}

    def summary(self, name='arrange_summary.json'):
        b = self.read(name)
        return json.loads(b) if b else None

    def table(self, name='table_arrange.csv'):
        b = self.read(name)
        if b is None:
            return None
        return list(csv.DictReader(io.StringIO(b.decode())))

    def md5(self):
        if self.zip is None:
            return 'folder'
        with open(self.path, 'rb') as f:
            return hashlib.md5(f.read()).hexdigest()


def h0_two(points):
    """Two-level first-order value h -> 0 (as p6_figures.h0_two and p6_sizemap.extrapolate)."""
    (h2, y2), (h1, y1) = sorted(points)
    return (h1 * y2 - h2 * y1) / (h1 - h2)


def h0_case(res, s, key):
    nd = ND_PUB[s]
    a, b = res[f'gray_{s}_G4s_nd{nd}'], res[f'gray_{s}_G5s_nd{nd}']
    return h0_two([(a['h'], a[key]), (b['h'], b[key])])


# ---------------------------------------------------------------------------------------------------
# field helpers
# ---------------------------------------------------------------------------------------------------
def nodal(F, v):
    """Cell values averaged to the nodes (area-weighted), for smooth maps."""
    tri, area = F['triangles'], F['area']
    acc = np.zeros(len(F['nodes']))
    w = np.zeros(len(F['nodes']))
    for k in range(3):
        np.add.at(acc, tri[:, k], v * area)
        np.add.at(w, tri[:, k], area)
    return acc / np.maximum(w, 1e-300)


def field_quantities(F):
    """Node arrays in nm and the three mapped quantities: T_F (K), |J_F| / mean flux, r_c (% per (100 nm)^2)."""
    Lx = float(F['Lx_nm'])
    H = float(F['H_nm'])
    xy = F['nodes'] * Lx                                    # p6_strip scales the coordinates by 1/Lx
    T = nodal(F, F['T_F'])
    I = float(np.sum(F['J_F'][:, 0] * F['area']))           # current (scaled units): integral of J_x
    jbar = I / (H / Lx)                                     # mean flux over the full cross-section
    jm = nodal(F, np.hypot(F['J_F'][:, 0], F['J_F'][:, 1]) / jbar)
    rc = nodal(F, F['density'] / (F['area'] * Lx * Lx / 1.0e4))
    return dict(xy=xy, tri=F['triangles'], T=T, J=jm, rc=rc, Lx=Lx, H=H, I=I)


def tile(q, ntile):
    """Repeats a strip field ntile times in y (period H) for display."""
    n = len(q['xy'])
    xy = np.vstack([q['xy'] + [0.0, k * q['H']] for k in range(ntile)])
    tri = np.vstack([q['tri'] + k * n for k in range(ntile)])
    out = dict(q)
    out.update(xy=xy, tri=tri, **{k: np.tile(q[k], ntile) for k in ('T', 'J', 'rc')})
    return out


def pore_patches(ax, pores, H, frame_h, lw=0.65, face='white'):
    """Circles of the pores and of their periodic images inside a frame of height frame_h (nm)."""
    from matplotlib.patches import Circle
    nimg = int(math.ceil(frame_h / H)) + 1
    for x, y, r in pores:
        for k in range(-1, nimg + 1):
            yy = y + k * H
            if yy + r < 0 or yy - r > frame_h:
                continue
            ax.add_patch(Circle((x, yy), r, facecolor=face, edgecolor=INK, lw=lw, zorder=5, clip_on=True))


# ---------------------------------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------------------------------
def run_checks(R, log):
    ok = {}
    res = {n: R.case(n) for n in CASES}
    missing = [n for n, r in res.items() if r is None]
    fields = {n: R.field(n) for n in FIELD_CASES}
    fmiss = [n for n, f in fields.items() if f is None]
    summ, table = R.summary(), R.table()
    unexpected = [n for n in missing if n not in EXPECTED_MISSING]
    ok['F1'] = not unexpected and not fmiss and summ is not None and table is not None
    for n in missing:
        if n in EXPECTED_MISSING:
            log(f'      expected missing: {n} ({EXPECTED_MISSING[n]})')
    missing = unexpected
    log(f'F1  {pf(ok["F1"])}  {len(CASES) - len(missing) - len(EXPECTED_MISSING)}/{len(CASES) - len(EXPECTED_MISSING)} case files (+ {len(EXPECTED_MISSING)} expected missing), '
        f'{len(FIELD_CASES) - len(fmiss)}/{len(FIELD_CASES)} field files, summary '
        f'{"yes" if summ else "no"}, table {"yes" if table else "no"}'
        + (f'; missing: {", ".join(missing + fmiss)}' if missing or fmiss else ''))
    have = {n: r for n, r in res.items() if r is not None}
    bad = [n for n, r in have.items()
           if not (r.get('converged') and r.get('schur', {}).get('worst_residual', 0.0) <= 1e-10)]
    ok['F2'] = not bad
    log(f'F2  {pf(ok["F2"])}  converged with residual <= 1e-10: {len(have) - len(bad)}/{len(have)}'
        + (f'; not: {", ".join(bad)}' if bad else ''))
    worst, wname = 0.0, '-'
    for n, r in have.items():
        kF, kR = r['kF'], r['kR']
        d = [abs(100 * (kF - kR) / max(kF, kR) / r['R'] - 1) if r['R'] else 0.0]
        if 'R_chakraborty_convention' in r:
            d.append(abs(100 * (kF / kR - 1) / r['R_chakraborty_convention'] - 1) if r['R_chakraborty_convention'] else 0.0)
            d.append(abs(r['kappa_eff_F'] * (r['H_nm'] / r['Lx_nm']) / kF - 1))
        if max(d) > worst:
            worst, wname = max(d), n
    ok['F3'] = worst <= 1e-9
    log(f'F3  {pf(ok["F3"])}  R, convention of Chakraborty et al. and kappa_eff recomputed: largest relative '
        f'difference {worst:.1e} ({wname})')
    worst4, wpub = 0.0, 0.0
    if table:
        for row in table:
            s = row['structure']
            try:
                v = h0_case(have, s, 'R_chakraborty_convention')
                worst4 = max(worst4, abs(v - float(row['R_h0'])))
                worst4 = max(worst4, abs(h0_case(have, s, 'kappa_eff_F') - float(row['kappa_F_h0'])))
            except KeyError:
                worst4 = float('inf')
            wpub = max(wpub, abs(float(row['R_published']) - PUBLISHED[s]))
        n_exp = sum(1 for s in PUBLISHED_STRUCTS if f'gray_{s}_G4s_nd{ND_PUB[s]}' not in EXPECTED_MISSING)
        ok['F4'] = worst4 <= 1e-9 and wpub == 0.0 and len(table) == n_exp
    else:
        ok['F4'] = False
    log(f'F4  {pf(ok["F4"])}  h -> 0 recomputed vs table_arrange.csv: largest difference {worst4:.1e}; '
        f'published values identical: {wpub == 0.0}; rows {len(table) if table else 0}')
    f5 = True
    for n, F in fields.items():
        if F is None or n not in have:
            f5 = False
            continue
        r = have[n]
        tot = float(F['density'].sum() + F['contact_part'])
        d_sum = abs(tot / r['R_2nd'] - 1)
        tmin, tmax = float(min(F['T_F'].min(), F['T_R'].min())), float(max(F['T_F'].max(), F['T_R'].max()))
        q = field_quantities(F)
        d_flux = abs(q['I'] * (q['Lx'] * 1e-9) / (TL - TC) / r['kF'] - 1)   # integral over scaled area x Lx (m)
        good = d_sum <= 1e-8 and tmin >= TC - 1e-6 and tmax <= TL + 1e-6 and d_flux <= 0.05
        f5 &= good
        log(f'      {n:22s} density sum {d_sum:.1e}, T in [{tmin:.4f}, {tmax:.4f}] K, flux/kF - 1 = '
            f'{d_flux:+.2e}  {pf(good)}')
    ok['F5'] = f5
    log(f'F5  {pf(ok["F5"])}  field files consistent with their cases')
    f6 = True
    for s in PUBLISHED_STRUCTS:
        for lev in ('G4s', 'G5s'):
            nm = f'gray_{s}_{lev}_nd{ND_PUB[s]}'
            r = have.get(nm)
            if r is None:
                f6 &= nm in EXPECTED_MISSING
                continue
            p = r['mesh']['pores']
            f6 &= len(p) == PORES[s[0]] and all(abs(c[2] - R_PORE) < 1e-12 for c in p) and r['Lx_nm'] == 1000.0
    ok['F6'] = f6
    log(f'F6  {pf(ok["F6"])}  pores of the published cases: number per period and radius as in p6_chak.py')
    f8, w8, n8 = True, 0.0, '-'
    for s in PUBLISHED_STRUCTS:
        a, b = have.get(f'gray_{s}_G4s_nd{ND_PUB[s]}'), have.get(f'gray_{s}_G5s_nd{ND_PUB[s]}')
        if not (a and b):
            f8 &= f'gray_{s}_G4s_nd{ND_PUB[s]}' in EXPECTED_MISSING
            continue
        d = abs(b['R'] / a['R'] - 1)
        if d > w8:
            w8, n8 = d, s
    ok['F8'] = f8 and w8 <= 0.05
    log(f'F8  {pf(ok["F8"])}  published structures, |R(G5s)/R(G4s) - 1|: largest {100 * w8:.1f} % ({n8})')
    return ok, have, fields, summ, table


def check_fields(fields, have, names, log):
    """F5 / G5: density + contact part = R_2nd, temperatures inside the contact temperatures, flux vs kF."""
    good_all = True
    for n in names:
        F = fields.get(n)
        if F is None or n not in have:
            good_all = False
            continue
        r = have[n]
        tot = float(F['density'].sum() + F['contact_part'])
        d_sum = abs(tot / r['R_2nd'] - 1)
        tmin, tmax = float(min(F['T_F'].min(), F['T_R'].min())), float(max(F['T_F'].max(), F['T_R'].max()))
        q = field_quantities(F)
        d_flux = abs(q['I'] * (q['Lx'] * 1e-9) / (TL - TC) / r['kF'] - 1)
        good = d_sum <= 1e-8 and tmin >= TC - 1e-6 and tmax <= TL + 1e-6 and d_flux <= 0.05
        good_all &= good
        log(f'      {n:22s} density sum {d_sum:.1e}, T in [{tmin:.4f}, {tmax:.4f}] K, flux/kF - 1 = '
            f'{d_flux:+.2e}  {pf(good)}')
    return good_all


def run_checks2(R2, res1, log):
    """Version 2: checks of the stage-2 zip (silicon), fixed 30 Nov 2026 before any silicon figure was drawn.
    G1 presence (22 cases, 3 silicon field files, arrange_stage2_summary.json, table_arrange_stage2.csv);
    G2 every case converged with residual <= 1e-10 and nd_used = nd; G3 each case consistent with itself (as F3);
    G4 the silicon h -> 0 values (R, their convention, kappa_eff) and the gray 16-direction h -> 0 values
    (from stage 1) recomputed here equal table_arrange_stage2.csv within 1e-9, and every rule of
    arrange_stage2_summary.json passed; G5 the silicon field files (as F5)."""
    ok = {}
    res = {n: R2.case(n) for n in STAGE2_CASES}
    missing = [n for n, r in res.items() if r is None]
    fields = {n: R2.field(n) for n in SI_FIELD_CASES}
    fmiss = [n for n, f in fields.items() if f is None]
    summ, table = R2.summary('arrange_stage2_summary.json'), R2.table('table_arrange_stage2.csv')
    ok['G1'] = not missing and not fmiss and summ is not None and table is not None
    log(f'G1  {pf(ok["G1"])}  stage 2: {len(STAGE2_CASES) - len(missing)}/{len(STAGE2_CASES)} case files, '
        f'{len(SI_FIELD_CASES) - len(fmiss)}/{len(SI_FIELD_CASES)} field files, summary {"yes" if summ else "no"}, '
        f'table {"yes" if table else "no"}' + (f'; missing: {", ".join(missing + fmiss)}' if missing or fmiss else ''))
    have = {n: r for n, r in res.items() if r is not None}
    bad = [n for n, r in have.items() if not (r.get('converged') and r.get('schur', {}).get('worst_residual', 1.0) <= 1e-10
                                              and r.get('nd_used') == r.get('nd'))]
    ok['G2'] = not bad
    log(f'G2  {pf(ok["G2"])}  converged, residual <= 1e-10, nd_used = nd: {len(have) - len(bad)}/{len(have)}'
        + (f'; not: {", ".join(bad)}' if bad else ''))
    worst, wname = 0.0, '-'
    for n, r in have.items():
        kF, kR = r['kF'], r['kR']
        d = [abs(100 * (kF - kR) / max(kF, kR) / r['R'] - 1) if r['R'] else 0.0,
             abs(100 * (kF / kR - 1) / r['R_chakraborty_convention'] - 1) if r['R_chakraborty_convention'] else 0.0,
             abs(r['kappa_eff_F'] * (r['H_nm'] / r['Lx_nm']) / kF - 1)]
        if max(d) > worst:
            worst, wname = max(d), n
    ok['G3'] = worst <= 1e-9
    log(f'G3  {pf(ok["G3"])}  R, convention of Chakraborty et al. and kappa_eff recomputed: largest relative '
        f'difference {worst:.1e} ({wname})')
    w4 = 0.0
    try:
        for row in table:
            s = row['structure']
            a, b = have[f'Si_{s}_G4s_nd16'], have[f'Si_{s}_G5s_nd16']
            ga, gb = res1[f'gray_{s}_G4s_nd16'], res1[f'gray_{s}_G5s_nd16']
            pairs = ((h0_two([(a['h'], a['R']), (b['h'], b['R'])]), row['R_Si']),
                     (h0_two([(a['h'], a['R_chakraborty_convention']), (b['h'], b['R_chakraborty_convention'])]),
                      row['R_Si_chakraborty']),
                     (h0_two([(a['h'], a['kappa_eff_F']), (b['h'], b['kappa_eff_F'])]), row['kappa_F']),
                     (h0_two([(ga['h'], ga['R']), (gb['h'], gb['R'])]), row['R_gray_nd16']))
            w4 = max([w4] + [abs(x - float(y)) for x, y in pairs])
        rules = (summ or {}).get('rules', {})
        ok['G4'] = w4 <= 1e-9 and len(table) == 2 and bool(rules) and all(rules.values())
    except (KeyError, TypeError):
        ok['G4'], rules = False, {}
    log(f'G4  {pf(ok["G4"])}  silicon and gray (16 dir.) h -> 0 recomputed vs table_arrange_stage2.csv: largest '
        f'difference {w4:.1e}; p6_arrange stage-2 rules: ' + ', '.join(f'{k} {pf(v)}' for k, v in rules.items()))
    ok['G5'] = check_fields(fields, have, SI_FIELD_CASES, log)
    log(f'G5  {pf(ok["G5"])}  silicon field files consistent with their cases')
    return ok, have, fields, summ


def numbers2(res1, res2, summ2, fields2):
    """Every silicon number quoted in Section 4.8 (version 2)."""
    S = dict(rows={}, table=[])
    for s, name in (('A100', 'Basic'), ('C100', 'Staggered')):
        a, b = res2[f'Si_{s}_G4s_nd16'], res2[f'Si_{s}_G5s_nd16']
        ga, gb = res1[f'gray_{s}_G4s_nd16'], res1[f'gray_{s}_G5s_nd16']
        h0 = lambda k: h0_two([(a['h'], a[k]), (b['h'], b[k])])
        g16 = h0_two([(ga['h'], ga['R']), (gb['h'], gb['R'])])
        S['rows'][s] = dict(name=name, g4=a['R'], g5=b['R'], h0=h0('R'), h0c=h0('R_chakraborty_convention'),
                            kF=h0('kappa_eff_F'), kR=h0('kappa_eff_R'), gray16=g16, ratio=h0('R') / g16,
                            channel=b['R_lambda_only'] / b['R_2nd'], e2=b['R'] / a['R'] - 1,
                            mc=PUBLISHED[s], mc_ratio=PUBLISHED[s] / h0('R_chakraborty_convention'))
    one = res2['Si_ref1_G5s_nd16']
    g1 = res2['gray_ref1_G5s_nd16']
    ser = [res2[f'Si_{k}_G5s_nd16'] for k in ('ref1', 'N2', 'N4')]
    gser = [g1, res1['gray_N2_G5s_nd16'], res1['gray_N4_G5s_nd16']]
    S['single'] = dict(R=one['R'], gray=g1['R'], ratio=one['R'] / g1['R'])
    S['series'] = dict(R1=ser[0]['R'], r2=ser[1]['R'] / ser[0]['R'], r4=ser[2]['R'] / ser[0]['R'],
                       g_r2=gser[1]['R'] / gser[0]['R'], g_r4=gser[2]['R'] / gser[0]['R'])
    for lab, r, g in zip(('One cell ($L_x=H=100$~nm)', 'Two cells in series', 'Four cells in series'), ser, gser):
        S['table'].append(dict(name=lab, g4=None, g5=r['R'], h0=None, kF=r['kappa_eff_F'], gray=g['R'],
                               ratio=r['R'] / g['R'], channel=r['R_lambda_only'] / r['R_2nd']))
    for s in ('A100', 'C100'):
        v = S['rows'][s]
        S['table'].append(dict(name=f'{v["name"]}, $x=100$~nm', g4=v['g4'], g5=v['g5'], h0=v['h0'], kF=v['kF'],
                               gray=v['gray16'], ratio=v['ratio'], channel=v['channel']))
    S['angular'] = (summ2 or {}).get('angular', {})
    S['rules'] = (summ2 or {}).get('rules', {})
    S['maps'] = {}
    for n in SI_FIELD_CASES:                      # porous / pristine split as in the gray numbers (x = 450 nm)
        F = fields2.get(n)
        if F is None:
            continue
        x = F['centers'][:, 0] * float(F['Lx_nm'])
        d, A, T = F['density'], F['area'], F['T_F']
        Lx = float(F['Lx_nm'])
        xb = 450.0 if Lx >= 999 else Lx / 2

        def tav(x0, w=2.0):                       # area-weighted mean T of the cells within w of x0
            dx = np.abs(x - x0)
            m = dx < w
            if not m.any():                           # coarse meshes (self-test): the 20 nearest cells
                m = dx <= np.sort(dx)[min(19, len(dx) - 1)]
            return float((T[m] * A[m]).sum() / A[m].sum())
        J = F['J_F']
        jbar = float((J[:, 0] * A).sum() / A.sum())
        S['maps'][n] = dict(split=xb, first=float(d[x < xb].sum()), second=float(d[x >= xb].sum()),
                            abs_sum=float(np.abs(d).sum()), net=float(d.sum() + F['contact_part']),
                            T0=tav(1.0), Tsplit=tav(xb), Tend=tav(Lx - 1.0),
                            jmax=float(np.hypot(J[:, 0], J[:, 1]).max() / jbar))
    return S


def pf(flag):
    return 'PASS' if flag else 'FAIL'


# ---------------------------------------------------------------------------------------------------
# numbers
# ---------------------------------------------------------------------------------------------------
def numbers(res, summ):
    """Every number quoted in Section 4.8 (None where a case is missing)."""
    g = lambda n: res.get(n)
    N = {}
    rows = []
    for s in PUBLISHED_STRUCTS:
        try:
            v = h0_case(res, s, 'R_chakraborty_convention')
            kf = h0_case(res, s, 'kappa_eff_F')
            nd = ND_PUB[s]
            rows.append(dict(s=s, name=NAMES[s[0]], gap=int(s[1:]), nd=nd,
                             g4=res[f'gray_{s}_G4s_nd{nd}']['R_chakraborty_convention'],
                             g5=res[f'gray_{s}_G5s_nd{nd}']['R_chakraborty_convention'],
                             h0=v, kF=kf, mc=PUBLISHED[s], ratio=v / PUBLISHED[s],
                             cells4=res[f'gray_{s}_G4s_nd{nd}']['cells'],
                             cells5=res[f'gray_{s}_G5s_nd{nd}']['cells']))
        except KeyError:
            pass
    N['rows'] = rows
    if len(rows) >= 3:
        a = np.array([r['h0'] for r in rows])
        b = np.array([r['mc'] for r in rows])
        N['spearman'] = float(np.corrcoef(rank(a), rank(b))[0, 1])
        N['ratio_range'] = (float(min(r['ratio'] for r in rows)), float(max(r['ratio'] for r in rows)))
    nd = {}
    for s in ('A100', 'C100'):
        k = {d: g(f'gray_{s}_G4s_nd{d}') for d in (8, 16, 32, 64)}
        if all(k.values()):
            nd[s] = dict(R={d: k[d]['R'] for d in k}, kappa={d: k[d]['kappa_eff_F'] for d in k},
                         k8_32=100 * (k[8]['kF'] / k[32]['kF'] - 1), R8_32=100 * (k[8]['R'] / k[32]['R'] - 1),
                         k16_32=100 * (k[16]['kF'] / k[32]['kF'] - 1), R16_32=100 * (k[16]['R'] / k[32]['R'] - 1),
                         k32_64=100 * (k[32]['kF'] / k[64]['kF'] - 1), R32_64=100 * (k[32]['R'] / k[64]['R'] - 1))
    N['nd'] = nd
    ser = [g(f'gray_{s}_G5s_nd32') for s in ('ref1', 'N2', 'N4')]
    if all(ser):
        N['series'] = dict(R1=ser[0]['R'], r2=ser[1]['R'] / ser[0]['R'], r4=ser[2]['R'] / ser[0]['R'])
    for k, ref, lab in (('gray_A100c_G5s_nd32', 'gray_A100_G5s_nd32', 'centre'),
                        ('gray_A100s_G4s_nd16', 'gray_A100_G4s_nd16', 'four_rows')):
        if g(k) and g(ref):
            N[f'sens_{lab}'] = (g(k)['R_chakraborty_convention'], g(ref)['R_chakraborty_convention'])
    for k in ('gray_S1_G5s_nd32', 'S1'):
        if g(k):
            N[f'mirror_{k}'] = g(k)['R']
    N['R_C_only_max'] = max((abs(r.get('R_C_only', 0.0)) for n, r in res.items() if n.startswith('gray')),
                            default=None)
    N['second_order_dev'] = max((abs(r['R_2nd'] / r['R'] - 1) for n, r in res.items()
                                 if n.startswith('gray') and abs(r['R']) >= 0.01), default=None)
    N['rules'] = summ.get('rules') if summ else None
    return N


def rank(v):
    o = np.argsort(v, kind='mergesort')
    r = np.empty(len(v))
    r[o] = np.arange(len(v))
    return r


# ---------------------------------------------------------------------------------------------------
# Fig_arrange
# ---------------------------------------------------------------------------------------------------
def fig_arrange(res, N, out, M=None):
    plt = mpl()
    from matplotlib.patches import Rectangle
    W, Hfig = 160.0, 150.0
    fig = plt.figure(figsize=(W * MM, Hfig * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / Hfig, w / W, h / Hfig])
    # (a) gallery, frame 1000 x 500 nm, x = 100 nm cases
    gal = ['A100', 'B100', 'C100', 'D100', 'E100', 'F100', 'G100']
    rowv = {r['s']: r for r in N['rows']}
    xs, w, h = (6.0, 45.0, 84.0, 123.0), 34.0, 17.0
    ys = (Hfig - 10.0 - h, Hfig - 10.0 - 2 * h - 10.0)
    axes_a = []
    for i, s in enumerate(gal):
        a = box(xs[i % 4], ys[i // 4], w, h)
        axes_a.append(a)
        r = res.get(f'gray_{s}_G5s_nd{ND_PUB[s]}') or res.get(f'gray_{s}_G4s_nd{ND_PUB[s]}')
        a.add_patch(Rectangle((0, 0), 1000, 500, facecolor='white', edgecolor='none', zorder=0))   # v5: no shading
        if r:
            pore_patches(a, r['mesh']['pores'], r['H_nm'], 500.0, lw=0.65)
        elif M is not None and M.get(s, 'G4s') is not None:          # not computed: geometry from its mesh file
            m = M.get(s, 'G4s')
            pore_patches(a, m['pores'], m['H'], 500.0, lw=0.65)
        a.plot([0, 0], [0, 500], color=HOT, lw=2.2, solid_capstyle='butt', zorder=6)
        a.plot([1000, 1000], [0, 500], color=COLD, lw=2.2, solid_capstyle='butt', zorder=6)
        a.set_xlim(0, 1000)
        a.set_ylim(0, 500)
        a.set_aspect('equal')
        a.set_xticks([])
        a.set_yticks([])
        for sp in a.spines.values():
            sp.set_linewidth(0.65)
            sp.set_color(INK3)
        a.text(0, 515, NAMES[s[0]], fontsize=9, ha='left', va='bottom', color=INK)
        if s in rowv:
            v = rowv[s]
            a.text(1000, -20, f'MC {v["mc"]:.0f} %, BTE {v["h0"]:.2f} %', fontsize=9, ha='right', va='top',
                   color=INK2)
        else:
            a.text(1000, -20, f'MC {PUBLISHED[s]:.0f} %, BTE not computed', fontsize=9, ha='right', va='top',
                   color=INK2)
    fig.text(1.0 / W, (ys[0] + h + 4.6) / Hfig, '(a)', fontsize=10, fontweight='bold', va='bottom', ha='left')
    # key in the eighth slot
    k = box(xs[3], ys[1], w, h)
    k.axis('off')
    k.set_xlim(0, 1000)
    k.set_ylim(0, 500)
    k.plot([40, 40], [300, 470], color=HOT, lw=2.2)
    k.text(90, 385, 'hot contact (forward)', fontsize=9, va='center')
    k.plot([40, 40], [80, 250], color=COLD, lw=2.2)
    k.text(90, 165, 'cold contact', fontsize=9, va='center')
    k.plot([40, 240], [-10, -10], color=INK, lw=1.4, solid_capstyle='butt', clip_on=False)
    k.text(290, -10, '200 nm (scale)', fontsize=9, ha='left', va='center')      # v8: says what the bar is
    # (b) dumbbell: Monte Carlo against this work, log scale
    ab = box(33, 14, 70, 72)
    order = [s for s in ('A100', 'B100', 'C100', 'D100', 'E100', 'F100', 'G100', 'A200', 'B200', 'C200', 'D200')
             if s in rowv]
    ypos = []
    y = 0.0
    for s in order:
        if s == 'A200':
            y += 0.8
        ypos.append(y)
        y += 1.0
    si = (N.get('si') or {}).get('rows', {})                 # version 2: silicon, basic and staggered (x = 100 nm)
    for s, yy in zip(order, ypos):
        v = rowv[s]
        x_lo = min(v['h0'], si[s]['h0c']) if s in si else v['h0']
        ab.plot([x_lo, v['mc']], [yy, yy], color=HAIR, lw=1.0, zorder=1)
        ab.plot(v['mc'], yy, 's', mfc=ORANGE, mec='white', mew=0.65, ms=5.0, zorder=3)   # v6: filled
        ab.plot(v['h0'], yy, 'o', mfc=BLUE, mec='white', mew=0.65, ms=4.8, zorder=3)
        if s in si:
            ab.plot(si[s]['h0c'], yy, 'D', mfc=SILICON, mec='white', mew=0.65, ms=4.4, zorder=3)
    ab.set_yticks(ypos, [NAMES[s[0]] + ('' if s.endswith('100') else '') for s in order])
    ab.tick_params(axis='y', which='both', length=0)
    ab.yaxis.set_minor_locator(plt.NullLocator())
    ab.set_ylim(ypos[-1] + 0.7 if ypos else 1, -1.05)
    ab.set_xscale('log')
    pos = [rowv[s]['h0'] for s in order if rowv[s]['h0'] > 0] + [v['h0c'] for v in si.values() if v['h0c'] > 0]
    lo = 0.5 if min(pos + [5.0]) > 0.6 else 10 ** math.floor(math.log10(min(pos + [5.0]) * 0.7))
    for s, yy in zip(order, ypos):                  # a value <= 0 cannot be drawn on a log axis: arrow at the edge
        if rowv[s]['h0'] <= 0:
            ab.annotate('', xy=(lo * 1.02, yy), xytext=(lo * 1.6, yy),
                        arrowprops=dict(arrowstyle='->', color=BLUE, lw=1.0))
    ab.set_xlim(lo / 2, 100)                    # v7: room on the left for the legend
    from matplotlib.ticker import FixedLocator, FixedFormatter, LogLocator, NullFormatter
    ticks = [t for t in (0.01, 0.1, 0.5, 1, 3, 10, 30, 100) if lo <= t <= 100]
    # conditional benchmark of the gray model with their mean free paths, Eq. (bound): 22 % ours = 28.2 % theirs
    rb = 100 * (1 / (1 - BOUND_OURS / 100) - 1)
    ab.axvline(rb, color=INK2, lw=0.9, ls=(0, (4, 2)), zorder=0)
    ab.text(rb / 1.08, -0.62, rf'Gray benchmark $\approx$ {rb:.0f} %', fontsize=9, color=INK2, ha='right', va='center')   # v7   # top row is empty there
    ab.xaxis.set_major_locator(FixedLocator(ticks))
    ab.xaxis.set_major_formatter(FixedFormatter([f'{t:g}' for t in ticks]))
    ab.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=40))
    ab.xaxis.set_minor_formatter(NullFormatter())
    ab.set_xlabel(r'Rectification $\kappa_F/\kappa_R-1$ (%)', labelpad=1)
    if 'A200' in order:
        ysep = ypos[order.index('A200')] - 0.9
        ab.axhline(ysep, color=INK3, lw=0.65)
        ab.text(lo * 1.15, ysep + 0.35, r'$x$ = 200 nm', fontsize=9, color=INK2, va='center')
        ab.text(lo * 1.15, -0.62, r'$x$ = 100 nm', fontsize=9, color=INK2, va='center')
    for s, yy in zip(order, ypos):
        ab.text(130, yy, f'{rowv[s]["ratio"]:.2f}', fontsize=9, va='center', ha='left', color=INK2,
                transform=ab.get_yaxis_transform() if False else ab.transData, clip_on=False)
    ab.text(155, -1.55, 'Gray/MC', fontsize=9, va='center', ha='center', color=INK2, clip_on=False)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls='', marker='o', mfc=BLUE, mec='white', mew=0.65, ms=4.8),
          Line2D([], [], ls='', marker='s', mfc=ORANGE, mec='white', mew=0.65, ms=5.0)]
    labs = ['this work', 'Monte Carlo']
    if si:                                                   # version 2: three entries
        hs.insert(1, Line2D([], [], ls='', marker='D', mfc=SILICON, mec='white', mew=0.65, ms=4.4))
        labs = ['BTE, gray', 'BTE, silicon', 'Monte Carlo']
    _inside(ab, hs, labs, 'lower left', length=0.85)
    panel(ab, 'b')
    # (c) series
    ac = box(122, 14, 34, 72)
    s = N.get('series')
    Ns = np.array([1, 2, 4])
    nn = np.linspace(1, 4, 100)
    ac.plot(nn, 1 / nn, ':', color=INK, lw=1.1)
    ac.text(2.9, 1 / 2.9 - 0.05, r'$1/N$', fontsize=9, ha='right', va='top', color=INK)   # direct labels
    ss = (N.get('si') or {}).get('series')                  # version 2: silicon, 16 directions
    if s:
        ac.plot(Ns, [1.0, s['r2'], s['r4']], '-o', color=BLUE, mfc=BLUE, mec='white', mew=0.65, ms=4.8, lw=1.3,
                zorder=3)
        for xx, yy in zip(Ns[1:], (s['r2'], s['r4'])):
            ac.text(xx * 1.07, yy + 0.02, f'{yy:.2f}', fontsize=9, ha='left', va='bottom', color=INK2)   # v7
        if not ss:
            ac.text(1.0, 1.08, 'joined in one strip', fontsize=9, ha='left', va='bottom', color=BLUE)
    if ss:
        ac.plot(Ns, [1.0, ss['r2'], ss['r4']], '-D', color=SILICON, mfc=SILICON, mec='white', mew=0.65, ms=4.4,
                lw=1.3, zorder=2)
        for xx, yy in zip(Ns[1:], (ss['r2'], ss['r4'])):          # below the points (the gray labels are above)
            ac.text(xx, yy - 0.08, f'{yy:.2f}', fontsize=9, ha='center', va='top', color=INK2)   # v7: lower
        from matplotlib.lines import Line2D
        _inside(ac, [Line2D([], [], color=BLUE, marker='o', mfc=BLUE, mec='white', mew=0.65, ms=4.8, lw=1.3),
                   Line2D([], [], color=SILICON, marker='D', mfc=SILICON, mec='white', mew=0.65, ms=4.4, lw=1.3)],
                  ['gray', 'silicon'], 'lower left')
    ac.set_xscale('log', base=2)
    ac.set_xticks([1, 2, 4], ['1', '2', '4'])
    ac.xaxis.set_minor_locator(plt.NullLocator())
    ac.set_xlim(0.85, 6.5)                      # v7: room for the labels at N = 4
    ac.set_ylim(0, 1.25)
    ac.set_xlabel(r'Cells in series $N$', labelpad=1)
    ac.set_ylabel(r'$\mathcal{R}(N)/\mathcal{R}(1)$')
    panel(ac, 'c', 'joined in one strip' if ss else 'gray model')
    save(fig, out, 'Fig_arrange')
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------
# Fig_arrange_maps
# ---------------------------------------------------------------------------------------------------
def fig_maps(res, fields, out, map_rows=None, name='Fig_arrange_maps', scale_rows=None):
    """Temperature, heat-flux magnitude and rectification density, one row per case.
    map_rows: (case, structure label, model label); scale_rows: the cases that set the flux and density
    colour ranges (default: the rows drawn). Version 3 (30 Nov): the silicon rows sit under the gray rows of the
    same structure on the SAME colour scales, which are still set by the six gray rows exactly as in versions 1-2
    (so Fig. 11's gray rows, its scales and arrange_numbers.txt do not change); the arrays of period 100 nm are
    shown over 300 nm of height (three periods; 500 nm before) so that eight rows fit on one page; the row labels
    are horizontal, structure above model ('silicon' in the silicon colour of Fig. 10); the value of R is printed
    without its symbol, under a column heading R."""
    plt = mpl()
    import matplotlib.tri as mtri
    from matplotlib.colors import LogNorm, SymLogNorm, TwoSlopeNorm
    from matplotlib.patches import Rectangle
    rows = [(n, lab, mod) for n, lab, mod in (map_rows or MAP_ROWS) if fields.get(n) is not None and res.get(n)]
    W = 160.0
    pw, gap, top, bottom = 40.0, 4.2, 7.0, 16.0
    xs = (22.0, 67.0, 112.0)                    # version 5 (was 42 mm at 19, 66, 113)
    Q, heights = {}, {}
    for n, _, _ in rows:
        q = field_quantities(fields[n])
        if q['Lx'] >= 999:
            frame_h = 300.0 if q['H'] <= 100.0 else q['H']        # three periods, or the whole 500 nm period
        else:
            frame_h = 2 * q['H']
        frame_w = q['Lx']
        Q[n] = (tile(q, int(round(frame_h / q['H']))), frame_w, frame_h)
        heights[n] = pw * frame_h / frame_w                         # equal aspect
    Hfig = top + sum(heights[n] for n, _, _ in rows) + gap * max(len(rows) - 1, 0) + bottom   # v8: no band
    fig = plt.figure(figsize=(W * MM, Hfig * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / Hfig, w / W, h / Hfig])
    # colour ranges from the scale rows with the tiling of versions 1-2 (500 nm for the 1000 nm strips), so
    # that the percentiles, hence jmax and rmax, are exactly those of the previous versions
    srows = [n for n in (scale_rows or [r[0] for r in rows]) if fields.get(n) is not None and res.get(n)]
    jl, rl = [], []
    for n in srows:
        q = field_quantities(fields[n])
        fh_old = 500.0 if q['Lx'] >= 999 else 2 * q['H']
        t = tile(q, int(round(fh_old / q['H'])))
        jl.append(t['J'])
        rl.append(t['rc'])
    jall = np.concatenate(jl) if jl else np.ones(1)
    rall = np.concatenate(rl) if rl else np.ones(1)
    jmax = 4.0 if np.percentile(jall, 99.5) <= 4.5 else 8.0        # 28 Nov: 1/4-4 covers the 5-99.5 percentiles
    rmax = nice_up(np.percentile(np.abs(rall), 99.0))
    cdiv = cmap_from(DIV, 'p6div')
    normT = TwoSlopeNorm(300.0, TC, TL)
    normJ = LogNorm(1.0 / jmax, jmax)
    normR = SymLogNorm(linthresh=rmax / 50, linscale=1.0, vmin=-rmax, vmax=rmax, base=10)
    mapp = [None, None, None]
    titles = (r'Temperature $T$ (forward)', r'Heat flux $|\boldsymbol{J}|/\bar J$',
              r'Rectification density $r_c$')
    y_top = Hfig - top
    for i, (n, lab, mod) in enumerate(rows):
        q, fw, fh = Q[n]
        ph = heights[n]
        y0 = y_top - ph
        y_top = y0 - gap
        tr = mtri.Triangulation(q['xy'][:, 0], q['xy'][:, 1], q['tri'])
        pores = res[n]['mesh']['pores']
        for j, (key, nrm) in enumerate((('T', normT), ('J', normJ), ('rc', normR))):
            a = box(xs[j], y0, pw, ph)
            a.add_patch(Rectangle((0, 0), fw, fh, facecolor='white', edgecolor='none', zorder=0))
            v = np.clip(q[key], 1.0 / jmax, None) if key == 'J' else q[key]      # log scale: no zeros
            mapp[j] = a.tripcolor(tr, v, cmap=cdiv, norm=nrm, shading='gouraud', rasterized=True, zorder=1)
            # no isotherms (28 Nov): the colour carries T
            pore_patches(a, pores, q['H'], fh, lw=0.65)
            a.set_xlim(0, fw)
            a.set_ylim(0, fh)
            a.set_aspect('equal')
            a.set_xticks([])
            a.set_yticks([])
            for sp in a.spines.values():
                sp.set_linewidth(0.65)
            if i == 0:
                a.set_title(titles[j], fontsize=9, fontweight='normal', pad=3)
            if j == 0:
                # horizontal two-line label: structure, then model (silicon in the colour of Fig. 10)
                a.text(-0.035, 0.56, lab, transform=a.transAxes, ha='right', va='bottom', fontsize=9, color=INK)
                a.text(-0.035, 0.44, mod, transform=a.transAxes, ha='right', va='top', fontsize=9,
                       color=SILICON if mod == 'silicon' else INK2)
                if fw >= 999:                               # 200 nm bar in the pristine part
                    bar, xb, yb_ = 200.0, fw - 230.0, fh * 0.10
                    a.plot([xb, xb + bar], [yb_] * 2, color='white', lw=1.6, zorder=7, solid_capstyle='butt',
                           path_effects=stroke())
                    a.text(xb + bar / 2, yb_ + 0.07 * fh, f'{bar:.0f} nm', color='white', fontsize=9,
                           ha='center', va='bottom', zorder=7, path_effects=stroke())     # v7: clear of the bar
                else:                                       # v7: 100 nm bar and its label in the band between
                    bar, xb, yb_ = 100.0, 0.36 * fw, 0.5 * fh       # the two rows of pores, label right of it
                    a.plot([xb, xb + bar], [yb_] * 2, color='white', lw=1.6, zorder=7, solid_capstyle='butt',
                           path_effects=stroke())
                    a.text(xb + bar + 0.02 * fw, yb_, f'{bar:.0f} nm', color='white', fontsize=9, ha='left',
                           va='center', zorder=7, path_effects=stroke())
            if j == 0 and i == 0:
                a.text(0.0, -0.06, 'hot', color=HOT, fontsize=9, transform=a.transAxes, ha='left',
                       va='top')                                # v7: under the strip (on it they covered a pore)
                a.text(1.0, -0.06, 'cold', color=COLD, fontsize=9, ha='right', transform=a.transAxes, va='top')
            if j == 2:
                a.text(1.025, 0.5, f'{res[n]["R"]:.2f} %', transform=a.transAxes, rotation=90,
                       ha='left', va='center', fontsize=9, color=INK2)
                if i == 0:
                    a.text(1.035, 1.04, r'$\mathcal{R}$', transform=a.transAxes, ha='center', va='bottom',
                           fontsize=9, color=INK2)
    # colour bars (28 Nov): one centred label per bar, quantity and unit, all three alike
    yb = 10.0
    bars = (([290, 300, 310], r'$T$ (K)', 'neither'),
            ([1 / jmax, 1 / 2, 1, 2, jmax], r'$|\boldsymbol{J}|/\bar J$ (relative to the mean flux)', 'both'),
            ([-rmax, -rmax / 10, 0, rmax / 10, rmax], r'$r_c$ (% per (100 nm)$^2$)', 'both'))
    for j, (ticks, label, ext) in enumerate(bars):
        cax = box(xs[j] + 1, yb, pw - 2, 2.2)
        cb = fig.colorbar(mapp[j], cax=cax, orientation='horizontal', ticks=ticks, extend=ext, extendfrac=0.05)
        cb.set_ticklabels([minus(f'1/{1 / t:g}' if 0 < t < 1 and j == 1 else f'{t:g}') for t in ticks])
        cb.ax.tick_params(labelsize=9, length=2, pad=1, direction='in')
        cb.ax.minorticks_off()
        cb.outline.set_linewidth(0.65)
        cb.set_label(label, fontsize=9, labelpad=2)
    save(fig, out, name)
    plt.close(fig)
    return dict(jmax=jmax, rmax=rmax, height_mm=Hfig)


def stroke():
    from matplotlib import patheffects as pe
    return [pe.withStroke(linewidth=1.3, foreground=INK)]


def nice_up(v):
    """Smallest of 1, 2, 2.5, 5 x 10^k at or above v."""
    if v <= 0:
        return 1.0
    e = 10 ** math.floor(math.log10(v))
    for m in (1, 2, 2.5, 5, 10):
        if m * e >= v * (1 - 1e-12):
            return m * e
    return 10 * e



# ---------------------------------------------------------------------------------------------------
# Fig_arrange_mesh: the strip meshes (G5s), from the nodes and triangles stored in the field files,
# i.e. exactly the meshes that were solved
# ---------------------------------------------------------------------------------------------------
def mesh_from_field(F, pores, level='G5s'):
    return dict(nodes=F['nodes'], triangles=F['triangles'], Lx=float(F['Lx_nm']), H=float(F['H_nm']),
                pores=[tuple(p) for p in pores], level=level)


def edge_length(M):
    """Mean edge length of each triangle (nm) and the distance of its centroid to the nearest pore wall
    (nm, periodic images in y included)."""
    xy = M['nodes'] * M['Lx']
    p = xy[M['triangles']]
    e = (np.linalg.norm(p[:, 1] - p[:, 0], axis=1) + np.linalg.norm(p[:, 2] - p[:, 1], axis=1)
         + np.linalg.norm(p[:, 0] - p[:, 2], axis=1)) / 3
    c = p.mean(axis=1)
    d = np.full(len(c), np.inf)
    for x, y, r in M['pores']:
        for k in (-1, 0, 1):
            d = np.minimum(d, np.hypot(c[:, 0] - x, c[:, 1] - (y + k * M['H'])) - r)
    return e, d


def sizing_law(d, hw, hf, dmin=2.0, dmax=20.0):
    """The Distance + Threshold size field of p6_strip.strip_mesh."""
    return np.where(d <= dmin, hw, np.where(d >= dmax, hf, hw + (hf - hw) * (d - dmin) / (dmax - dmin)))


def draw_mesh(a, M, xlim, ylim, lw, ntile=1, seam=False):
    import matplotlib.tri as mtri
    xy = M['nodes'] * M['Lx']
    for k in range(-1, ntile + 1):                     # periodic images so that cut pores are whole
        lo, hi = k * M['H'], (k + 1) * M['H']
        if hi < ylim[0] or lo > ylim[1]:
            continue
        tr = mtri.Triangulation(xy[:, 0], xy[:, 1] + k * M['H'], M['triangles'])
        for hdl in a.triplot(tr, color=INK, lw=lw, rasterized=True):
            hdl.set_gid('mesh')                  # a picture of the grid (version 5: exempt, reported)
    if seam:
        for k in range(-1, ntile + 2):
            yy = k * M['H']
            if ylim[0] < yy < ylim[1]:
                a.plot(xlim, [yy, yy], color=ORANGE, lw=1.0, ls=(0, (4, 2)), zorder=6)
    a.set_xlim(*xlim)
    a.set_ylim(*ylim)
    a.set_aspect('equal')
    a.set_xticks([])
    a.set_yticks([])


def fig_mesh(meshes, out, preview=False):
    """meshes: dict with 'basic', 'staggered', 'compr' (G5s mesh dicts). 160 mm x 86 mm."""
    plt = mpl()
    from matplotlib.patches import Rectangle
    W, Hfig = 160.0, 86.0
    fig = plt.figure(figsize=(W * MM, Hfig * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / Hfig, w / W, h / Hfig])
    info = {}
    yl, hl = 9.0, 42.0                                 # lower row
    # (a) whole strip of the basic arrangement, one period
    A = meshes['basic']
    a = box(6, Hfig - 8 - 15, 150, 15)
    draw_mesh(a, A, (0, A['Lx']), (0, A['H']), 0.06)
    a.plot([0, 0], [0, A['H']], color=HOT, lw=2.4, solid_capstyle='butt', zorder=7)
    a.plot([A['Lx'], A['Lx']], [0, A['H']], color=COLD, lw=2.4, solid_capstyle='butt', zorder=7)
    for yy in (0, A['H']):
        a.plot([0, A['Lx']], [yy, yy], color=ORANGE, lw=1.0, ls=(0, (4, 2)), zorder=6)
    ZB = (100.0, 0.0, 100.0)                          # zoom of (d) region marked in (a): x0, y0, size
    panel(a, 'a', f'basic arrangement, one period, G5s: {len(A["triangles"])} triangles')
    a.text(0.995, -0.12, 'dashed: periodic boundaries', transform=a.transAxes, ha='right', va='top', fontsize=9,
           color=INK2)
    info['basic_triangles'] = int(len(A['triangles']))
    # (b) compressed-staggered: the 12.5 nm diagonal neck
    D = meshes['compr']
    p = sorted(D['pores'])[:2]
    mx, my = (p[0][0] + p[1][0]) / 2, (p[0][1] + p[1][1]) / 2
    my = my % D['H']
    hw = 22.0
    b = box(8, yl, hl, hl)
    draw_mesh(b, D, (mx - hw, mx + hw), (my - hw, my + hw), 0.25)
    gap = math.hypot(p[0][0] - p[1][0], p[0][1] - p[1][1]) - p[0][2] - p[1][2]
    panel(b, 'b', 'neck, compr.-staggered')
    # scale bar inside the pore of the lower-right corner (white), so that it reads on the mesh-free area
    b.plot([mx + hw - 14, mx + hw - 4], [my - hw + 4] * 2, color=INK, lw=1.6, solid_capstyle='butt', zorder=7)
    b.text(mx + hw - 9, my - hw + 5.2, '10 nm', color=INK, fontsize=9, ha='center', va='bottom', zorder=7)
    info['neck_nm'] = float(gap)
    e, d = edge_length(D)
    sel = (np.abs(d) < 1e9)
    cx = (D['nodes'] * D['Lx'])[D['triangles']].mean(axis=1)
    near = (np.hypot(cx[:, 0] - mx, cx[:, 1] - my) < gap / 2)       # elements in the neck
    info['neck_elements_across'] = float(gap / np.median(e[near])) if near.any() else float('nan')
    # (c) staggered: a pore cut by the periodic boundary
    C = meshes['staggered']
    pc = [q for q in C['pores'] if abs(q[1]) < 1e-9 or abs(q[1] - C['H']) < 1e-9]
    xc = pc[0][0] if pc else C['pores'][1][0]
    c = box(60, yl, hl, hl)
    draw_mesh(c, C, (xc - 40, xc + 40), (-40, 40), 0.18, seam=True)
    panel(c, 'c', 'periodic pore cut')
    c.text(xc, 3, 'periodic\nboundary', color=ORANGE, fontsize=9, ha='center', va='bottom', zorder=7)   # inside the pore
    # (d) element size against distance to the nearest pore wall
    dd = box(120, yl, 36, hl)
    e, d = edge_length(A)
    bins = np.logspace(-1, math.log10(max(d.max(), 30)), 34)
    k = np.digitize(d, bins)
    xm, med, lo, hi = [], [], [], []
    for i in range(1, len(bins)):
        m = k == i
        if m.sum() >= 20:
            xm.append(math.sqrt(bins[i - 1] * bins[i]))
            med.append(np.median(e[m]))
            lo.append(np.percentile(e[m], 10))
            hi.append(np.percentile(e[m], 90))
    for yy in (lo, hi):                      # 10 and 90 % (version 5: lines, no band)
        dd.plot(xm, yy, color=BLUE, lw=0.8, ls=(0, (1, 1.2)), zorder=2)
    dd.plot(xm, med, '-', color=BLUE, lw=1.3, zorder=3)
    xx = np.logspace(-1, 3, 300)
    dd.plot(xx, sizing_law(xx, 0.5, 2.5), color=INK, lw=0.9, ls=(0, (3, 2)), zorder=2)
    dd.set_xscale('log')
    dd.set_xlim(0.1, 1000)
    dd.set_ylim(0, 4.2)                      # version 5: room for the legend
    from matplotlib.ticker import FixedLocator, FixedFormatter
    dd.xaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100, 1000]))
    dd.xaxis.set_major_formatter(FixedFormatter(['', '1', '10', '100', '1000']))
    dd.set_xlabel('Distance to wall (nm)', labelpad=1)
    dd.set_ylabel('Element edge (nm)')
    from matplotlib.lines import Line2D
    dd.legend([Line2D([], [], color=BLUE, lw=1.3), Line2D([], [], color=BLUE, lw=0.8, ls=(0, (1, 1.2))),
               Line2D([], [], color=INK, lw=0.9, ls=(0, (3, 2)))], ['median', '10, 90 %', 'size field'],
              loc='upper left', handlelength=1.45, borderaxespad=0.4, frameon=False,
                  borderpad=0.12, handletextpad=0.35, labelspacing=0.17)
    panel(dd, 'd', 'basic, G5s')
    info['h_wall'] = float(np.median(e[d < 1.0]))
    info['h_far'] = float(np.median(e[d > 40.0]))
    if preview:
        fig.text(6 / W, (yl + hl + 9.5) / Hfig, 'PREVIEW from locally generated meshes (same generator and sizes); '
                 'the paper figure is drawn from the AWS meshes', ha='left', va='bottom', fontsize=9, color=ORANGE)
    save(fig, out, 'Fig_arrange_mesh')
    plt.close(fig)
    return info


# ---------------------------------------------------------------------------------------------------
# Supplement: every computational cell (G5s), from the mesh files of the run (p6_arrange_meshes.zip)
# ---------------------------------------------------------------------------------------------------
GALLERY_STRIPS = [('A100', 'Basic'), ('B100', 'Compressed'), ('C100', 'Staggered'), ('D100', 'Compr.-staggered'),
                  ('A100c', 'Basic, x measured to the pore centre')]
GALLERY_SQUARE = [('E100', 'Right triangle', (0.60, 0.05, 0.30, 0.60)), ('F100', 'Triangle', (0.60, 0.05, 0.30, 0.60)),
                  ('G100', 'Graded triangle (approximate)', (0.78, 0.03, 0.20, 0.40)),
                  ('A100s', 'Basic, four rows (their Fig. 1)', (0.60, 0.20, 0.30, 0.60))]
GALLERY_SERIES = [('N4', 'Four cells'), ('N2', 'Two cells'), ('ref1', 'One cell')]


class Meshes:
    """Mesh files work/arrange/meshes/<geom>_<level>.npz (nodes scaled by 1/Lx, triangles, info json)."""

    def __init__(self, path):
        self.R = Results(path) if path else None
        self.cache = {}

    def get(self, geom, level):
        if self.R is None:
            return None
        if (geom, level) in self.cache:
            return self.cache[(geom, level)]
        b = self.R.read(f'work/arrange/meshes/{geom}_{level}.npz')
        m = None
        if b is not None:
            with np.load(io.BytesIO(b), allow_pickle=False) as f:
                info = json.loads(str(f['info']))
                m = dict(nodes=f['nodes'].copy(), triangles=f['triangles'].copy(), Lx=float(info['Lx_nm']),
                         H=float(info['H_nm']), pores=[tuple(q) for q in info['pores']], level=level,
                         gmsh=info.get('gmsh'))
        self.cache[(geom, level)] = m
        return m


def mesh_counts_check(M, res, log):
    """F9: every mesh file has exactly the number of triangles of the cases that used it."""
    bad, n = [], 0
    for name, r in res.items():
        if not name.startswith('gray_'):
            continue
        m = M.get(r['geom'], r['level'])
        if m is None:
            bad.append(f'{r["geom"]}_{r["level"]} missing')
            continue
        n += 1
        if len(m['triangles']) != r['cells']:
            bad.append(f'{r["geom"]}_{r["level"]}: {len(m["triangles"])} vs {r["cells"]}')
    ok = not bad
    log(f'F9  {pf(ok)}  mesh files against the cases that used them: {n} checked'
        + (f'; {"; ".join(bad[:6])}' if bad else ' (triangle counts identical)'))
    return ok


def narrowest_neck(m):
    """Narrowest solid gap between two pores: width g (nm), the wall point on the first pore and the unit
    vector across the gap. Gaps inside the cell are preferred to equal gaps across the periodic boundary."""
    best = None
    P = m['pores']
    for i, (x1, y1, r1) in enumerate(P):
        for j, (x2, y2, r2) in enumerate(P):
            for k in (0, -1, 1):
                if j == i and k == 0:
                    continue
                yy = y2 + k * m['H']
                L = math.hypot(x2 - x1, yy - y1)
                g = L - r1 - r2
                u = ((x2 - x1) / L, (yy - y1) / L)
                wall = (x1 + u[0] * r1, y1 + u[1] * r1)
                inside = 0 <= wall[1] <= m['H'] and k == 0
                key = (round(g, 6), 0 if inside else 1)
                if best is None or key < best[0]:
                    best = (key, g, wall, u)
    if best is None:                                       # one pore: its hot-side wall
        x, y, r = P[0]
        return 0.0, (x - r, y), (-1.0, 0.0)
    return best[1], best[2], best[3]


def zoom_window(m):
    """Square zoom of about 20 nm (28 Nov, so that single triangles are visible in a 13-20 mm inset): the whole
    neck with 3 nm of margin if it is at most 14 nm wide, otherwise a 20 nm window with the wall 3 nm inside."""
    g, wall, u = narrowest_neck(m)
    if 0 < g <= 14.0:
        c = (wall[0] + u[0] * g / 2, wall[1] + u[1] * g / 2)
        half = g / 2 + 3.0
    else:
        half = 10.0
        c = (wall[0] + u[0] * (half - 3.0), wall[1] + u[1] * (half - 3.0))
    c = (c[0], min(max(c[1], half), m['H'] - half))       # keep the window inside the cell in y
    return g, c, half


def zoom_lines(a, ins, m, inset_rect, centre, half):
    """Two thin orange lines from the zoomed box to the inset (version 2, 30 Nov, at Othman's request: they
    show at a glance which region each inset enlarges). They join the two box corners on the side facing the
    inset to the two nearest inset corners; they are drawn over the mesh colours and the pores but under the
    inset and the box, in the parent axes, so they are clipped to the cell."""
    from matplotlib.patches import ConnectionPatch
    cx, cy = centre
    x0, y0 = inset_rect[0] * m['Lx'], inset_rect[1] * m['H']             # inset corners in nm (equal aspect)
    x1, y1 = (inset_rect[0] + inset_rect[2]) * m['Lx'], (inset_rect[1] + inset_rect[3]) * m['H']
    if cx + half <= x0:                      # box left of the inset: its right side to the inset's left side
        pairs = (((cx + half, cy + half), (0.0, 1.0)), ((cx + half, cy - half), (0.0, 0.0)))
    elif cx - half >= x1:                    # box right of the inset
        pairs = (((cx - half, cy + half), (1.0, 1.0)), ((cx - half, cy - half), (1.0, 0.0)))
    elif cy + half <= y0:                    # box below the inset
        pairs = (((cx - half, cy + half), (0.0, 0.0)), ((cx + half, cy + half), (1.0, 0.0)))
    else:                                    # box above the inset
        pairs = (((cx - half, cy - half), (0.0, 1.0)), ((cx + half, cy - half), (1.0, 1.0)))
    for (xb, yb), (xi, yi) in pairs:
        con = ConnectionPatch(xyA=(xb, yb), coordsA=a.transData, xyB=(xi, yi), coordsB=ins.transAxes,
                              color=ORANGE, lw=0.65, zorder=5.5)
        a.add_artist(con)


def size_cell(fig, a, m, lw_inset, inset_rect, nrm, cmap, label, counts, letter=None):
    """Element-size map of one computational cell, with a zoom inset of the real triangles at its narrowest neck."""
    import matplotlib.tri as mtri
    e, _ = edge_length(m)
    xy = m['nodes'] * m['Lx']
    tr = mtri.Triangulation(xy[:, 0], xy[:, 1], m['triangles'])
    a.tripcolor(tr, facecolors=e, cmap=cmap, norm=nrm, shading='flat', rasterized=True)
    pore_patches(a, m['pores'], m['H'], m['H'], lw=0.65)
    # no contact bars in the mesh figures (28 Nov): red bars next to the orange zoom frames were confusing, and
    # the contacts (left = hot in forward bias, right = cold) are shown in Fig. 1 and Fig_arrange (a)
    a.set_xlim(0, m['Lx'])
    a.set_ylim(0, m['H'])
    a.set_aspect('equal')
    a.set_xticks([])
    a.set_yticks([])
    if letter:
        a.text(0, 1.03, f'({letter})', transform=a.transAxes, fontsize=10, fontweight='bold', ha='left', va='bottom')
        off = 6.5 / (a.get_position().width * fig.get_figwidth() * 25.4)    # 6.5 mm after the letter
        a.text(off, 1.03, label, transform=a.transAxes, fontsize=9, ha='left', va='bottom')
    else:
        a.text(0, 1.03, label, transform=a.transAxes, fontsize=9, ha='left', va='bottom')
    a.text(1, -0.03, f'{m["Lx"]:.0f} × {m["H"]:.0f} nm;  triangles {counts}', transform=a.transAxes,
           fontsize=9, ha='right', va='top', color=INK2)
    out = {}
    if inset_rect is not None:
        from matplotlib.patches import Rectangle
        g, (cx, cy), half = zoom_window(m)
        ins = a.inset_axes(inset_rect)
        ins.set_zorder(6)                                    # above the zoom lines
        draw_mesh(ins, m, (cx - half, cx + half), (cy - half, cy + half), lw_inset)
        for sp in ins.spines.values():
            sp.set_color(ORANGE)
            sp.set_linewidth(1.0)
        ins.set_facecolor('white')
        a.add_patch(Rectangle((cx - half, cy - half), 2 * half, 2 * half, fill=False, edgecolor=ORANGE, lw=0.9,
                              zorder=8))                   # zoomed area
        zoom_lines(a, ins, m, inset_rect, (cx, cy), half)
        from matplotlib import patheffects as pe            # v8: white outline, no box (it hid the mesh)
        ins.text(0.03, 0.03, f'{2 * half:.0f} nm', transform=ins.transAxes, fontsize=9, color=INK, va='bottom',
                 path_effects=[pe.withStroke(linewidth=2.2, foreground='white')], zorder=8)
        out = dict(neck=g, window=2 * half)
    return out


# nm: six bands. Edges chosen from the official meshes (28 Nov): 99.5 % of the elements within 1 nm of a wall are
# below 0.6 nm and 99.5 % of those beyond 25 nm above 2.06 nm, so the wall and far-field bands are uniform.
SIZE_EDGES = [0.4, 0.6, 0.85, 1.2, 1.6, 2.0, 3.0]
SIZE_CENTRES = [0.5, 0.7, 1.0, 1.4, 1.8, 2.5]


def _size_style():
    """Six discrete bands of element size (28 Nov): clean refinement rings, no speckle in the far field,
    where the edge length varies randomly between about 2.2 and 2.8 nm."""
    from matplotlib.colors import BoundaryNorm, ListedColormap
    cols = [SEQ[9], SEQ[7], SEQ[5], SEQ[3], SEQ[1], '#c4dbf6']             # fine = dark
    return ListedColormap(cols, 'p6size'), BoundaryNorm(SIZE_EDGES, len(cols))


def _size_colourbar(fig, rect, cmap, nrm, title='mean element edge (nm), G5s'):
    from matplotlib.cm import ScalarMappable
    cax = fig.add_axes(rect)
    cb = fig.colorbar(ScalarMappable(norm=nrm, cmap=cmap), cax=cax, orientation='horizontal', spacing='uniform')
    cb.set_ticks([0.5 * (a + b) for a, b in zip(SIZE_EDGES[:-1], SIZE_EDGES[1:])])   # one label per band
    cb.set_ticklabels([f'{c:g}' for c in SIZE_CENTRES])
    cb.ax.tick_params(labelsize=9, length=2, pad=1, direction='in')
    cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.65)
    cax.set_title(title, fontsize=9, pad=2, fontweight='normal')


def _counts(M, geom):
    """'G4s / G5s: 35 330 / 68 650', or 'G5s: 68 902' when one level only was meshed (v8: no dash)."""
    c = {}
    for lev in ('G4s', 'G5s'):
        m = M.get(geom, lev)
        if m:
            c[lev] = f'{len(m["triangles"]):,}'.replace(',', ' ')   # plain space: no thin space in STIXGeneral
    return ' / '.join(c) + ': ' + ' / '.join(c.values())


def fig_mesh_full(M, out, preview=False):
    """Main text, full page (160 x 200 mm): the G5s meshes of the seven published arrangements, coloured by
    element size with a zoom of the real triangles at each narrowest neck, then three details: the 12.5 nm
    neck, a pore cut by the periodic boundary, element size against distance to the nearest wall."""
    plt = mpl()
    cmap, nrm = _size_style()
    W, Hf = 160.0, 200.0
    fig = plt.figure(figsize=(W * MM, Hf * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / Hf, w / W, h / Hf])
    info = {}
    y = Hf - 7.0
    for letter, (geom, label) in zip('abcd', GALLERY_STRIPS[:4]):
        m = M.get(geom, 'G5s')
        y -= 15.0
        if m is not None:
            info[geom] = size_cell(fig, box(6, y, 150, 15), m, 0.12, (0.905, 0.04, 0.088, 0.92), nrm, cmap, label,
                                   _counts(M, geom), letter)
        y -= 9.0
    y -= 24.0
    for i, (letter, (geom, label, rect)) in enumerate(zip('efg', GALLERY_SQUARE[:3])):
        m = M.get(geom, 'G5s')
        if m is not None:
            info[geom] = size_cell(fig, box(6 + 51.75 * i, y, 46.5, 23.25), m, 0.12, rect, nrm, cmap, label.replace(
                ' (approximate)', ' (approx.)'), _counts(M, geom).replace(' / ', '/'), letter)
    for t in [tx for ax in fig.axes for tx in ax.texts]:          # narrow panels: shorter count line
        if '1000 × 500 nm;  triangles ' in t.get_text():
            t.set_text(t.get_text().replace('1000 × 500 nm;  triangles ', 'triangles '))
    _size_colourbar(fig, [58 / W, (y - 13.5) / Hf, 44 / W, 2.0 / Hf], cmap, nrm)   # v8: centred
    # details
    yl, hl = 10.0, 40.0
    D, C, A = M.get('D100', 'G5s'), M.get('C100', 'G5s'), M.get('A100', 'G5s')
    if D is not None:
        g, (cx, cy), half = zoom_window(D)
        half = g / 2 + 9.0                               # large panel: the neck with 9 nm of margin
        b = box(8, yl, hl, hl)
        draw_mesh(b, D, (cx - half, cx + half), (cy - half, cy + half), 0.25)
        panel(b, 'h', f'{g:.1f} nm neck of (d)')
        b.plot([cx + half - 12, cx + half - 2], [cy - half + 3] * 2, color=INK, lw=1.6, solid_capstyle='butt',
               zorder=7)
        b.text(cx + half - 7, cy - half + 4.0, '10 nm', color=INK, fontsize=9, ha='center', va='bottom', zorder=7)
        e, _ = edge_length(D)
        cxy = (D['nodes'] * D['Lx'])[D['triangles']].mean(axis=1)
        near = np.hypot(cxy[:, 0] - cx, cxy[:, 1] - cy) < g / 2
        info['neck_nm'] = float(g)
        info['neck_elements_across'] = float(g / np.median(e[near])) if near.any() else float('nan')
    if C is not None:
        pc = [q for q in C['pores'] if abs(q[1]) < 1e-9 or abs(q[1] - C['H']) < 1e-9]
        xc = pc[0][0] if pc else C['pores'][1][0]
        c = box(60, yl, hl, hl)
        draw_mesh(c, C, (xc - 40, xc + 40), (-40, 40), 0.18, seam=True)
        panel(c, 'i', 'cut pore of (c)')
        c.text(xc, 3, 'periodic\nboundary', color=ORANGE, fontsize=9, ha='center', va='bottom', zorder=7)
    if A is not None:
        dd = box(120, yl, 36, hl)
        e, d = edge_length(A)
        bins = np.logspace(-1, math.log10(max(d.max(), 30)), 34)
        k = np.digitize(d, bins)
        xm, med, lo, hi = [], [], [], []
        for i in range(1, len(bins)):
            sel = k == i
            if sel.sum() >= 20:
                xm.append(math.sqrt(bins[i - 1] * bins[i]))
                med.append(np.median(e[sel]))
                lo.append(np.percentile(e[sel], 10))
                hi.append(np.percentile(e[sel], 90))
        for yy in (lo, hi):                  # 10 and 90 % (version 5: lines, no band)
            dd.plot(xm, yy, color=BLUE, lw=0.8, ls=(0, (1, 1.2)), zorder=2)
        dd.plot(xm, med, '-', color=BLUE, lw=1.3, zorder=3)
        xx = np.logspace(-1, 3, 300)
        dd.plot(xx, sizing_law(xx, 0.5, 2.5), color=INK, lw=0.9, ls=(0, (3, 2)), zorder=2)
        dd.set_xscale('log')
        dd.set_xlim(0.1, 1000)
        dd.set_ylim(0, 4.2)                      # version 5: room for the legend
        from matplotlib.ticker import FixedLocator, FixedFormatter
        dd.xaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100, 1000]))
        dd.xaxis.set_major_formatter(FixedFormatter(['', '1', '10', '100', '1000']))
        dd.set_xlabel('Distance to wall (nm)', labelpad=1)
        dd.set_ylabel('Element edge (nm)')
        from matplotlib.lines import Line2D
        dd.legend([Line2D([], [], color=BLUE, lw=1.3), Line2D([], [], color=BLUE, lw=0.8, ls=(0, (1, 1.2))),
                   Line2D([], [], color=INK, lw=0.9, ls=(0, (3, 2)))], ['median', '10, 90 %', 'size field'],
                  loc='upper left', handlelength=1.45, borderaxespad=0.4, frameon=False,
                  borderpad=0.12, handletextpad=0.35, labelspacing=0.17)
        panel(dd, 'j', 'basic, G5s')
        info['h_wall'] = float(np.median(e[d < 1.0]))
        info['h_far'] = float(np.median(e[d > 40.0]))
        info['basic_triangles'] = int(len(A['triangles']))
    if preview:
        fig.text(6 / W, 1.0 / Hf, 'PREVIEW from locally generated meshes; the paper figure is drawn from '
                 'p6_arrange_meshes.zip of the AWS run', fontsize=9, color=ORANGE, va='bottom')
    save(fig, out, 'Fig_arrange_mesh')
    plt.close(fig)
    return info


def fig_mesh_variants(M, out, preview=False):
    """Supplement S6: the interpretation variants and the cells in series (G5s), same style."""
    plt = mpl()
    cmap, nrm = _size_style()
    W, Hf = 160.0, 108.0
    fig = plt.figure(figsize=(W * MM, Hf * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / Hf, w / W, h / Hf])
    m = M.get('A100c', 'G5s')
    if m is not None:
        size_cell(fig, box(6, 86, 150, 15), m, 0.12, (0.905, 0.04, 0.088, 0.92), nrm, cmap,
                  'Basic, x measured to the pore centre', _counts(M, 'A100c'), 'a')
    m = M.get('A100s', 'G5s')                        # version 4: this variant exists on G4s only
    lvl = 'G5s'
    if m is None:
        m, lvl = M.get('A100s', 'G4s'), 'G4s'
    if m is not None:
        size_cell(fig, box(6, 24, 72, 36), m, 0.12, (0.60, 0.20, 0.30, 0.60), nrm, cmap,
                  'Basic, four rows (their Fig. 1)' + (', G4s mesh' if lvl == 'G4s' else ''),
                  _counts(M, 'A100s'), 'b')
    place = {'N4': (86.0, 56.0, 70.0), 'N2': (86.0, 24.0, 35.0), 'ref1': (131.0, 24.0, 17.5)}   # x, y, width (mm)
    for (geom, label), letter in zip(GALLERY_SERIES, 'cde'):
        m = M.get(geom, 'G5s')
        if m is not None:
            x, y, w = place[geom]
            size_cell(fig, box(x, y, w, 17.5), m, 0.25, None, nrm, cmap, label, _counts(M, geom), letter)
    for t in [tx for ax in fig.axes for tx in ax.texts]:
        if 'triangles' in t.get_text() and ('200 ×' in t.get_text() or '100 × 100' in t.get_text()):
            t.set_text(t.get_text().replace(';  triangles ', '\ntriangles '))   # v8: two lines, centred
            t.set_position((0.5, -0.03))
            t.set_horizontalalignment('center')
    _size_colourbar(fig, [58 / W, 5 / Hf, 44 / W, 2.0 / Hf], cmap, nrm, 'mean element edge (nm)')   # v8: centred
    if preview:
        fig.text(6 / W, 1.0 / Hf, 'PREVIEW from locally generated meshes', fontsize=9, color=ORANGE, va='bottom')
    save(fig, out, 'FigS6_meshes_variants')
    plt.close(fig)


def write_mesh_table(M, res, out):
    """Supplement table: triangles of every geometry and level that a case used."""
    rows = sorted({(r['geom'], r['level']) for n, r in res.items() if n.startswith('gray_')})
    lines = ['% Supplement table: triangles of every strip mesh used (written by p6_arrange_figures.py)']
    for geom, lev in rows:
        m = M.get(geom, lev)
        if m is not None:
            lines.append(f'{geom} & {lev} & {m["Lx"]:.0f} $\\times$ {m["H"]:.0f} & {len(m["pores"])} & '
                         f'{len(m["triangles"])} & {len(m["nodes"])}\\\\')
    with open(os.path.join(out, 'tab_meshes.tex'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


# ---------------------------------------------------------------------------------------------------
# Supplement S5b: directions
# ---------------------------------------------------------------------------------------------------
def fig_directions(N, out):
    plt = mpl()
    nd = N['nd']
    fig, axs = plt.subplots(1, 2, figsize=(160 * MM, 58 * MM))
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.2, top=0.88, wspace=0.32)
    dirs = [8, 16, 32, 64]
    for s, c, mk, lab in (('A100', BLUE, 'o', 'basic'), ('C100', ORANGE, 's', 'staggered')):
        if s not in nd:
            continue
        axs[0].plot(dirs, [nd[s]['kappa'][d] for d in dirs], '-' + mk, color=c, mfc=c,
                    mec='white', mew=0.65, ms=4.8, lw=1.2, label=lab)
        axs[1].plot(dirs, [nd[s]['R'][d] for d in dirs], '-' + mk, color=c, mfc=c,
                    mec='white', mew=0.65, ms=4.8, lw=1.2, label=lab)
    for a, ylab, letter in ((axs[0], r'$\kappa_{\mathrm{eff}}$ (W m$^{-1}$ K$^{-1}$)', 'a'),
                            (axs[1], r'$\mathcal{R}$ (%)', 'b')):
        a.set_xscale('log', base=2)
        a.set_xticks(dirs, [str(d) for d in dirs])
        a.xaxis.set_minor_locator(plt.NullLocator())
        a.set_xlabel(r'Number of directions $N_d$', labelpad=1)
        a.set_ylabel(ylab)
        panel(a, letter, 'gray model, G4s')
    _inside(axs[0], *axs[0].get_legend_handles_labels(), 'lower right', inset=0.68)
    save(fig, out, 'FigS5b_directions')
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------
# table and numbers files
# ---------------------------------------------------------------------------------------------------
def write_table(N, out):
    lines = ['% rows of Table 7 (tab:arrange), written by p6_arrange_figures.py; R in %, convention kF/kR - 1']
    for r in N['rows']:
        name = r['name'] + ('' if r['gap'] == 100 else r', $x=200$~nm')
        lines.append(f"{name} & {r['g4']:.3f} & {r['g5']:.3f} & {r['h0']:.3f} & {r['kF']:.1f} & {r['mc']:.0f} & "
                     f"{r['ratio']:.3f}\\\\")
    with open(os.path.join(out, 'tab_arrange.tex'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def write_table_si(S, out):
    """Version 2: the rows of Table 8 (tab:arrange_si), silicon in the arrays and in series, R in % (ours)."""
    f3 = lambda v: '--' if v is None else f'${v:.3f}$'
    lines = ['% rows of Table 8 (tab:arrange_si), written by p6_arrange_figures.py version 2; R in %, our convention']
    for r in S['table']:
        lines.append(f"{r['name']} & {f3(r['g4'])} & {f3(r['g5'])} & {f3(r['h0'])} & ${r['kF']:.1f}$ & "
                     f"${r['gray']:.3f}$ & ${r['ratio']:.2f}$ & ${100 * r['channel']:.0f}\\%$ \\\\")
    with open(os.path.join(out, 'tab_arrange_si.tex'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def numbers_si_lines(S, extra2):
    """Version 2: the silicon block of arrange_numbers.txt."""
    L = ['', 'SILICON (stage 2: log8, 37 groups, 300 K; 16 directions; R in %, ours, their convention in brackets)']
    for s, v in S['rows'].items():
        L.append(f"  {v['name']:10s} G4s {v['g4']:.5f}  G5s {v['g5']:.5f} ({100 * v['e2']:+.2f} %)  h->0 {v['h0']:.5f} "
                 f"({v['h0c']:.5f})  kappa F/R {v['kF']:.2f}/{v['kR']:.2f}  gray 16 dir. {v['gray16']:.5f}  "
                 f"Si/gray {v['ratio']:.4f}  MFP channel {100 * v['channel']:.1f} %  MC {v['mc']:.0f} % = "
                 f"{v['mc_ratio']:.0f} x silicon")
    sg = S['single']
    L.append(f"  single cell (G5s): Si {sg['R']:.5f}, gray {sg['gray']:.5f}, ratio {sg['ratio']:.4f}")
    se = S['series']
    L.append(f"  series (G5s): R(1) {se['R1']:.5f}; Si R(2)/R(1) {se['r2']:.4f}, R(4)/R(1) {se['r4']:.4f}; "
             f"gray 16 dir. {se['g_r2']:.4f}, {se['g_r4']:.4f}")
    for r in S['table']:
        L.append(f"  table row: {r['name']:28s} Si/gray {r['ratio']:.4f}  kappa_F {r['kF']:.2f}  MFP channel "
                 f"{100 * r['channel']:.1f} %")
    for s, a in S['angular'].items():
        L.append(f"  angular {s}: q Si (G1s) {a['q_Si_G1s']:+.2f} %, gray (G1s) {a['q_gray_G1s']:+.2f} %, s {a['s']:.3f}; "
                 f"gray h->0 {a['q_gray_h0']:+.2f} % -> Si {a['q_Si_estimated']:+.2f} %, R(32 dir.) {a['R_Si_32_estimated']:.4f}"
                 + '; gray trend ' + ', '.join(f'{k} {v:+.2f}' for k, v in a.get('gray_trend', {}).items()))
    for n, m in S['maps'].items():
        L.append(f"  maps {n}: x < {m['split']:.0f} nm {m['first']:+.3f} %, x > {m['split']:.0f} nm {m['second']:+.3f} %, "
                 f"sum |r_c| {m['abs_sum']:.3f}, net {m['net']:+.4f} (net/sum {m['net'] / m['abs_sum']:.3f}); "
                 f"T {m['T0']:.2f} -> {m['Tsplit']:.2f} -> {m['Tend']:.2f} K; |J| max {m['jmax']:.2f} x mean")
    if S['rules']:
        L.append('  RULES of p6_arrange stage 2: ' + ', '.join(f'{k} {pf(v)}' for k, v in S['rules'].items()))
    if extra2:
        L.append(f"  silicon maps (S7): |J|/Jbar 1/{extra2['jmax']:g}-{extra2['jmax']:g}; r_c +-{extra2['rmax']:g} % per (100 nm)^2")
    return L


def write_numbers(N, extra, src, out):
    L = [f'p6_arrange_figures.py version {VERSION}; source {src}', '']
    L.append('PUBLISHED STRUCTURES (gray model, their convention kF/kR - 1, %)')
    L.append('  structure            gap  N_d   G4s      G5s      h->0     kappa_F(h->0)  MC    ratio   cells G4s/G5s')
    for r in N['rows']:
        L.append(f"  {r['name']:18s} {r['gap']:4d} {r['nd']:4d}  {r['g4']:7.3f}  {r['g5']:7.3f}  {r['h0']:7.3f}  "
                 f"{r['kF']:9.2f}     {r['mc']:4.0f}  {r['ratio']:6.3f}   {r['cells4']}/{r['cells5']}")
    if 'spearman' in N:
        L.append(f"  rank correlation with the Monte Carlo values (I4): {N['spearman']:+.3f}; ratio range "
                 f"{N['ratio_range'][0]:.3f}-{N['ratio_range'][1]:.3f}")
    for k, lab in (('sens_centre', 'basic, x to the pore centre (G5s, 32 dir.)'),
                   ('sens_four_rows', 'basic, four rows per 500 nm (G4s, 16 dir.)')):
        if k in N:
            L.append(f'  sensitivity {lab}: {N[k][0]:.3f} % vs basic {N[k][1]:.3f} % ({100 * (N[k][0] / N[k][1] - 1):+.1f} %)')
    L.append('')
    L.append('DIRECTIONS (gray, G4s): kappa_eff_F (W/mK) and R (%) for 8 / 16 / 32 / 64')
    for s, d in N['nd'].items():
        L.append(f"  {NAMES[s[0]]:10s} kappa " + ' / '.join(f"{d['kappa'][x]:.2f}" for x in (8, 16, 32, 64))
                 + '   R ' + ' / '.join(f"{d['R'][x]:.4f}" for x in (8, 16, 32, 64)))
        L.append(f"             8 vs 32: kappa {d['k8_32']:+.2f} %, R {d['R8_32']:+.2f} %;  16 vs 32: kappa "
                 f"{d['k16_32']:+.2f} %, R {d['R16_32']:+.2f} %;  32 vs 64: kappa {d['k32_64']:+.2f} %, R {d['R32_64']:+.2f} %")
    L.append('')
    if 'series' in N:
        s = N['series']
        L.append(f"SERIES (gray, G5s, 32 dir.): R(1) = {s['R1']:+.5f} %, R(2)/R(1) = {s['r2']:.4f}, R(4)/R(1) = {s['r4']:.4f}"
                 f"  (1/N: 0.5, 0.25)")
    for k, v in N.items():
        if k.startswith('mirror_'):
            L.append(f'MIRROR CONTROL {k[7:]}: R = {v:+.2e} %')
    L.append(f"LARGEST |R_C_only| of the gray cases (heat-capacity channel): {N['R_C_only_max']:.1e} %")
    L.append(f"LARGEST |R_2nd/R - 1| of the gray cases with |R| >= 0.01 % (second-order formula vs exact): "
             f"{N['second_order_dev']:.2e}")
    if N['rules']:
        L.append('RULES of p6_arrange summary: ' + ', '.join(f'{k} {pf(v)}' for k, v in N['rules'].items()))
    L.append(f"MAPS: |J|/Jbar colour range 1/{extra['jmax']:g}-{extra['jmax']:g}; r_c range +-{extra['rmax']:g} % per (100 nm)^2")
    if 'mesh' in extra:
        m = extra['mesh']
        L.append(f"MESH (G5s): basic {m['basic_triangles']} triangles; median edge {m['h_wall']:.2f} nm "
                 f"within 1 nm of a wall, {m['h_far']:.2f} nm beyond 40 nm; compr.-staggered neck {m['neck_nm']:.2f} nm "
                 f"= {m['neck_elements_across']:.0f} median elements")
    if N.get('si'):                                         # version 2
        L += numbers_si_lines(N['si'], extra.get('si_maps'))
    with open(os.path.join(out, 'arrange_numbers.txt'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    return L


# ---------------------------------------------------------------------------------------------------
# self-test: synthetic results with the exact file layout
# ---------------------------------------------------------------------------------------------------
def synthetic_field(r):
    """A synthetic field file (TEST ONLY) for one synthetic case: exact keys, invented values."""
    import matplotlib.tri as mtri
    Lx, H, pores = r['Lx_nm'], r['H_nm'], r['mesh']['pores']
    gx, gy = np.meshgrid(np.linspace(0, 1, 121), np.linspace(0, H / Lx, max(13, int(121 * H / Lx))))
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    keep = np.ones(len(pts), bool)
    for x, y, rr in pores:
        for k in (-1, 0, 1):
            keep &= np.hypot(pts[:, 0] - x / Lx, pts[:, 1] - (y + k * H) / Lx) > rr / Lx
    pts = pts[keep]
    t = mtri.Triangulation(pts[:, 0], pts[:, 1])
    tri = t.triangles
    c = pts[tri].mean(axis=1)
    inside = np.zeros(len(tri), bool)
    for x, y, rr in pores:
        for k in (-1, 0, 1):
            inside |= np.hypot(c[:, 0] - x / Lx, c[:, 1] - (y + k * H) / Lx) < rr / Lx
    tri = tri[~inside]
    c = pts[tri].mean(axis=1)
    p = pts[tri]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) -
                        (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    TF = TL - (TL - TC) * c[:, 0]
    TR = TC + (TL - TC) * c[:, 0]
    Jx = np.full(len(c), r['kF'] * (TL - TC) / (area.sum() * Lx * 1e-9))     # same units as the solver
    J = np.column_stack([Jx, 0.1 * Jx * np.sin(20 * c[:, 1])])
    dens = np.sin(6 * c[:, 0]) * area
    dens *= (r['R_2nd'] * 0.9) / dens.sum()
    b = io.BytesIO()
    np.savez_compressed(b, nodes=pts, triangles=tri, area=area, centers=c, Lx_nm=Lx, H_nm=H, density=dens,
                        contact_part=r['R_2nd'] * 0.1, T_F=TF, T_R=TR, J_F=J, J_R=J)
    return b.getvalue()


def make_synthetic(path):
    """A small synthetic results zip (TEST ONLY): exact layout and keys, invented numbers."""
    rng = np.random.default_rng(7)
    zf = zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED)

    def strip_geom(s):
        if s in ('ref1',):
            return 100.0, 100.0, [(35.0, 50.0, 18.0)]
        if s == 'N2':
            return 200.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(2)]
        if s == 'N4':
            return 400.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(4)]
        if s == 'S1':
            return 200.0, 100.0, [(50.0, 50.0, 18.0), (150.0, 50.0, 18.0)]
        st, gap = s[0], (100.0 if s.endswith('100') or s.endswith('c') or s.endswith('s') else 200.0)
        x0 = gap if s.endswith('c') else gap + 25
        if s == 'A100s':
            return 1000.0, 500.0, [(x0 + 100 * k, 100 + 100 * j, 25.0) for k in range(4) for j in range(4)]
        if st in 'ABCD':
            p = {'A': 100, 'B': 75, 'C': 100, 'D': 37.5}[st]
            return 1000.0, 100.0, [(x0 + p * k, 0.0 if st in 'CD' and k % 2 else 50.0, 25.0) for k in range(4)]
        if st == 'E':
            return 1000.0, 500.0, [(x0 + 100 * k, 450 - 100 * j, 25.0) for k in range(5) for j in range(5 - k)]
        if st == 'F':
            return 1000.0, 500.0, [(x0 + 100 * k, 50 + 50 * k + 100 * j, 25.0) for k in range(5) for j in range(5 - k)]
        return 1000.0, 500.0, [(x0 + 100 * k, 31.25 + 31.25 * k + 62.5 * j, 25.0) for k in range(8) for j in range(8 - k)]

    def case(name):
        parts = name.split('_')
        if name in ('T3', 'T4', 'T5', 'S1'):
            geom, lev, nd, model = ('S1' if name == 'S1' else 'ref1'), 'G5s', (32 if name == 'T5' else 8), 'log8'
        else:
            geom, lev, nd, model = parts[1], parts[2], int(parts[3][2:]), 'gray'
        Lx, H, pores = strip_geom(geom)
        h = {'G4s': 0.0016, 'G5s': 0.0011, 'G5c': 0.0011}[lev] * (1000.0 / Lx)
        seed = sum(ord(ch) for ch in geom)              # same base on both levels of a structure
        base = (1.0 + 0.06 * (seed % 17)) if geom not in ('S1',) else 0.0
        R = base * (1 + 0.8 * h)
        kR = 8.0 + rng.random()
        kF = kR / (1 - R / 100) if R >= 0 else kR
        r = dict(L_nm=Lx, groups=1, cells=int(3e4 * (H / 100) * (0.0016 / h)), h=h, kF=kF, kR=kR,
                 R=100 * (kF - kR) / max(kF, kR), R_2nd=100 * (kF - kR) / max(kF, kR) * 1.01, converged=True,
                 R_C_only=1e-12, schur=dict(worst_residual=1e-13, matvecs=500), case=name, version=2, geom=geom,
                 level=lev, model=model, nd=nd, Lx_nm=Lx, H_nm=H, kappa_eff_F=kF / (H / Lx), kappa_eff_R=kR / (H / Lx),
                 R_chakraborty_convention=100 * (kF / kR - 1), mesh=dict(pores=[list(p) for p in pores]),
                 seconds=60.0, peak_gb=1.0)
        return r

    res = {n: case(n) for n in CASES if n not in EXPECTED_MISSING}      # as in the real run
    for n, r in res.items():
        zf.writestr(f'work/arrange/{n}.json', json.dumps(r))
    rows = []
    for s in PUBLISHED_STRUCTS:
        if f'gray_{s}_G4s_nd{ND_PUB[s]}' in EXPECTED_MISSING:
            continue
        a, b = res[f'gray_{s}_G4s_nd{ND_PUB[s]}'], res[f'gray_{s}_G5s_nd{ND_PUB[s]}']
        v = h0_two([(a['h'], a['R_chakraborty_convention']), (b['h'], b['R_chakraborty_convention'])])
        rows.append(dict(structure=s, R_h0=v, kappa_F_h0=h0_two([(a['h'], a['kappa_eff_F']), (b['h'], b['kappa_eff_F'])]),
                         R_published=PUBLISHED[s]))
    sio = io.StringIO()
    w = csv.DictWriter(sio, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    zf.writestr('table_arrange.csv', sio.getvalue())
    zf.writestr('arrange_summary.json', json.dumps(dict(version=2, stage=1, rules={'T3': True}, rows=[])))
    for n in FIELD_CASES:
        zf.writestr(f'work/arrange/fields/{n}.npz', synthetic_field(res[n]))
    zf.close()


def make_synthetic2(path, res1):
    """A synthetic stage-2 zip (TEST ONLY, version 2): exact layout and keys, invented numbers; res1 = the
    synthetic stage-1 cases (the gray 16-direction values of the table come from them)."""
    zf = zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED)
    geo = {'A100': (1000.0, 100.0, [(125.0 + 100 * k, 50.0, 25.0) for k in range(4)]),
           'C100': (1000.0, 100.0, [(125.0 + 100 * k, 0.0 if k % 2 else 50.0, 25.0) for k in range(4)]),
           'ref1': (100.0, 100.0, [(35.0, 50.0, 18.0)]),
           'N2': (200.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(2)]),
           'N4': (400.0, 100.0, [(35.0 + 100 * k, 50.0, 18.0) for k in range(4)])}
    hl = {'G1s': 0.0045, 'G2s': 0.0032, 'G4s': 0.0016, 'G5s': 0.0011}
    res = {}
    for n in STAGE2_CASES:
        if n == 'T4_v3':
            r = dict(res1['T4'])
            r.update(case=n, nd_used=r['nd'], version=3, R_lambda_only=0.9 * r['R_2nd'], R_C_only=0.1 * r['R_2nd'])
            res[n] = r
            continue
        if n == 'gray_A100_G4s_nd16_v3':
            r = dict(res1['gray_A100_G4s_nd16'])
            r.update(case=n, nd_used=r['nd'], version=3, R_lambda_only=r['R_2nd'], R_C_only=1e-12)
            res[n] = r
            continue
        parts = n.split('_')
        model = 'log8' if parts[0] == 'Si' else 'gray'
        geom, lev, nd = parts[1], parts[2], int(parts[3][2:])
        Lx, H, pores = geo[geom]
        h = hl[lev] * (1000.0 / Lx)
        base = {'A100': 2.0, 'C100': 1.95, 'ref1': 0.5, 'N2': 0.42, 'N4': 0.31}[geom] * (0.25 if model == 'log8' else 1.0)
        R = base * (1 + 0.8 * h) * (1.03 if nd == 16 and lev == 'G1s' else 1.0)
        kR = 40.0 if model == 'log8' else 9.0
        kF = kR / (1 - R / 100)
        res[n] = dict(case=n, version=3, geom=geom, level=lev, model=model, nd=nd, nd_used=nd, Lx_nm=Lx, H_nm=H, h=h,
                      cells=int(3e4 * (0.0016 / h)), kF=kF, kR=kR, R=100 * (kF - kR) / kF,
                      R_2nd=100 * (kF - kR) / kF * 1.003, R_chakraborty_convention=100 * (kF / kR - 1),
                      kappa_eff_F=kF / (H / Lx), kappa_eff_R=kR / (H / Lx), converged=True,
                      R_lambda_only=0.91 * 100 * (kF - kR) / kF * 1.003, R_C_only=0.09 * 100 * (kF - kR) / kF * 1.003,
                      schur=dict(worst_residual=2e-13, matvecs=2000), schur_capped=1, mesh=dict(pores=[list(q) for q in pores]),
                      seconds=3600.0, peak_gb=10.0)
    for n, r in res.items():
        zf.writestr(f'work/arrange/{n}.json', json.dumps(r))
    for n in SI_FIELD_CASES:
        zf.writestr(f'work/arrange/fields/{n}.npz', synthetic_field(res[n]))
    rows = []
    for s in ('A100', 'C100'):
        a, b = res[f'Si_{s}_G4s_nd16'], res[f'Si_{s}_G5s_nd16']
        ga, gb = res1[f'gray_{s}_G4s_nd16'], res1[f'gray_{s}_G5s_nd16']
        h0 = lambda k: h0_two([(a['h'], a[k]), (b['h'], b[k])])
        rows.append(dict(structure=s, model='log8', nd=16, quoted='h->0', R_Si_G4s=a['R'], R_Si_G5s=b['R'], R_Si=h0('R'),
                         R_Si_chakraborty=h0('R_chakraborty_convention'), kappa_F=h0('kappa_eff_F'),
                         kappa_R=h0('kappa_eff_R'), R_gray_nd16=h0_two([(ga['h'], ga['R']), (gb['h'], gb['R'])]),
                         ratio_Si_gray=0.0, ratio_single_pore=0.0, I2='synthetic'))
    sio = io.StringIO()
    w = csv.DictWriter(sio, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    zf.writestr('table_arrange_stage2.csv', sio.getvalue())
    ang = {s: dict(q_Si_G1s=3.0, q_gray_G1s=4.0, s=0.75, q_gray_h0=9.0, q_Si_estimated=6.75, R_Si_32_estimated=0.47,
                   gray_trend={'G1s': 4.0, 'G2s': 5.5}) for s in ('A100', 'C100')}
    zf.writestr('arrange_stage2_summary.json', json.dumps(dict(version=3, stage=2, rules={'V3': True, 'C2': True},
                                                               angular=ang)))
    zf.close()


# ---------------------------------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description='Paper 6, Section 4.8: figures from the p6_arrange stage-1 and stage-2 results.')
    ap.add_argument('--zip', default='p6_arrange_results.zip', help='results zip (or the unzipped folder)')
    ap.add_argument('--out', default='arrange_figs')
    ap.add_argument('--meshes', default='', help='zip (or folder) with work/arrange/meshes/*.npz, optional')
    ap.add_argument('--stage2', default='', help='version 2: the stage-2 zip p6_arrange_stage2_results.zip (silicon), optional')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        a.zip, a.out, a.stage2 = 'selftest_results.zip', 'selftest_figs', 'selftest_stage2.zip'
        make_synthetic(a.zip)
        R0 = Results(a.zip)
        make_synthetic2(a.stage2, {n: R0.case(n) for n in CASES if R0.case(n)})
    os.makedirs(a.out, exist_ok=True)
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)
    R = Results(a.zip)
    log(f'p6_arrange_figures.py version {VERSION}: {a.zip} (md5 {R.md5()})' + ('  [SELF-TEST, synthetic data]' if a.selftest else ''))
    ok, res, fields, summ, table = run_checks(R, log)
    N = numbers(res, summ)
    res2, fields2 = {}, {}
    if a.stage2:                                      # version 2: silicon
        R2 = Results(a.stage2)
        log(f'stage 2: {a.stage2} (md5 {R2.md5()})')
        ok2, res2, fields2, summ2 = run_checks2(R2, res, log)
        ok.update(ok2)
        try:
            N['si'] = numbers2(res, res2, summ2, fields2)
        except (KeyError, TypeError, ZeroDivisionError):
            import traceback
            traceback.print_exc()
            ok['G4'] = False
    extra = dict(jmax=float('nan'), rmax=float('nan'))
    Mz = Meshes(a.meshes) if a.meshes else None
    try:
        fig_arrange(res, N, a.out, Mz)
        if N.get('si'):                               # version 3: silicon rows in Fig. 11, gray colour scales
            extra = fig_maps({**res, **res2}, {**fields, **fields2}, a.out, MAP_ROWS_WITH_SI,
                             scale_rows=[r[0] for r in MAP_ROWS])
        else:
            extra = fig_maps(res, fields, a.out)
        if N['nd']:
            fig_directions(N, a.out)
        mk = {'basic': 'gray_A100_G5s_nd32', 'staggered': 'gray_C100_G5s_nd32', 'compr': 'gray_D100_G5s_nd32'}
        if all(fields.get(v) is not None and res.get(v) for v in mk.values()):
            extra['mesh'] = fig_mesh({k: mesh_from_field(fields[v], res[v]['mesh']['pores']) for k, v in mk.items()},
                                     a.out)
        write_table(N, a.out)
        if N.get('si'):                               # version 2: Supplement S7 and Table 8
            extra['si_maps'] = fig_maps(res2, fields2, a.out, SI_MAP_ROWS, 'FigS7_arrange_maps_silicon')
            write_table_si(N['si'], a.out)
        L = write_numbers(N, extra, f'{a.zip} md5 {R.md5()}', a.out)
        files = ['Fig_arrange.pdf', 'Fig_arrange.png', 'Fig_arrange_maps.pdf', 'Fig_arrange_maps.png',
                 'tab_arrange.tex', 'arrange_numbers.txt', 'Fig_arrange_mesh.pdf'] + (['FigS5b_directions.pdf'] if N['nd'] else [])
        if N.get('si'):
            files += ['FigS7_arrange_maps_silicon.pdf', 'FigS7_arrange_maps_silicon.png', 'tab_arrange_si.tex']
        written = all(os.path.getsize(os.path.join(a.out, f)) > 0 for f in files)
        finite = all(math.isfinite(r[k]) for r in N['rows'] for k in ('g4', 'g5', 'h0', 'kF', 'ratio'))
        if N.get('si'):
            finite &= all(math.isfinite(v) for r in N['si']['table'] for k, v in r.items() if isinstance(v, float))
        ok['F7'] = written and finite and math.isfinite(extra['rmax'])
    except Exception as e:                          # noqa: BLE001 - reported as a failed check
        import traceback
        traceback.print_exc()
        ok['F7'] = False
    log(f'F7  {pf(ok["F7"])}  figures, table and numbers written; all quoted numbers finite')
    if a.meshes:
        ok['F9'] = mesh_counts_check(Mz, res, log)
        try:
            extra['mesh'] = fig_mesh_full(Mz, a.out)        # replaces the field-file version of Fig_arrange_mesh
            fig_mesh_variants(Mz, a.out)
            write_mesh_table(Mz, res, a.out)
            write_numbers(N, extra, f'{a.zip} md5 {R.md5()}', a.out)
        except Exception:                           # noqa: BLE001 - reported as a failed check
            import traceback
            traceback.print_exc()
            ok['F9'] = False
    log('A1  artwork rules of the journal (IJHMT initial check, 18 Dec 2026), at the printed widths '
        '(Fig. 9 154.56 mm, Figs 10-11 168 mm, Supplement 161 mm)')
    final = {name: (ok_a, text) for name, ok_a, text in ARTWORK}        # a figure drawn twice: its last version
    for name, (ok_a, text) in final.items():
        log(f'      {text}  {pf(ok_a)}')
    ok['A1'] = bool(final) and all(ok_a for ok_a, _ in final.values())
    verdict = all(ok.values())
    log('ALL CHECKS PASSED' if verdict else 'CHECKS FAILED: ' + ', '.join(k for k, v in ok.items() if not v))
    with open(os.path.join(a.out, 'arrange_figures_checks.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    for fn in sorted(os.listdir(a.out)):
        p = os.path.join(a.out, fn)
        with open(p, 'rb') as f:
            print(f'  {hashlib.md5(f.read()).hexdigest()[:12]}  {fn}')
    return 0 if verdict else 1


if __name__ == '__main__':
    sys.exit(main())
