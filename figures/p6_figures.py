#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_figures.py  --  Figures 1-8 and the single-cell data tables of the paper, from the result archives
======================================================================================================
This is version 9 of the project's figure script (27 November 2026, md5 566a2b81) with the code of one
figure that belongs to a separate study removed (its two options, its checks F2 and F3, two pinned
inputs and two helpers). The code of every figure and table of this paper is unchanged, line for line,
and writes identical files.

Figures and their inputs
    Fig_model, Fig_groups, Fig_sizemap, Fig_tempmap     --converged  (as in version 4)
    Fig_density_map   --specdesign: converged maps at L = 100 nm, G6c (off-centre and centred pore,
                      heat-capacity channel, running sums, shares of the two channels and of the
                      decades of mean free path in the mean-free-path channel). Was: four groups.
    Fig_design        --specdesign: converged scan at L = 30 and 100 nm, G7c-verified designs, with
                      the verified four-group values for comparison. Was: four groups (p6_design).
    Fig_kernel_adjoint --adjoint (gray kernel, unchanged); with --specdesign the four-group markers
                      g1-g4 are replaced by the band of Knudsen numbers (decade 10-100 nm at L = 100 nm)
                      that carries most of the converged rectification.
    --design (p6_design, four groups) and the four-group density map of --adjoint are no longer drawn.

Nothing is computed except plotting quantities (sums, ratios, shares, interpolations) and the tables of
numbers quoted in the manuscript, which are written to text files.

INPUTS (each figure is drawn when its inputs are given; a folder or a zip is accepted for each)
    --converged  p6_aws_results.zip (AWS, 24 Nov)   -> Fig_model, Fig_groups, Fig_sizemap, Fig_tempmap
    --specdesign p6_specdesign_results.zip (AWS, 25 Nov)          -> Fig_density_map, Fig_design
    --adjoint    the Stage 2a results (AWS, 9-10 Nov; folder work/ with kernel/ and maps/)
                                                    -> Fig_kernel_adjoint

CHECKS (F0-F6 fixed 19 November 2026; F7 fixed 24 November 2026 and F8 25 November 2026, each before
        the script was run on the corresponding AWS results; a figure is written only if the checks of
        its inputs pass)
    F0  md5 of the inputs whose files are archived with known md5 (kernel and map files of the
        adjoint run, the two summaries of the AWS run).
    F4  adjoint run: G6c off-centre R_2nd = 0.121507 %, centred 0.000365 % (maps_summary), kernel
        minimum K = -2.3288 at Kn = 0.5 (G6c), within 1e-5 (absolute, in %).
    F6  (used inside F8d) four-group verified maxima of Stage 3 (Colab, 11 Nov): 0.3065 % (L = 30 nm)
        and 0.2320 % (L = 100 nm).
    F7  AWS run: (a) 108 group runs and 284 map runs, all converged; (b) groups_summary: converged
        scheme log8, every |R_log16/R_log8 - 1| and |k_log16/k_log8 - 1| <= 1 % at the nine points;
        (c) specmap_summary: scheme log8, no case not converged, twelve maxima, R_max at 150 / 300 /
        700 K = 0.41580 / 0.14845 / 0.05223 % within 5e-5 (the values printed by the run);
        (d) the maxima of specmap_summary are reproduced from specmap_map.csv by the same parabola
        in ln L within 1e-9 (consistency of the two files); (e) the bulk conductivities used for
        S = kappa_eff/kappa_bulk (table KBULK, 12 Nov run) equal those of materials_groups_summary.json
        at 150, 300 and 700 K within 0.01 W/mK, and every map run has 36-39 groups.
    F8  p6_specdesign run: (a) 140 scan runs (2 models x 2 sizes x 35 designs), 16 G7c runs and 4 maps,
        all converged; (b) rule S1 true for the four scans and M1, M2 true for the four maps, M3 true
        for the two centred maps; (c) best converged verified design at L = 100 nm = 0.24576 % and at
        L = 30 nm = 0.18395 % within 5e-5 (values printed by the run); (d) the four-group verified
        maxima reproduce F6 (Stage 3 on Colab) within 5e-4 - an independent check of the solver on
        another machine; (e) with --converged also given, the converged map at (300 K, 100 nm, G6c)
        equals the second-order value of the p6_specmap run at the same point within 1e-9.
    (F1 and F5 of version 3 checked the four-group summaries and are no longer used.)

USAGE (any machine with numpy and matplotlib; on MARWAN as for version 3)
    module purge
    module load GCCcore/12.3.0 Python/3.11.3-GCCcore-12.3.0
    source ~/paper6/p6_env/bin/activate
    cd ~/paper6/p6_figures
    python p6_figures.py --converged p6_aws_results.zip --specdesign p6_specdesign_results.zip \
        --angular p6_angular_results.zip --fields p6_fields_results.zip
    (add --adjoint <adjoint results> to redraw Fig_kernel_adjoint)
    Exit status 0 only if the checks of every input given pass.

OUTPUTS (p6_figures_out/): the figures as PDF (vector) and PNG (300 dpi), 160 mm wide;
    figures_numbers.txt (the checks and the numbers quoted from the figures); and the data tables as
    CSV: table_groups.csv (Table S3), table_size_300K.csv (Table S6), table_temperature.csv (Table S7),
    table_design.csv (Table S8), table_angular.csv (Table S5), table_maps.csv and table_fields.csv
    (Section 4.4 of the paper).

Prepared with Claude for O. Soubai, 24-27 November 2026 (versions 6 and 7: 25 November; 8: 26 November; 9: 27 November).
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import sys
import zipfile

import numpy as np

# ---------------------------------------------------------------------------------------------------
# pinned inputs and reference values (the runs of 9-24 November 2026)
# ---------------------------------------------------------------------------------------------------
PINS = {'kernel_adjoint.csv': 'ee87b7bd0a107d3a8f5d067fb5972ea6',
        'kernel_superposition.json': '469f9828ef98299e12a556171567dd78',
        'maps_summary.json': '6a818d0eb399297732b03caf7d27e91c',
        'fields_G6c_left_direct.npz': 'b5352d51c2c695c8bf641eaf1c46e983',
        'fields_G6c_center_direct.npz': '23e3d937c5d84dbd343106092b72d8f1',
        'groups_summary.json': '63fe202ae235631c71ca12ec0f69070d',
        'specmap_summary.json': '8a45ba8a58b00342909cb3db4be3633f',
        'specdesign_summary.json': '35919556b4908e35b033edf2120e3cbb',
        'angular_summary.json': 'f9f91e52df2851b683103d48d290e766',
        'fields_summary.json': '0a06fc69deefb2a3984735d927354a45'}
# printed by run_p6_aws_angular.sh and run_p6_aws_fields.sh (AWS, 26 Nov 2026)
ANGULAR_RUNS, ANGULAR_WORST = 42, (0.026563, 0.005183)      # largest |R8/R32 - 1|, |k8/k32 - 1|
ANGULAR_VERDICT = '8 directions do NOT suffice; the sequence is not converged at 32 directions'
FIELDS_R = {'30_8': 0.106273, '100_8': 0.144291, '100_32': 0.144320}
G6C_PRODUCTION_SHA = '905112799474d1bbcaf38cc9a1fbd69fa09194b97973fc1742fd48e5dbb83898'
SPECDESIGN_BEST = {30.0: 0.18395, 100.0: 0.24576}             # printed by run_p6_aws_design.sh, 25 Nov
N_SCAN, N_VERIFY = 140, 16
CONV_PEAKS = {150: 0.41580, 300: 0.14845, 700: 0.05219}      # specmap_summary.json of the AWS run, 24 Nov
# bulk conductivity of the model at each T_m (W/mK; p6_tempmap materials, Othman's run of 12 Nov 2026);
# checked against materials_groups_summary.json at 150, 300 and 700 K (F7e)
KBULK = {150: 468.84, 200: 282.96, 250: 203.76, 300: 160.48, 350: 133.10, 400: 114.11, 450: 100.09,
         500: 89.28, 550: 80.65, 600: 73.60, 650: 67.72, 700: 62.73}
N_GROUP_RUNS, N_MAP_RUNS = 108, 284
MAPS_REF = {'left_direct': 0.121507, 'center_direct': 0.000365}
KERNEL_MIN = (-2.3288, 0.5)
DESIGN_REF = {30.0: 0.3065, 100.0: 0.2320}
REFERENCE_DESIGN = (0.35, 0.18)
T_REF, DELTA = 300.0, 20.0
SCHEMES_Q = ['q4', 'q8', 'q16']                 # conductivity-quantile groups
SCHEMES_LOG = ['log2', 'log4', 'log8', 'log16']  # equal bins in log10(MFP); log8 = converged

# ---------------------------------------------------------------------------------------------------
# style: validated reference palette (categorical order blue, orange, aqua, yellow, magenta, green,
# violet; sequential blue ramp; diverging blue <-> red with a grey midpoint); ink and hairlines
# ---------------------------------------------------------------------------------------------------
CAT = ['#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#e87ba4', '#008300', '#eda100']   # 4 groups: validated set
BLUE, ORANGE, AQUA, VIOLET = CAT[:4]
HOT, COLD = '#e34948', '#2a78d6'
BAND = '#cde2fb'
INK, INK2, INK3, HAIR = '#000000', '#3d3c39', '#7d7b75', '#d9d8d2'
SEQ = ['#86b6ef', '#6da7ec', '#5598e7', '#3987e5', '#2a78d6', '#256abf', '#1c5cab', '#184f95',
       '#104281', '#0d366b']
DIV = ['#0d366b', '#1c5cab', '#3987e5', '#86b6ef', '#cde2fb', '#f0efec', '#f9cfc9', '#ef9389',
       '#e34948', '#b42a2a', '#7a1a1a']
MM = 1 / 25.4
WIDTH = 160 * MM


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


# =====================================================================================================
# input helpers: a member is looked up by its file name inside a zip or below a folder
# =====================================================================================================
class Source:
    def __init__(self, path):
        self.path = os.path.expanduser(path)
        self.zip = zipfile.ZipFile(self.path) if os.path.isfile(self.path) and zipfile.is_zipfile(self.path) else None

    def names(self):
        if self.zip:
            return [n for n in self.zip.namelist() if not n.endswith('/')]
        out = []
        for root, _, files in os.walk(self.path):
            out += [os.path.join(root, f) for f in files]
        return out

    def find(self, pattern):
        """All members whose base name matches the regular expression (shortest paths first)."""
        rx = re.compile(pattern)
        return sorted([n for n in self.names() if rx.fullmatch(os.path.basename(n))], key=len)

    def read_path(self, member):
        """Read one member by its full name (as returned by names())."""
        if self.zip:
            return self.zip.read(member)
        with open(member, 'rb') as fh:
            return fh.read()

    def read(self, name):
        hits = self.find(re.escape(name))
        if not hits:
            raise FileNotFoundError(f'{name} not found in {self.path}')
        if self.zip:
            return self.zip.read(hits[0])
        with open(hits[0], 'rb') as fh:
            return fh.read()


def csv_rows(data):
    lines = [l for l in data.decode().splitlines() if l and not l.startswith('#')]
    return list(csv.DictReader(lines))


def number(x):
    x = str(x).strip()
    if x.startswith('np.float64(') and x.endswith(')'):
        x = x[11:-1]
    return float(x)



# =====================================================================================================
# plotting helpers and the ONE colour rule of the paper (version 6)
#   converged spectrum ............ blue, solid line, filled circles
#   four-group model .............. orange, dashed line, open squares   (orange means nothing else)
#   independent-channel estimate .. black, dotted line, no markers (closed forms: black dotted too)
#   reference design .............. black star;  verified designs: black open diamonds
#   tolerance bands (+/-1 %, <1 %) . light grey;  physical windows (cell sizes, Kn range, ranges) . light blue
#   second quantity in one panel .. line style (solid = conductivity, dashed = heat capacity)
# =====================================================================================================
TOL = '#ecebe6'
UNRES = '#dedcd5'
STY = {
    'conv': dict(color=BLUE, ls='-', marker='o', mfc=BLUE, mec='white', mew=0.5, ms=4.2, lw=1.3),
    'q4': dict(color=ORANGE, ls=(0, (4, 2)), marker='s', mfc='white', mec=ORANGE, mew=0.9, ms=3.8, lw=1.0),
    'ind': dict(color=INK, ls=':', lw=1.2),
}


def mpl():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8,
        'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7.5,
        'legend.frameon': False, 'legend.borderpad': 0.3, 'legend.handlelength': 2.2,
        'legend.labelspacing': 0.3, 'legend.handletextpad': 0.5, 'legend.borderaxespad': 0.5,
        'pdf.fonttype': 42, 'axes.linewidth': 0.6, 'axes.edgecolor': INK, 'axes.labelcolor': INK,
        'axes.spines.top': True, 'axes.spines.right': True, 'axes.labelpad': 2.5,
        'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
        'xtick.minor.visible': True, 'ytick.minor.visible': True, 'xtick.color': INK, 'ytick.color': INK,
        'xtick.major.size': 3.2, 'ytick.major.size': 3.2, 'xtick.minor.size': 1.8, 'ytick.minor.size': 1.8,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.45,
        'ytick.minor.width': 0.45, 'xtick.major.pad': 2.5, 'ytick.major.pad': 2.5,
        'lines.linewidth': 1.1, 'lines.markersize': 3.8, 'savefig.facecolor': 'white',
        'axes.titlesize': 9, 'axes.titleweight': 'bold'})
    return plt


def panel(ax, letter, text=None):
    """Bold panel letter above the top-left corner; an optional short name above the top-right corner."""
    ax.set_title(f'({letter})', loc='left', fontsize=9, fontweight='bold', color=INK, pad=3)
    if text:
        ax.text(1.0, 1.0, text, transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=INK2)


def hot_cold(a):
    """'hot' and 'cold' in the lower corners of a cell map: white with a thin dark outline, so that they
    read on dark and on light colours alike."""
    from matplotlib import patheffects as pe
    fx = [pe.withStroke(linewidth=1.4, foreground=INK)]
    a.text(0.03, 0.035, 'hot', color='white', fontsize=7.5, fontweight='bold', transform=a.transAxes, zorder=6,
           path_effects=fx)
    a.text(0.97, 0.035, 'cold', color='white', fontsize=7.5, fontweight='bold', ha='right', transform=a.transAxes,
           zorder=6, path_effects=fx)


def tag(ax, text, x=0.04, y=0.95, ha='left', color=None):
    """Short label inside a panel (no box)."""
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va='top', fontsize=8, color=color or INK)


def plain_log(ax, axis, ticks, labels=None):
    """Logarithmic axis with plain-number major labels (axes spanning about two decades)."""
    from matplotlib.ticker import FixedLocator, FixedFormatter, LogLocator, NullFormatter
    a = ax.xaxis if axis == 'x' else ax.yaxis
    a.set_major_locator(FixedLocator(ticks))
    a.set_major_formatter(FixedFormatter(labels or [f'{t:g}' for t in ticks]))
    a.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=40))
    a.set_minor_formatter(NullFormatter())


def save(fig, out, name):
    fig.savefig(os.path.join(out, name + '.pdf'), dpi=600)
    fig.savefig(os.path.join(out, name + '.png'), dpi=300)


def tm_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('p6seq', SEQ[::-1])        # cold = dark


def div_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('p6div', DIV)


def tm_colorbar(fig, ax, nrm, cmap, rect):
    from matplotlib.cm import ScalarMappable
    cax = ax.inset_axes(rect)
    cb = fig.colorbar(ScalarMappable(norm=nrm, cmap=cmap), cax=cax, orientation='horizontal')
    cb.set_ticks([150, 400, 700])
    cb.ax.tick_params(labelsize=7.5, length=2, pad=1, direction='in')
    cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.5)
    cax.set_title(r'$T_m$ (K)', fontsize=7.5, pad=2, fontweight='normal')
    return cb


# =====================================================================================================
# converged spectrum: loader, consistency checks (F7) and the tables quoted in the manuscript
# =====================================================================================================
def peak(Ls, Rs):
    """Maximum of R(L): parabola in ln L through the largest value and its two neighbours.
    Same rule as p6_tempmap.peak (used by p6_specmap); None if the largest value is at an end."""
    Ls, Rs = np.asarray(Ls, float), np.asarray(Rs, float)
    i = int(np.argmax(Rs))
    if i == 0 or i == len(Rs) - 1:
        return None
    x = np.log(Ls[i - 1:i + 2])
    c = np.polyfit(x, Rs[i - 1:i + 2], 2)
    if c[0] >= 0:
        return None
    xs = -c[1] / (2 * c[0])
    return float(np.exp(xs)), float(np.polyval(c, xs))


def opt(x):
    """CSV cell -> float or None ('None', '' and 'nan' are missing values)."""
    x = str(x).strip()
    if x in ('', 'None', 'nan'):
        return None
    return number(x)


class Converged:
    """Everything the figures need from p6_aws_results.zip (zip or unpacked folder)."""

    def __init__(self, src):
        self.src = src
        self.gsum_raw = src.read('groups_summary.json')
        self.ssum_raw = src.read('specmap_summary.json')
        self.gsum = json.loads(self.gsum_raw.decode())
        self.ssum = json.loads(self.ssum_raw.decode())
        self.mat = json.loads(src.read('materials_groups_summary.json').decode())
        self.spec = [r for r in csv_rows(src.read('spectral_map.csv'))]
        self.speaks = [r for r in csv_rows(src.read('spectral_peaks.csv'))]
        self.map = [r for r in csv_rows(src.read('specmap_map.csv'))]
        rx_map = re.compile(r'log8_tm(\d+)_(G\w+?)_L([0-9.]+)\.json')
        rx_grp = re.compile(r'(q\d+|log\d+)_tm(\d+)_(G\w+?)_L([0-9.]+)\.json')
        self.runs, self.gruns = {}, {}
        for n in src.names():
            base, folder = os.path.basename(n), os.path.basename(os.path.dirname(n))
            if folder == 'specmap' and rx_map.fullmatch(base):
                d = json.loads(src.read_path(n).decode())
                self.runs[(int(d['Tm']), float(d['L_nm']), d['level'])] = d
            elif folder == 'groups' and rx_grp.fullmatch(base):
                d = json.loads(src.read_path(n).decode())
                self.gruns[(d['scheme'], int(d['Tm']), float(d['L_nm']), d['level'])] = d
        self.tms = [int(t) for t in self.ssum['T_m']]
        self.kbulk = dict(KBULK)
        self.q4mat = {int(r['Tm']): r for r in self.mat if r['scheme'] == 'q4'}
        self.lam8 = {}                       # group spectrum of the converged model at each T_m (any run)
        for (tm, L, lev), d in sorted(self.runs.items()):
            self.lam8.setdefault(tm, dict(lam_nm=d['lam_nm'], kappa_share=d['kappa_share'], C_share=d['C_share']))

    # ---- F7 -------------------------------------------------------------------------------------
    def check(self, say):
        ok = True
        nconv_g = sum(1 for d in self.gruns.values() if d.get('converged'))
        nconv_m = sum(1 for d in self.runs.values() if d.get('converged'))
        a = (len(self.gruns) == N_GROUP_RUNS and nconv_g == N_GROUP_RUNS and len(self.runs) == N_MAP_RUNS
             and nconv_m == N_MAP_RUNS)
        say(f'    F7a  group runs {len(self.gruns)} ({nconv_g} converged), map runs {len(self.runs)} '
            f'({nconv_m} converged)  {"PASS" if a else "FAIL"}')
        rows = self.gsum['rows']
        nb = max(max(abs(r['R']['log16'] / r['R']['log8'] - 1), abs(r['k']['log16'] / r['k']['log8'] - 1))
                 for r in rows)
        b = self.gsum.get('converged_scheme') == 'log8' and len(rows) == 9 and nb <= 0.01
        say(f'    F7b  converged scheme {self.gsum.get("converged_scheme")}, nine points, largest log16/log8 '
            f'difference {100 * nb:.2f} %  {"PASS" if b else "FAIL"}')
        pk = {int(k): v for k, v in self.ssum['peaks'].items()}
        dev = max(abs(pk[t]['R_max'] - v) for t, v in CONV_PEAKS.items())
        c = (self.ssum.get('scheme') == 'log8' and not self.ssum.get('not_converged') and len(pk) == 12
             and dev < 5e-5)
        say(f'    F7c  scheme {self.ssum.get("scheme")}, not converged {len(self.ssum.get("not_converged", []))}, '
            f'{len(pk)} maxima, R_max at 150/300/700 K vs run printout {dev:.1e}  {"PASS" if c else "FAIL"}')
        worst = 0.0
        for t in self.tms:
            L, R = self.row(t)
            p = peak(L, R)
            if p is None:
                worst = 1.0
                continue
            worst = max(worst, abs(p[0] - pk[t]['L_star']) / pk[t]['L_star'], abs(p[1] - pk[t]['R_max']))
        d = worst < 1e-9
        say(f'    F7d  maxima reproduced from specmap_map.csv: largest difference {worst:.1e}  '
            f'{"PASS" if d else "FAIL"}')
        mk = {int(r['Tm']): float(r['kappa_bulk']) for r in self.mat if r['scheme'] == 'log8'}
        dk = max(abs(mk[t] - KBULK[t]) for t in (150, 300, 700))
        ng = sorted({len(d['lam_nm']) for d in self.runs.values()})
        e = dk < 0.01 and ng[0] >= 36 and ng[-1] <= 39 and sorted(self.lam8) == self.tms
        say(f'    F7e  bulk conductivity vs materials summary {dk:.3f} W/mK; groups per map run {ng[0]}-{ng[-1]}  '
            f'{"PASS" if e else "FAIL"}')
        return a and b and c and d and e and ok

    # ---- data access ------------------------------------------------------------------------------
    def row(self, tm, key='R_inf'):
        rr = sorted([r for r in self.map if int(r['T_m_K']) == tm and opt(r[key]) is not None],
                    key=lambda r: float(r['L_nm']))
        return np.array([float(r['L_nm']) for r in rr]), np.array([opt(r[key]) for r in rr])

    def maprow(self, tm, L):
        return next(r for r in self.map if int(r['T_m_K']) == tm and abs(float(r['L_nm']) - L) < 1e-9)

    def finest(self, tm, L):
        """Finest mesh level used in the h -> 0 value at (T_m, L) and its run."""
        n = int(self.maprow(tm, L)['levels'])
        lev = 'G7c' if n >= 3 else 'G6c'
        return lev, self.runs[(tm, float(L), lev)]

    def independent(self, tm, L, scheme='modes'):
        r = [x for x in self.spec if int(x['Tm']) == tm and x['scheme'] == scheme
             and abs(float(x['L_nm']) - L) < 1e-9]
        return float(r[0]['R_ind']) if r else None

    def ind_peak(self, tm, scheme='modes'):
        r = next(x for x in self.speaks if int(x['Tm']) == tm and x['scheme'] == scheme)
        return float(r['L_star_nm']), float(r['R_max'])

    def q4_peak(self, tm):
        p = self.ssum['peaks_q4'].get(str(tm))
        return (p['L_star'], p['R_max']) if p else None

    def groups_count(self, scheme, tm):
        r = next(x for x in self.mat if x['scheme'] == scheme and int(x['Tm']) == tm)
        return int(r['groups'])

    # ---- tables quoted in the manuscript ----------------------------------------------------------
    def table_groups(self):
        out = []
        for r in self.gsum['rows']:
            tm, L = int(r['Tm']), float(r['L_nm'])
            d = dict(Tm=tm, L_nm=L, R_conv=r['R_conv'], k_conv=r['k_conv'], c_R=r['c_R'], c_k=r['c_k'])
            for s in SCHEMES_Q + SCHEMES_LOG:
                d[f'R_{s}'] = r['R'][s]
                d[f'k_{s}'] = r['k'][s]
                d[f'errR_{s}'] = 100 * (r['R'][s] / r['R_conv'] - 1)
                d[f'errk_{s}'] = 100 * (r['k'][s] / r['k_conv'] - 1)
                d[f'N_{s}'] = self.groups_count(s, tm)
            out.append(d)
        return out

    def table_size(self, tm=300):
        out = []
        for L, R in zip(*self.row(tm)):
            m = self.maprow(tm, L)
            lev, run = self.finest(tm, L)
            ind = self.independent(tm, L)
            kq4 = opt(m['k_q4_2level'])
            out.append(dict(L_nm=L, R_inf=R, R_err=opt(m['R_err']), levels=int(m['levels']), finest=lev,
                            MFP_pct=100 * run['R_lambda_only'] / run['R_2nd'],
                            C_pct=100 * run['R_C_only'] / run['R_2nd'],
                            newton_vs_2nd_pct=100 * (run['R_2nd'] / run['R'] - 1),
                            S=opt(m['k_inf']) / self.kbulk[tm],
                            S_q4=(kq4 / self.kbulk[tm]) if kq4 else None,
                            R_q4=opt(m['R_q4_2level']), R_ind=ind,
                            ind_over_coupled=(ind / R) if ind else None,
                            unresolved_pct=100 * run['unresolved_kappa_share']))
        return out

    def table_temperature(self):
        out = []
        for tm in self.tms:
            p = self.ssum['peaks'][str(tm)]
            q = self.q4_peak(tm)
            ind = self.ind_peak(tm)
            sc = self.ssum['scales'][str(tm)]
            ch = self.ssum['channels'][str(tm)]
            L, R = self.row(tm)
            r100 = float(R[list(L).index(100.0)]) if 100.0 in list(L) else None
            # Newton vs second order on the finest level at the three points around the maximum
            nv = [100 * abs(d['R_2nd'] / d['R'] - 1) for (t, LL, lev), d in self.runs.items()
                  if t == tm and lev == 'G7c']
            out.append(dict(Tm=tm, kappa_bulk=self.kbulk[tm], Lambda_50=sc['Lambda_50'], Lambda_25=sc['Lambda_25'],
                            L_star=p['L_star'], R_max=p['R_max'], per_K=p['R_max'] / DELTA, R_100=r100,
                            L_star_q4=q[0] if q else None, R_max_q4=q[1] if q else None,
                            L_star_ind=ind[0], R_max_ind=ind[1], MFP_pct_peak=100 * ch['MFP'],
                            C_pct_peak=100 * ch['C'], channel_L=ch['L'], newton_vs_2nd_max_pct=max(nv) if nv else None,
                            Lambda_1_q4=sc['Lambda_1'], alpha_1_q4=sc['alpha_1'], alpha_bar=sc['alpha_bar']))
        return out


def write_csv(path, rows):
    keys = []                                        # union of the keys, in order of appearance
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ('' if v is None else (f'{v:.6g}' if isinstance(v, float) else v)) for k, v in r.items()})


# =====================================================================================================
# converged design scan and maps (p6_specdesign): loader, checks (F8) and tables
# =====================================================================================================
class SpecDesign:
    """Everything the figures need from p6_specdesign_results.zip (zip or unpacked folder)."""

    def __init__(self, src):
        self.src = src
        self.sum = json.loads(src.read('specdesign_summary.json').decode())
        rx_scan = re.compile(r'(conv|q4)_L([0-9.]+)_x([0-9.]+)_r([0-9.]+)\.json')
        self.scan, self.vruns, self.maps, self.fields = [], {}, {}, {}
        for n in src.names():
            base, folder = os.path.basename(n), os.path.basename(os.path.dirname(n))
            if folder == 'scan' and rx_scan.fullmatch(base):
                self.scan.append(json.loads(src.read_path(n).decode()))
            elif folder == 'verify' and rx_scan.fullmatch(base):
                d = json.loads(src.read_path(n).decode())
                self.vruns[(d['model'], float(d['L_nm']), round(d['x_p'], 2), round(d['r'], 2))] = d
            elif folder == 'maps' and base.endswith('.json'):
                self.maps[base[:-5]] = json.loads(src.read_path(n).decode())
            elif folder == 'maps' and base.startswith('fields_') and base.endswith('.npz'):
                self.fields[base[7:-4]] = np.load(io.BytesIO(src.read_path(n)))

    def verify(self, model, L):
        """Verified designs (two-point h -> 0 from G6c and G7c) of one model at one size."""
        out = []
        for k, v in self.sum['verify'].items():
            m = re.fullmatch(r'(conv|q4)_L([0-9.]+)_x([0-9.]+)_r([0-9.]+)', k)
            if m and m.group(1) == model and abs(float(m.group(2)) - L) < 1e-9:
                out.append(dict(model=model, L_nm=L, x_p=float(m.group(3)), r=float(m.group(4)), **v))
        return sorted(out, key=lambda d: d['x_p'])

    def check(self, say, conv=None):
        nconv = sum(1 for d in self.scan if d.get('converged')) + sum(1 for d in self.vruns.values() if d.get('converged'))
        a = (len(self.scan) == N_SCAN and len(self.vruns) == N_VERIFY and nconv == N_SCAN + N_VERIFY
             and len(self.maps) == 4 and len(self.fields) == 4)
        say(f'    F8a  scan {len(self.scan)}, G7c {len(self.vruns)} ({nconv} converged in all), maps {len(self.maps)}, '
            f'fields {len(self.fields)}  {"PASS" if a else "FAIL"}')
        sc = self.sum['scan']
        b = all(sc[f'{m}_L{L}']['S1'] for m in ('conv', 'q4') for L in (30, 100))
        ms = self.sum['maps']                               # the rule flags are in the summary
        b = b and len(ms) == 4 and all(v['M1'] and v['M2'] for v in ms.values())
        b = b and all(v.get('M3') for k, v in ms.items() if '_x0.50_' in k)
        say(f'    F8b  S1 for the four scans, M1/M2 for the four maps, M3 for the centred maps  {"PASS" if b else "FAIL"}')
        dev = max(abs(max(d['R_inf'] for d in self.verify('conv', L)) - v) for L, v in SPECDESIGN_BEST.items())
        c = dev < 5e-5
        say(f'    F8c  best converged verified designs vs run printout {dev:.1e}  {"PASS" if c else "FAIL"}')
        dq = max(abs(max(d['R_inf'] for d in self.verify('q4', L)) - v) for L, v in DESIGN_REF.items())
        d = dq < 5e-4
        say(f'    F8d  four-group verified maxima vs Stage 3 (Colab, 11 Nov) {dq:.1e}  {"PASS" if d else "FAIL"}')
        e = True
        if conv is not None:
            run = conv.runs.get((300, 100.0, 'G6c'))
            de = abs(run['R_2nd'] - self.maps['conv_x0.35_r0.18']['R']) if run else 1.0
            e = de < 1e-9
            say(f'    F8e  converged map = p6_specmap second-order value at (300 K, 100 nm, G6c): {de:.1e}  '
                f'{"PASS" if e else "FAIL"}')
        return a and b and c and d and e

    def table_design(self):
        out = []
        for model in ('conv', 'q4'):
            for L in (30.0, 100.0):
                for v in self.verify(model, L):
                    out.append(dict(model=model, L_nm=L, x_p=v['x_p'], r=v['r'], R_G6c=v['R_G6c'], R_G7c=v['R_G7c'],
                                    R_inf=v['R_inf'], MFP_pct=100 * v['MFP_share'], C_pct=100 * v['C_share'],
                                    reference=abs(v['x_p'] - REFERENCE_DESIGN[0]) < 1e-9
                                    and abs(v['r'] - REFERENCE_DESIGN[1]) < 1e-9))
        return out

    def table_maps(self):
        out = []
        for k, m in sorted(self.maps.items()):
            d = dict(map=k, R=m['R'], MFP_pct=100 * m['R_MFP'] / m['R'], C_pct=100 * m['R_C'] / m['R'],
                     contact_pct=100 * m['contact_part'] / m['R'], hot_half=m['hot_half'], cold_half=m['cold_half'],
                     k_linear=m['k_linear'])
            for b in m.get('bands', []):
                d[f'MFPshare_{b["band"]}'] = 100 * b['R'] / m['R_MFP']
                d[f'kappa_{b["band"]}'] = 100 * b['kappa_share']
            out.append(d)
        return out


# =====================================================================================================
# angular check (p6_angular, AWS 26 Nov 2026) and fields (p6_fields, AWS 26 Nov 2026)
# =====================================================================================================
def h0_two(points):
    """Two-level first-order value h -> 0 (rule E with two levels, as p6_tempmap.h_to_zero)."""
    (h2, y2), (h1, y1) = sorted(points)
    return (h1 * y2 - h2 * y1) / (h1 - h2)


def nodal(F, v):
    """Any cell array averaged to the nodes (area-weighted), for smooth maps."""
    tri, nodes, area = F['triangles'], F['nodes'], F['area']
    acc = np.zeros(len(nodes))
    w = np.zeros(len(nodes))
    for k in range(3):
        np.add.at(acc, tri[:, k], v * area)
        np.add.at(w, tri[:, k], area)
    return acc / np.maximum(w, 1e-300)


def mesh_sha(nodes, tri):
    return hashlib.sha256(np.ascontiguousarray(nodes).tobytes() + np.ascontiguousarray(tri).tobytes()).hexdigest()


class Angular:
    """Everything the figures need from p6_angular_results.zip (zip or unpacked folder)."""
    LEVELS = ('G5c', 'G6c')

    def __init__(self, src):
        self.src = src
        self.sum = json.loads(src.read('angular_summary.json').decode())
        rx = re.compile(r'(ref|centred)_tm(\d+)_(G\dc)_L([0-9.]+)_nd(\d+)\.json')
        self.runs, self.npz = {}, {}
        for n in src.names():
            base = os.path.basename(n)
            if rx.fullmatch(base):
                d = json.loads(src.read_path(n).decode())
                self.runs[(d['design'], int(d['Tm']), float(d['L_nm']), d['level'], int(d['nd']))] = d
            elif base.endswith('.npz') and rx.fullmatch(base[:-4] + '.json'):
                self.npz[base[:-4]] = n

    def fields(self, design, tm, L, lev, nd):
        return dict(np.load(io.BytesIO(self.src.read_path(self.npz[f'{design}_tm{tm}_{lev}_L{L:g}_nd{nd}']))))

    def h0(self, tm, L, nd, key):
        return h0_two([(self.runs[('ref', tm, L, lev, nd)]['h'], self.runs[('ref', tm, L, lev, nd)][key])
                       for lev in self.LEVELS])

    def check(self, say, conv=None):
        S, nd = self.sum, self.sum['ND']
        a = (len(self.runs) == ANGULAR_RUNS and all(d['converged'] for d in self.runs.values()) and not S['missing']
             and S['A0']['passed'] and S['A3']['passed'] and S['A4']['passed'])
        say(f'    F9a  {len(self.runs)} runs, all converged; rules A0 (reproduction), A3 (symmetry), A4 passed  '
            f'{"PASS" if a else "FAIL"}')
        b = (abs(nd['worst_dR'] - ANGULAR_WORST[0]) < 5e-6 and abs(nd['worst_dk'] - ANGULAR_WORST[1]) < 5e-6
             and nd['verdict'] == ANGULAR_VERDICT)
        say(f'    F9b  largest |R8/R32 - 1| = {100 * nd["worst_dR"]:.2f} %, |k8/k32 - 1| = {100 * nd["worst_dk"]:.2f} %, '
            f'verdict as printed by the run  {"PASS" if b else "FAIL"}')
        dev = 0.0
        for r in nd['rows']:
            dev = max(dev, abs(self.h0(r['Tm'], r['L_nm'], r['nd'], 'R') - r['R']),
                      abs(self.h0(r['Tm'], r['L_nm'], r['nd'], 'k_linear') / r['k'] - 1))
        c = dev < 1e-9
        say(f'    F9c  two-level h -> 0 values recomputed from the run files: largest difference {dev:.1e}  '
            f'{"PASS" if c else "FAIL"}')
        d = True
        if conv is not None:
            dd, n = 0.0, 0
            for (des, tm, L, lev, ndv), q in self.runs.items():
                if des == 'ref' and ndv == 8:
                    rr = conv.runs.get((tm, L, lev))
                    if rr is None:
                        d = False
                        continue
                    dd = max(dd, abs(q['R'] - rr['R']), abs(q['R_2nd'] - rr['R_2nd']), abs(q['k_linear'] / rr['k_linear'] - 1))
                    n += 1
            d = d and n == 14 and dd < 1e-12
            say(f'    F9d  the {n} runs with 8 directions = the converged-map runs (p6_specmap): {dd:.1e}  '
                f'{"PASS" if d else "FAIL"}')
        return a and b and c and d

    def table(self):
        out = []
        for r in self.sum['ND']['rows']:
            out.append(dict(Tm=r['Tm'], L_nm=r['L_nm'], directions=r['nd'], R_h0=r['R'], k_h0=r['k'], R_MFP=r['R_MFP'],
                            R_C=r['R_C'], dR_vs_32_pct=100 * r['dR_vs_32'], dk_vs_32_pct=100 * r['dk_vs_32'],
                            dR_vs_32_G5c_pct=100 * r['dR_vs_32_G5c'], dR_vs_32_G6c_pct=100 * r['dR_vs_32_G6c']))
        return out


class FieldsRes:
    """Everything the figures need from p6_fields_results.zip (zip or unpacked folder)."""
    CASES = ('30_8', '100_8', '100_32')

    def __init__(self, src):
        self.src = src
        self.sum = json.loads(src.read('fields_summary.json').decode())
        self.case, self.F = {}, {}
        for n in src.names():
            m = re.fullmatch(r'fields_(\d+_\d+)\.(json|npz)', os.path.basename(n))
            if m and m.group(1) in self.CASES:
                if m.group(2) == 'json':
                    self.case[m.group(1)] = json.loads(src.read_path(n).decode())
                else:
                    self.F[m.group(1)] = dict(np.load(io.BytesIO(src.read_path(n))))

    def mesh(self):
        F = self.F['100_8']
        return F['nodes'], F['triangles'], F['area'], F['centers']

    def check(self, say, ang=None):
        a = len(self.case) == 3 and len(self.F) == 3 and bool(self.sum.get('all_rules_passed'))
        say(f'    F10a three cases, rules F1 (reproduction) and F2 (energy) passed in the run  {"PASS" if a else "FAIL"}')
        dev = max(abs(self.case[c]['R'] - v) for c, v in FIELDS_R.items())
        b = dev < 5e-7 and all(q['converged'] for q in self.case.values())
        say(f'    F10b R of the three cases vs the run printout {dev:.1e}  {"PASS" if b else "FAIL"}')
        nodes, tri = self.F['100_8']['nodes'], self.F['100_8']['triangles']
        c = mesh_sha(nodes, tri) == G6C_PRODUCTION_SHA and all(np.array_equal(self.F[k]['triangles'], tri) for k in self.CASES)
        say(f'    F10c the three cases use the production G6c mesh ({len(tri)} triangles)  {"PASS" if c else "FAIL"}')
        d = True
        if ang is not None:
            dd = 0.0
            for k, q in self.case.items():
                r = ang.runs[('ref', 300, q['L_nm'], 'G6c', q['nd'])]
                dd = max(dd, abs(q['kF'] / r['kF'] - 1), abs(q['kR'] / r['kR'] - 1))
            d = dd < 1e-12
            say(f'    F10d forward and reverse conductances = the angular runs (same states): {dd:.1e}  {"PASS" if d else "FAIL"}')
        return a and b and c and d

    def profiles(self, case, bins=40):
        """Temperatures averaged over y in bins of x (area-weighted): x, T, {band: T_band}."""
        F = self.F[case]
        xc, a = F['centers'][:, 0], F['area']
        edges = np.linspace(0.0, 1.0, bins + 1)
        idx = np.clip(np.digitize(xc, edges) - 1, 0, bins - 1)
        wsum = np.bincount(idx, a, bins)
        avg = lambda v: np.bincount(idx, v * a, bins) / wsum
        names = [str(x) for x in F['band_names']]
        return 0.5 * (edges[1:] + edges[:-1]), avg(F['T_F']), {n: avg(F['Tb_F'][:, j]) for j, n in enumerate(names)}

    def table(self):
        out = []
        for k in self.CASES:
            q = self.case[k]
            for bias, TH, TC, first, last in (('forward', 310.0, 290.0, 'T_first_column', 'T_last_column'),
                                              ('reverse', 290.0, 310.0, 'T_first_column', 'T_last_column')):
                s = q[bias]
                out.append(dict(case=k, L_nm=q['L_nm'], directions=q['nd'], bias=bias, k=s['k'], k_cells=s['k_cells'],
                                k_cells_minus_k_pct=100 * (s['k_cells'] / s['k'] - 1), R=q['R'], T_min=s['T_min'],
                                T_max=s['T_max'], T_first_column=s[first], T_last_column=s[last],
                                jump_left=abs(TH - s[first]), jump_right=abs(s[last] - TC)))
        return out


# =====================================================================================================
# node averaging for the maps
# =====================================================================================================
def node_values(F, key):
    """Cell densities averaged to the nodes (area-weighted), for the zero contours."""
    tri, nodes = F['triangles'], F['nodes']
    d = F[key] / F['area']
    acc = np.zeros(len(nodes))
    w = np.zeros(len(nodes))
    for k in range(3):
        np.add.at(acc, tri[:, k], d * F['area'])
        np.add.at(w, tri[:, k], F['area'])
    return acc / np.maximum(w, 1e-300)



# =====================================================================================================
# Fig_model
# =====================================================================================================
FIG1_TM = (150, 300, 500, 700)          # temperatures drawn in Fig. 1b (all twelve are in Table 4)


def fig_model(conv, out, mesh=None):
    """(a) cell, (b) cumulative conductivity; with mesh (nodes, triangles, area, centers of the production
    G6c mesh, from --fields): (c) the mesh and (d) a zoom on the pore wall."""
    plt = mpl()
    from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
    from matplotlib.colors import Normalize
    if mesh is None:                       # version 7 layout
        fig, ax = plt.subplots(1, 2, figsize=(WIDTH, 60 * MM), layout='constrained',
                               gridspec_kw=dict(width_ratios=[0.85, 1.3]))
        a, b = ax
    else:
        fig = plt.figure(figsize=(WIDTH, 124 * MM), layout='constrained')
        top, bottom = fig.subfigures(2, 1, height_ratios=[60, 64])
        a, b = top.subplots(1, 2, gridspec_kw=dict(width_ratios=[0.85, 1.3]))
        mc, md = bottom.subplots(1, 2)
    a.set_aspect('equal')
    a.set_xlim(-0.22, 1.22)
    a.set_ylim(-0.26, 1.16)
    a.axis('off')
    a.add_patch(Rectangle((0, 0), 1, 1, facecolor='#f4f4f2', edgecolor='none'))
    for y in (0.0, 1.0):
        a.plot([0, 1], [y, y], color=INK2, lw=0.7, ls=(0, (4, 2.5)))
    for x0, c in ((-0.05, HOT), (1.0, COLD)):
        a.add_patch(Rectangle((x0, 0), 0.05, 1, facecolor=c, edgecolor='none'))
    xp, r = REFERENCE_DESIGN
    a.add_patch(Circle((xp, 0.5), r, facecolor='white', edgecolor=INK, lw=0.9))
    a.text(-0.09, 0.5, r'$T_L$', ha='right', va='center', color=HOT, fontsize=10)
    a.text(1.09, 0.5, r'$T_R$', ha='left', va='center', color=COLD, fontsize=10)
    a.text(0.5, 1.03, 'periodic', ha='center', va='bottom', fontsize=7.5, style='italic', color=INK2)
    a.text(0.5, -0.03, 'periodic', ha='center', va='top', fontsize=7.5, style='italic', color=INK2)
    arw = dict(arrowstyle='<|-|>', mutation_scale=5, lw=0.6, color=INK, shrinkA=0, shrinkB=0)
    a.add_patch(FancyArrowPatch((0, 0.14), (xp, 0.14), **arw))
    a.text(xp / 2, 0.165, r'$x_p$', ha='center', va='bottom', fontsize=9)
    a.plot([xp, xp], [0.11, 0.5 - r], color=INK3, lw=0.5, ls=':')
    a.plot([xp], [0.5], '.', color=INK, ms=2)
    a.add_patch(FancyArrowPatch((xp, 0.5), (xp - r * math.cos(0.8), 0.5 + r * math.sin(0.8)),
                                arrowstyle='-|>', mutation_scale=5, lw=0.6, color=INK, shrinkA=0, shrinkB=0))
    a.text(xp - 0.50 * r, 0.5 + 0.18 * r, r'$r$', fontsize=9, ha='right')
    a.annotate('diffuse wall', xy=(xp + r * 0.71, 0.5 - r * 0.71), xytext=(0.47, 0.22), fontsize=7.5,
               color=INK2, arrowprops=dict(arrowstyle='-', lw=0.5, color=INK3))
    a.add_patch(FancyArrowPatch((0, -0.16), (1, -0.16), **arw))
    a.text(0.5, -0.18, r'$L$', ha='center', va='top', fontsize=9)
    a.add_patch(FancyArrowPatch((0.62, 0.80), (0.88, 0.80), arrowstyle='-|>', mutation_scale=7, lw=0.9,
                                color=INK, shrinkA=0, shrinkB=0))
    a.text(0.75, 0.83, 'forward', ha='center', va='bottom', fontsize=7.5)
    panel(a, 'a')
    cmap = tm_cmap()
    nrm = Normalize(min(conv.tms), max(conv.tms))
    b.axvspan(5, 700, color=BAND, lw=0, zorder=0)
    b.text(math.sqrt(5 * 700), 97, 'cell sizes studied\n' + r'$L$ = 5–700 nm', ha='center', va='top', fontsize=7.5,
           color=INK2, linespacing=1.15)        # the band compares the cell sizes with the phonon mean free paths
    b.axhline(50, color=INK3, lw=0.5, ls=(0, (4, 2)), zorder=1)
    med = {}
    for tm in conv.tms:
        m = conv.lam8[tm]
        lam = np.array(m['lam_nm'])
        ks = np.array(m['kappa_share'])
        o = np.argsort(lam)
        cum = np.cumsum(ks[o]) / ks.sum()
        med[tm] = float(np.interp(0.5, cum, lam[o]))
        if tm in FIG1_TM:
            c = cmap(nrm(tm))
            b.semilogx(lam[o], 100 * cum, '-', color=c, lw=1.3, zorder=3, label=f'{tm} K')
            b.plot([med[tm]], [50], 'o', color=c, mec='white', mew=0.5, ms=4.4, zorder=4)
    b.legend(loc='lower right', title=r'$T_m$', title_fontsize=7.5, handlelength=1.6, borderaxespad=0.4)
    b.set_xlim(1, 1e5)
    b.set_ylim(0, 100)
    b.set_xlabel(r'Group mean free path $\Lambda_g$ (nm)')
    b.set_ylabel(r'Cumulative share of $\kappa_{\mathrm{bulk}}$ (%)')
    panel(b, 'b')
    minfo = None
    if mesh is not None:
        nodes, tri, area, centers = mesh
        xp, r = REFERENCE_DESIGN
        hh = np.sqrt(2.0 * area)                           # size of a right isosceles triangle of that area
        dw = np.abs(np.hypot(centers[:, 0] - xp, centers[:, 1] - 0.5) - r)
        minfo = dict(triangles=int(len(tri)), h_wall=float(np.median(hh[dw < 0.01])),
                     h_far=float(np.median(hh[dw > 0.1])))
        Z = (0.42, 0.56, 0.16)                             # zoom window: x0, y0, side (units of L)
        for axm, lw in ((mc, 0.10), (md, 0.35)):
            axm.triplot(nodes[:, 0], nodes[:, 1], tri, color=INK, lw=lw, rasterized=True)
            axm.set_aspect('equal')
            axm.minorticks_off()
        mc.set_xlim(0, 1)
        mc.set_ylim(0, 1)
        mc.set_xticks([0, 0.5, 1], ['0', '0.5', '1'])
        mc.set_yticks([0, 0.5, 1], ['0', '0.5', '1'])
        mc.set_xlabel(r'$x/L$', labelpad=1)
        mc.set_ylabel(r'$y/L$', labelpad=1)
        mc.add_patch(Rectangle((Z[0], Z[1]), Z[2], Z[2], fill=False, edgecolor=BLUE, lw=1.1, zorder=5))
        md.set_xlim(Z[0], Z[0] + Z[2])
        md.set_ylim(Z[1], Z[1] + Z[2])
        md.set_xticks([0.45, 0.5, 0.55], ['0.45', '0.5', '0.55'])
        md.set_yticks([0.6, 0.65, 0.7], ['0.6', '0.65', '0.7'])
        md.set_xlabel(r'$x/L$', labelpad=1)
        for sp in md.spines.values():
            sp.set_edgecolor(BLUE)
            sp.set_linewidth(1.1)
        md.text(0.445, 0.575, 'pore', fontsize=8, color=INK2, ha='center', va='center')
        panel(mc, 'c', f'mesh G6c, {len(tri)} triangles')
        panel(md, 'd', 'at the pore wall')
    save(fig, out, 'Fig_model')
    plt.close(fig)
    return dict(groups={tm: len(conv.lam8[tm]['lam_nm']) for tm in conv.tms}, median_step=med, mesh=minfo)


# =====================================================================================================
# Fig_groups (Section 4.3)
# =====================================================================================================
def fig_groups(conv, tab, out):
    plt = mpl()
    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(1, 3, figsize=(WIDTH, 58 * MM), layout='constrained')
    series = [(SCHEMES_Q, 'q4'), ([s for s in SCHEMES_LOG if s != 'log8'], 'conv')]
    worst = {}
    for k, (key, ylab) in enumerate((('errR', r'Error in $\mathcal{R}$ (%)'),
                                     ('errk', r'Error in $\kappa_{\mathrm{eff}}$ (%)'))):
        a = ax[k]
        a.axhspan(1e-3, 1.0, color=TOL, lw=0, zorder=0)
        for schemes, st in series:
            s0 = STY[st]
            xs, ys = [], []
            for s in schemes:
                pts = [(t[f'N_{s}'], abs(t[f'{key}_{s}'])) for t in tab]
                a.plot([p[0] for p in pts], [p[1] for p in pts], ls='none', marker=s0['marker'], mfc='none',
                       mec=s0['color'], mew=0.5, ms=3.0, alpha=0.6, zorder=2)
                xs.append(float(np.mean([p[0] for p in pts])))
                ys.append(max(p[1] for p in pts))
                worst[(key, s)] = ys[-1]
            a.plot(xs, ys, color=s0['color'], ls='-', marker=s0['marker'],
                   mfc=s0['color'] if st == 'conv' else 'white', mec=s0['color'] if st == 'q4' else 'white',
                   mew=0.9 if st == 'q4' else 0.5, ms=4.6, lw=1.3, zorder=3)
        a.text(3.4, 0.82, '1 %', fontsize=7.5, color=INK2, va='top')
        a.set_xscale('log')
        a.set_yscale('log')
        a.set_xlim(3, 100)
        a.set_ylim(0.05, 2500)                 # room above the data for the legend of (b)
        plain_log(a, 'x', [4, 8, 16, 32, 64])
        plain_log(a, 'y', [0.1, 1, 10, 100])
        a.set_xlabel(r'Number of groups $N$')
        a.set_ylabel(ylab)
        panel(a, 'ab'[k])
    h = [Line2D([], [], color=ORANGE, marker='s', mfc='white', mec=ORANGE, mew=0.9, ms=4.6, lw=1.3),
         Line2D([], [], color=BLUE, marker='o', mec='white', mew=0.5, ms=4.6, lw=1.3),
         Line2D([], [], color=INK3, marker='o', mfc='none', mec=INK3, mew=0.5, ms=3.0, ls='none')]
    ax[1].legend(h, ['quantile groups', 'log-MFP bins', 'single test points'], loc='upper right')
    # (c) cumulative heat capacity (dashed) and conductivity (solid), converged (blue) vs four groups (orange)
    c = ax[2]
    m8, m4 = conv.lam8[300], conv.q4mat[300]
    lam = np.array(m8['lam_nm'])
    o = np.argsort(lam)
    for share, ls in (('kappa_share', '-'), ('C_share', (0, (4, 2)))):
        v = np.array(m8[share])[o]
        c.semilogx(lam[o], 100 * np.cumsum(v) / v.sum(), ls=ls, color=BLUE, lw=1.3)
    l4 = np.array(m4['lam_nm'])
    xmin, xmax = 0.3, 3e5
    for share, ls in (('kappa_share', '-'), ('C_share', (0, (4, 2)))):
        v = np.array(m4[share])
        cum = 100 * np.cumsum(v) / v.sum()
        c.step(np.r_[xmin, l4, xmax], np.r_[0.0, cum, 100.0], where='post', ls=ls, color=ORANGE, lw=1.1)
    c.text(l4[0] * 0.75, 100 * m4['C_share'][0], f'{100 * m4["C_share"][0]:.0f} %', fontsize=7.5, color=ORANGE,
           ha='right', va='center')          # heat capacity of four-group group 1 (named in the caption)
    c.set_xlim(xmin, xmax)
    c.set_ylim(0, 103)
    c.set_xlabel(r'Group mean free path $\Lambda_g$ (nm)')
    c.set_ylabel('Cumulative share (%)')
    hc = [Line2D([], [], color=BLUE, lw=1.3), Line2D([], [], color=BLUE, lw=1.3, ls=(0, (4, 2))),
          Line2D([], [], color=ORANGE, lw=1.1), Line2D([], [], color=ORANGE, lw=1.1, ls=(0, (4, 2)))]
    c.legend(hc, [r'$\kappa$, converged', r'$C$, converged', r'$\kappa$, four groups', r'$C$, four groups'],
             loc='lower right', bbox_to_anchor=(1.02, 0.0), handlelength=1.6, borderaxespad=0.3)
    tag(c, r'$T_m=300$ K', x=0.05, y=0.96)
    panel(c, 'c')
    save(fig, out, 'Fig_groups')
    plt.close(fig)
    return worst


# =====================================================================================================
# Fig_sizemap (converged, 300 K)
# =====================================================================================================
L_TICKS = [5, 10, 20, 50, 100, 200]


def fig_size(conv, tsize, out):
    plt = mpl()
    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(1, 3, figsize=(WIDTH, 57 * MM), layout='constrained')
    a = ax[0]
    for lev in ('G5c', 'G6c'):
        pts = sorted((L, d['R']) for (t, L, lv), d in conv.runs.items() if t == 300 and lv == lev)
        a.plot([p[0] for p in pts], [p[1] for p in pts], '-', color='#b5b3ad', lw=0.8, zorder=1)
    L = np.array([t['L_nm'] for t in tsize])
    R = np.array([t['R_inf'] for t in tsize])
    E = np.array([t['R_err'] or 0 for t in tsize])
    q4 = [(t['L_nm'], t['R_q4']) for t in tsize if t['R_q4'] is not None]
    ind = [(t['L_nm'], t['R_ind']) for t in tsize if t['R_ind'] is not None]
    a.plot([p[0] for p in q4], [p[1] for p in q4], **STY['q4'], zorder=3)
    a.plot([p[0] for p in ind], [p[1] for p in ind], **STY['ind'], zorder=3)
    s0 = dict(STY['conv'])
    a.errorbar(L, R, yerr=E, fmt='-o', color=s0['color'], mfc=s0['mfc'], mec=s0['mec'], mew=s0['mew'],
               ms=s0['ms'], lw=s0['lw'], capsize=1.5, elinewidth=0.7, zorder=4)
    a.set_xscale('log')
    plain_log(a, 'x', L_TICKS)
    a.set_xlim(4, 400)
    a.set_ylim(0, 0.2)
    a.set_yticks([0, 0.05, 0.10, 0.15, 0.20], ['0', '0.05', '0.10', '0.15', '0.20'])
    a.set_xlabel(r'Cell size $L$ (nm)')
    a.set_ylabel(r'$\mathcal{R}$ (%)')
    h = [Line2D([], [], **STY['conv']), Line2D([], [], **STY['q4']), Line2D([], [], **STY['ind']),
         Line2D([], [], color='#b5b3ad', lw=0.8)]
    a.legend(h, ['converged', 'four groups', 'independent modes', 'G5c, G6c'], loc='lower right',
             handlelength=1.6, borderaxespad=0.3)
    panel(a, 'a')
    b = ax[1]
    b.plot(L, [t['S'] for t in tsize], **STY['conv'], label='converged')
    sq = [(t['L_nm'], t['S_q4']) for t in tsize if t['S_q4'] is not None]
    b.plot([p[0] for p in sq], [p[1] for p in sq], **STY['q4'], label='four groups')
    b.set_xscale('log')
    b.set_yscale('log')
    plain_log(b, 'x', L_TICKS)
    plain_log(b, 'y', [0.02, 0.05, 0.1, 0.2, 0.3])
    b.set_xlim(4, 400)
    b.set_ylim(0.015, 0.4)
    b.set_xlabel(r'Cell size $L$ (nm)')
    b.set_ylabel(r'$\kappa_{\mathrm{eff}}/\kappa_{\mathrm{bulk}}$')
    b.legend(loc='upper left')
    panel(b, 'b')
    c = ax[2]
    rows = sorted(conv.ssum['bias']['rows'], key=lambda x: x['delta'])
    ref = next(x for x in rows if abs(x['delta'] - 20.0) < 1e-9)
    d = np.array([x['delta'] for x in rows])
    q = np.array([(x['R'] / x['delta']) / (ref['R'] / ref['delta']) for x in rows])
    c.axhspan(0.99, 1.01, color=TOL, lw=0, zorder=0)
    c.axhline(1.0, color=INK3, lw=0.5, zorder=1)
    c.plot(d, q, **STY['conv'], zorder=3)
    c.text(93, 1.0092, r'$\pm1$ %', ha='right', va='top', fontsize=7.5, color=INK2)
    c.set_xlim(0, 95)
    c.set_ylim(0.985, 1.015)
    c.set_yticks([0.99, 1.0, 1.01], ['0.99', '1.00', '1.01'])
    c.set_xlabel(r'Bias $\Delta T$ (K)')
    c.set_ylabel(r'$(\mathcal{R}/\Delta T)\,/\,(\mathcal{R}/\Delta T)_{20\,\mathrm{K}}$')
    tag(c, r'$L=100$ nm', x=0.05, y=0.95)
    panel(c, 'c')
    save(fig, out, 'Fig_sizemap')
    plt.close(fig)
    return dict(bias=[(float(x), float(y)) for x, y in zip(d, q)],
                second_order=[float(x['R'] / x['R_second_order'] - 1) for x in rows])


# =====================================================================================================
# Fig_tempmap (converged map)
# =====================================================================================================
def fig_tempmap(conv, ttemp, out):
    plt = mpl()
    from matplotlib.colors import Normalize
    cmap = tm_cmap()
    nrm = Normalize(min(conv.tms), max(conv.tms))
    fig, ax = plt.subplots(1, 3, figsize=(WIDTH, 57 * MM), layout='constrained')
    a = ax[0]
    for t in ttemp:
        L, R = conv.row(t['Tm'])
        c = cmap(nrm(t['Tm']))
        a.plot(L, R, '-', color=c, lw=1.1)
        a.plot(t['L_star'], t['R_max'], 'o', mfc='white', mec=c, ms=3.8, mew=1.0, zorder=3)
    a.set_xscale('log')
    plain_log(a, 'x', [5, 10, 20, 50, 100, 200, 500])
    a.set_xlim(4, 900)
    a.set_ylim(0, 0.46)
    a.set_yticks([0, 0.1, 0.2, 0.3, 0.4], ['0', '0.1', '0.2', '0.3', '0.4'])
    a.set_xlabel(r'Cell size $L$ (nm)')
    a.set_ylabel(r'$\mathcal{R}$ (%)')
    tm_colorbar(fig, a, nrm, cmap, [0.07, 0.86, 0.36, 0.04])
    panel(a, 'a')
    T = np.array([t['Tm'] for t in ttemp], float)
    b = ax[1]
    b.plot(T, [t['R_max_q4'] for t in ttemp], **STY['q4'])
    b.plot(T, [t['R_max_ind'] for t in ttemp], **STY['ind'])
    b.plot(T, [t['R_100'] if t['R_100'] else np.nan for t in ttemp], ls='none', marker='^', mfc='white',
           mec=BLUE, mew=0.9, ms=4.0, label=r'at $L=100$ nm')
    b.plot(T, [t['R_max'] for t in ttemp], **STY['conv'], label='maximum over $L$', zorder=4)
    b.set_yscale('log')
    plain_log(b, 'y', [0.05, 0.1, 0.2, 0.5])
    b.set_xlim(120, 730)
    b.set_ylim(0.035, 0.8)
    b.set_xlabel(r'Mean temperature $T_m$ (K)')
    b.set_ylabel(r'$\mathcal{R}$ (%)')
    b.legend(loc='upper right', handlelength=1.8)  # four groups and independent modes: styles of (c)
    panel(b, 'b')
    c = ax[2]
    c.plot(T, [t['L_star_q4'] for t in ttemp], **STY['q4'], label='four groups')
    c.plot(T, [t['L_star_ind'] for t in ttemp], **STY['ind'], label='independent modes')
    c.plot(T, [t['L_star'] for t in ttemp], **STY['conv'], label='converged', zorder=4)
    c.set_yscale('log')
    plain_log(c, 'y', [10, 20, 50, 100, 200, 500])
    c.set_xlim(120, 730)
    c.set_ylim(8, 700)
    c.set_xlabel(r'Mean temperature $T_m$ (K)')
    c.set_ylabel(r'Position of the maximum $L^*$ (nm)')
    c.legend(loc='upper right')
    panel(c, 'c')
    save(fig, out, 'Fig_tempmap')
    plt.close(fig)


# =====================================================================================================
# Fig_kernel_adjoint (gray kernel)
# =====================================================================================================
def fig_kernel(krows, ksup, out, band=None):
    """band = (Kn_lo, Kn_hi, share %): Knudsen-number window of the converged groups that carry most of R
    at 100 nm (drawn in panel a only); without it the four groups of the reduced model are marked."""
    plt = mpl()
    fig, ax = plt.subplots(1, 2, figsize=(WIDTH, 58 * MM), layout='constrained')
    f = lambda r, k: float(r[k])
    lev_style = {'G5c': (INK3, (0, (4, 2)), 0.9), 'G6c': (BLUE, '-', 1.3)}
    unresolved = max([f(r, 'kn') for r in krows if r['level'] == 'G6c' and r['resolved'] == 'False'], default=None)
    for a in ax:
        if unresolved:
            a.axvspan(0.02, unresolved * 1.25, color=UNRES, lw=0, zorder=0)
    if band:
        ax[0].axvspan(band[0], band[1], color=BAND, lw=0, zorder=0)
        ax[0].text(math.sqrt(band[0] * band[1]), -0.18, f'{band[2]:.0f} % of the\nMFP channel',
                   ha='center', va='top', fontsize=7.5, color=INK2)
    else:
        for g, kn in enumerate(ksup['kn_g']):
            ax[0].axvline(kn, color=INK3, lw=0.6, ls=(0, (1, 1.5)), zorder=0)
    for lev in ('G5c', 'G6c'):
        rr = sorted([r for r in krows if r['level'] == lev], key=lambda r: f(r, 'kn'))
        c, ls, lw = lev_style[lev]
        ax[0].semilogx([f(r, 'kn') for r in rr], [f(r, 'K') for r in rr], ls=ls, color=c, lw=lw,
                       label=f'{lev}, second order')
        ax[1].loglog([f(r, 'kn') for r in rr], [f(r, 'S') for r in rr], ls=ls, color=c, lw=lw, label=lev)
    nw = [r for r in krows if r['K_newton']]
    ax[0].semilogx([f(r, 'kn') for r in nw], [f(r, 'K_newton') for r in nw], 'o', mfc='white', mec=INK,
                   mew=0.9, ms=4.4, label='G5c, fully nonlinear')
    big = sorted([r for r in krows if r['level'] == 'G6c'], key=lambda r: f(r, 'kn'))
    cK = f(big[-1], 'K') * f(big[-1], 'kn')
    cS = f(big[-1], 'S') * f(big[-1], 'kn')
    kk = np.logspace(math.log10(5), 3, 50)
    ax[0].semilogx(kk, cK / kk, **STY['ind'], label=rf'${cK:.2f}/\mathrm{{Kn}}$')
    ax[1].loglog(kk, cS / kk, **STY['ind'], label=rf'${cS:.3f}/\mathrm{{Kn}}$')
    kmin = min((f(r, 'K'), f(r, 'kn')) for r in krows if r['level'] == 'G6c')
    ax[0].text(kmin[1], kmin[0] - 0.13, rf'$K_{{\min}}={kmin[0]:.2f}$', fontsize=8, ha='center', va='top')
    ax[0].axhline(0, color=INK3, lw=0.5, zorder=0)
    for a in ax:
        a.set_xlim(0.025, 1.3e3)
        a.set_xlabel(r'Knudsen number $\mathrm{Kn}=\Lambda/L$')
    ax[0].set_ylabel(r'Kernel $K=\mathcal{R}/\alpha$ (%)')
    ax[0].set_ylim(-2.8, 0.55)
    ax[0].legend(loc='lower right', handlelength=1.6, borderaxespad=0.4)
    ax[1].set_ylabel(r'$\kappa_{\mathrm{eff}}/\kappa_{\mathrm{bulk}}$')
    ax[1].set_ylim(2e-4, 3)
    ax[1].legend(loc='lower left', bbox_to_anchor=(0.06, 0.0))
    panel(ax[0], 'a')
    panel(ax[1], 'b')
    save(fig, out, 'Fig_kernel_adjoint')
    plt.close(fig)
    return dict(K_min=kmin, ballistic_K=cK, ballistic_S=cS)


# =====================================================================================================
# Fig_density_map (converged maps)
# =====================================================================================================
def fig_density(sd, out):
    """Fixed layout in millimetres (160 mm x 112 mm); converged maps at L = 100 nm, G6c. The cell values
    are averaged to the nodes and drawn with linear interpolation (no mesh facets); sums use the cells."""
    plt = mpl()
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.patches import Circle, Patch
    left, centre = sd.fields['conv_x0.35_r0.18'], sd.fields['conv_x0.50_r0.18']
    m = sd.maps['conv_x0.35_r0.18']
    W, H = 160.0, 112.0
    fig = plt.figure(figsize=(W * MM, H * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
    s = 38.0
    y1 = H - 8.0 - s
    axa, axb = box(10, y1, s, s), box(51, y1, s, s)
    caxab = box(91, y1 + 2, 2.2, s - 4)
    axc = box(110, y1, s, s)
    caxc = box(150, y1 + 2, 2.2, s - 4)
    axd, axe = box(15, 11, 66, 41), box(112, 11, 44, 41)
    cmap = div_cmap()
    nv = {(id(F), k): node_values(F, k) for F in (left, centre) for k in ('density', 'density_C')}
    allv = np.abs(np.r_[nv[(id(left), 'density')], nv[(id(centre), 'density')]])
    vmax = math.ceil(2 * np.percentile(allv, 99.5)) / 2            # 99.5th percentile, rounded up to 0.5
    ext_ab = 'both' if allv.max() > vmax else 'neither'
    norm = TwoSlopeNorm(0.0, -vmax, vmax)
    xin = (left['nodes'][:, 0] > 0.05) & (left['nodes'][:, 0] < 0.95)
    vC = math.ceil(100 * np.abs(nv[(id(left), 'density_C')][xin]).max()) / 100
    vCall = float(np.abs(left['density_C'] / left['area']).max())
    normC = TwoSlopeNorm(0.0, -vC, vC)

    def draw(a, F, key, nrm, xp, ylabels, zero_contour=True):
        v = nv[(id(F), key)]
        tp = a.tripcolor(F['nodes'][:, 0], F['nodes'][:, 1], F['triangles'], v, cmap=cmap, norm=nrm,
                         shading='gouraud', rasterized=True)
        if zero_contour:          # (a), (b) only: in (c) the zero contour would trace ray-effect loops
            a.tricontour(F['nodes'][:, 0], F['nodes'][:, 1], F['triangles'], v, levels=[0.0], colors=INK,
                         linewidths=0.5, linestyles='-')
        a.add_patch(Circle((xp, 0.5), REFERENCE_DESIGN[1], facecolor='white', edgecolor=INK, lw=0.6))
        a.set_aspect('equal')
        a.set_xlim(0, 1)
        a.set_ylim(0, 1)
        a.minorticks_off()
        a.set_xticks([0, 0.5, 1], ['0', '0.5', '1'])
        a.set_yticks([0, 0.5, 1], ['0', '0.5', '1'] if ylabels else [])
        a.set_xlabel(r'$x/L$', labelpad=1)
        hot_cold(a)
        return tp
    tp = draw(axa, left, 'density', norm, REFERENCE_DESIGN[0], True)
    draw(axb, centre, 'density', norm, 0.5, False)
    tpc = draw(axc, left, 'density_C', normC, REFERENCE_DESIGN[0], True, zero_contour=False)
    axa.set_ylabel(r'$y/L$', labelpad=1)
    for cax, mappable, ticks, ext in ((caxab, tp, None, ext_ab), (caxc, tpc, [-vC, 0, vC], 'both')):
        cb = fig.colorbar(mappable, cax=cax, ticks=ticks, extend=ext, extendfrac=0.06)
        if ticks is not None:
            cb.set_ticklabels([f'{t:.2f}'.replace('-', '−') if t else '0' for t in ticks])
        cb.ax.tick_params(labelsize=7.5, length=2, pad=1, direction='in')
        cb.ax.minorticks_off()
        cb.outline.set_linewidth(0.5)
        cax.set_title(r'% / $L^2$', fontsize=7.5, pad=2, fontweight='normal', loc='left')  # unit; left-aligned
                                                                     # so that it stays clear of the map
    panel(axa, 'a', 'off-centre pore')
    panel(axb, 'b', 'centred pore')
    panel(axc, 'c', 'heat-capacity channel')
    res = {}
    for F, lab, c, ls in ((left, 'off-centre pore', BLUE, '-'), (centre, 'centred pore', INK3, (0, (4, 2)))):
        o = np.argsort(F['centers'][:, 0])
        x = F['centers'][o, 0]
        cs = np.cumsum(F['density'][o])
        axd.plot(np.r_[0, x], np.r_[0, cs], ls=ls, color=c, lw=1.4,
                 label=f'{lab}: {cs[-1]:+.3f} %'.replace('-0.000', '0.000').replace('+0.000', '0.000'))
        res[lab] = float(cs[-1])
    hot = float(left['density'][left['centers'][:, 0] < 0.5].sum())
    cold = float(left['density'][left['centers'][:, 0] >= 0.5].sum())
    axd.axhline(0, color=INK3, lw=0.5, zorder=0)
    axd.plot([0.5, 0.5], [-0.85, 0.0], color=INK3, lw=0.5, ls=':', zorder=0)   # halves; stops below the legend
    axd.text(0.25, -0.80, f'hot half {hot:+.3f} %'.replace('-', '−'), ha='center', va='bottom', fontsize=8)
    axd.text(0.75, -0.80, f'cold half {cold:+.3f} %', ha='center', va='bottom', fontsize=8)
    axd.set_xlim(0, 1)
    axd.set_ylim(-0.85, 0.35)
    axd.set_yticks([-0.8, -0.6, -0.4, -0.2, 0, 0.2], ['−0.8', '−0.6', '−0.4', '−0.2', '0', '0.2'])
    axd.set_xlabel(r'$x/L$', labelpad=1)
    axd.set_ylabel(r'Running sum of $r_c$ (%)')
    axd.legend(loc='upper center')
    panel(axd, 'd')
    bands = [b for b in m['bands'] if b['band'] != '0.1-1 nm']
    lab_b = {'1-10 nm': '1–10 nm', '10-100 nm': '10–100 nm', '100-1000 nm': '0.1–1 µm',
             '1000-10000 nm': '1–10 µm', '10000-100000 nm': '10–100 µm'}
    labels = ['mean free path', 'heat capacity'] + [lab_b[b['band']] for b in bands]
    vals = [100 * m['R_MFP'] / m['R'], 100 * m['R_C'] / m['R']] + [100 * b['R'] / m['R_MFP'] for b in bands]
    kap = [None, None] + [100 * b['kappa_share'] for b in bands]
    y = np.array([0, 1] + [2.8 + k for k in range(len(bands))])
    axe.barh(y, vals, color=[INK2, INK3] + [BLUE] * len(bands), height=0.62, zorder=2)
    for yy, k in zip(y, kap):
        if k is not None:
            axe.barh(yy, k, height=0.62, fill=False, edgecolor=INK, lw=0.6, ls=(0, (2, 1.2)), zorder=3)
    for yy, v, k in zip(y, vals, kap):
        axe.text(max(v, k or 0) + 2.0, yy, f'{v:.1f}'.replace('-', '−'), va='center', fontsize=7.5)
    axe.axvline(0, color=INK3, lw=0.5)
    axe.axhline(1.9, color=INK3, lw=0.5)
    axe.set_yticks(y, labels)
    axe.tick_params(axis='y', which='both', length=0)
    axe.yaxis.set_minor_locator(plt.NullLocator())
    axe.invert_yaxis()
    axe.set_xlim(-8, 112)
    axe.set_xlabel('Share (%)', labelpad=1)
    axe.legend([Patch(color=INK2), Patch(color=BLUE), Patch(fill=False, edgecolor=INK, lw=0.6, ls=(0, (2, 1.2)))],
               [r'of $\mathcal{R}$', 'of MFP channel', r'of $\kappa_{\mathrm{bulk}}$'],
               loc='lower right', handlelength=1.3)
    panel(axe, 'e', r'decades of $\Lambda_g$')
    save(fig, out, 'Fig_density_map')
    plt.close(fig)
    return dict(totals=res, hot_half=hot, cold_half=cold, shares=[float(v) for v in vals], vmax=vmax, vC=vC,
                vC_all=vCall)


# =====================================================================================================
# Fig_fields (Section 4.4): temperature, heat flux and the temperatures of the phonon decades
# =====================================================================================================
FIELD_BANDS = [('1-10 nm', '1–10 nm'), ('10-100 nm', '10–100 nm'), ('1-10 um', '1–10 µm')]


def map_axes(a, xp, ylabels, text=True):
    """Common frame of the cell maps (pore in white, ticks at 0, 0.5, 1, hot/cold labels)."""
    from matplotlib.patches import Circle
    a.add_patch(Circle((xp, 0.5), REFERENCE_DESIGN[1], facecolor='white', edgecolor=INK, lw=0.6, zorder=5))
    a.set_aspect('equal')
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.minorticks_off()
    a.set_xticks([0, 0.5, 1], ['0', '0.5', '1'])
    a.set_yticks([0, 0.5, 1], ['0', '0.5', '1'] if ylabels else [])
    a.set_xlabel(r'$x/L$', labelpad=1)
    if ylabels:
        a.set_ylabel(r'$y/L$', labelpad=1)
    if text:
        hot_cold(a)


def side_colorbar(fig, cax, mappable, ticks, unit=None, extend='neither'):
    cb = fig.colorbar(mappable, cax=cax, ticks=ticks, extend=extend, extendfrac=0.06)
    if ticks is not None:
        cb.set_ticklabels([f'{t:g}'.replace('-', '−') for t in ticks])
    cb.ax.tick_params(labelsize=7.5, length=2, pad=1, direction='in')
    cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.5)
    if unit:
        cax.set_title(unit, fontsize=7.5, pad=2, fontweight='normal')
    return cb


def sym_range(v, step):
    """Symmetric colour range: 99.5th percentile of |v| rounded up to a multiple of step."""
    return math.ceil(np.percentile(np.abs(v), 99.5) / step) * step


def fig_fields(fr, out):
    """Fixed layout in millimetres (160 mm x 118 mm). Maps: L = 100 nm, 32 directions, forward bias."""
    plt = mpl()
    import matplotlib.tri as mtri
    from matplotlib.colors import TwoSlopeNorm
    F = fr.F['100_32']
    names = [str(x) for x in F['band_names']]
    ib, im = names.index('1-10 um'), names.index('10-100 nm')
    W, H = 160.0, 110.0
    fig = plt.figure(figsize=(W * MM, H * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
    s = 36.0
    y1 = H - 7.0 - s
    xs = (9.0, 61.0, 113.0)
    axs = [box(x, y1, s, s) for x in xs]
    caxs = [box(x + s + 1.5, y1 + 2, 2.0, s - 4) for x in xs]
    axd, axe = box(15, 11, 62, 42), box(94, 11, 62, 42)
    cmap = div_cmap()
    tr = mtri.Triangulation(F['nodes'][:, 0], F['nodes'][:, 1], F['triangles'])
    T = nodal(F, F['T_F'])
    db = nodal(F, F['Tb_F'][:, ib] - F['T_F'])
    dm = nodal(F, F['Tb_F'][:, im] - F['T_F'])
    vb, vm = sym_range(db, 0.5), sym_range(dm, 0.1)
    xp = REFERENCE_DESIGN[0]
    # (a) temperature and heat-flux lines
    tp = axs[0].tripcolor(tr, T, cmap=cmap, norm=TwoSlopeNorm(300.0, 290.0, 310.0), shading='gouraud', rasterized=True)
    jx, jy = nodal(F, F['J_F'][:, 0]), nodal(F, F['J_F'][:, 1])
    gx, gy = np.meshgrid(np.linspace(0.002, 0.998, 300), np.linspace(0.002, 0.998, 300))
    ix = mtri.LinearTriInterpolator(tr, jx)(gx, gy).filled(np.nan)
    iy = mtri.LinearTriInterpolator(tr, jy)(gx, gy).filled(np.nan)
    seeds = np.column_stack([np.full(14, 0.004), (np.arange(14) + 0.5) / 14])
    axs[0].streamplot(gx, gy, ix, iy, start_points=seeds, color=INK, linewidth=0.45, arrowsize=0.55, density=3,
                      integration_direction='forward', zorder=3)
    map_axes(axs[0], xp, True)
    side_colorbar(fig, caxs[0], tp, [290, 300, 310], 'K')
    panel(axs[0], 'a', r'$T$, heat flux')
    # (b), (c) temperature of two decades of mean free path minus T
    for a, cax, v, vmax, letter, lab, step in ((axs[1], caxs[1], db, vb, 'b', '1–10 µm', 0.5),
                                               (axs[2], caxs[2], dm, vm, 'c', '10–100 nm', 0.1)):
        t = a.tripcolor(tr, v, cmap=cmap, norm=TwoSlopeNorm(0.0, -vmax, vmax), shading='gouraud', rasterized=True)
        map_axes(a, xp, False)
        ext = 'both' if np.abs(v).max() > vmax else 'neither'
        side_colorbar(fig, cax, t, [-vmax, 0, vmax], 'K', ext)
        panel(a, letter, r'$T_\Lambda - T$, $\Lambda$ = ' + lab)
    # (d), (e) profiles averaged over y
    cols = [SEQ[1], SEQ[5], SEQ[9]]
    res = {}
    for ax, case, letter, lab in ((axd, '100_32', 'd', r'$L$ = 100 nm'), (axe, '30_8', 'e', r'$L$ = 30 nm')):
        x, Tp, Bp = fr.profiles(case)
        ax.axvspan(xp - REFERENCE_DESIGN[1], xp + REFERENCE_DESIGN[1], color=BAND, lw=0, zorder=0)
        ax.text(xp, 309.6, 'pore', ha='center', va='top', fontsize=7.5, color=INK2)
        for yv in (310.0, 290.0):                  # contact temperatures (named in the caption)
            ax.axhline(yv, color=INK3, lw=0.5, zorder=1)
        for (bn, bl), c in zip(FIELD_BANDS, cols):
            ax.plot(x, Bp[bn], color=c, lw=1.2, zorder=3, label=r'$\Lambda$ = ' + bl)
        ax.plot(x, Tp, color=INK, lw=1.6, zorder=4, label=r'local $T$')
        ax.set_xlim(0, 1)
        ax.set_ylim(288.0, 312.0)
        ax.set_yticks([290, 295, 300, 305, 310], ['290', '295', '300', '305', '310'] if ax is axd else [])
        ax.set_xlabel(r'$x/L$', labelpad=1)
        panel(ax, letter, lab)
        res[case] = dict(T_first=float(Tp[0]), T_last=float(Tp[-1]),
                         ballistic_first=float(Bp['1-10 um'][0]), ballistic_last=float(Bp['1-10 um'][-1]))
    axd.set_ylabel(r'Temperature averaged over $y$ (K)')
    axd.legend(loc='upper right', bbox_to_anchor=(1.0, 0.9), handlelength=1.6)
    save(fig, out, 'Fig_fields')
    plt.close(fig)
    p8 = fr.profiles('100_8')
    p32 = fr.profiles('100_32')
    dprof = max(float(np.max(np.abs(p8[2][n] - p32[2][n]))) for n, _ in FIELD_BANDS)
    dT = float(np.max(np.abs(p8[1] - p32[1])))
    return dict(range_b=vb, range_m=vm, profiles=res, profile_8_vs_32=dprof, T_8_vs_32=dT,
                T_range=(float(F['T_F'].min()), float(F['T_F'].max())))


# =====================================================================================================
# Fig_angular (Supplement S5): 8 and 16 directions against 32; maps with 8 and 32 directions
# =====================================================================================================
def fig_angular(ang, fr, out):
    """Fixed layout in millimetres (160 mm x 104 mm)."""
    plt = mpl()
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    rows = ang.sum['ND']['rows']
    W, H = 160.0, 104.0
    fig = plt.figure(figsize=(W * MM, H * MM))
    box = lambda x, y, w, h: fig.add_axes([x / W, y / H, w / W, h / H])
    axa, axb = box(15, 62, 62, 35), box(94, 62, 62, 35)
    s = 31.0
    axm = [box(x, 9, s, s) for x in (9.0, 41.0, 88.0, 120.0)]
    cax1, cax2 = box(75.0, 11, 2.0, s - 9), box(152.5, 11, 2.0, s - 9)
    main = sorted({r['L_nm'] for r in rows if r['Tm'] == 300})
    for ax, key, tol, letter, lab in ((axa, 'dR_vs_32', 2.0, 'a', r'$\mathcal{R}(N_d)/\mathcal{R}(32) - 1$ (%)'),
                                      (axb, 'dk_vs_32', 1.0, 'b', r'$\kappa_{\mathrm{eff}}(N_d)/\kappa_{\mathrm{eff}}(32) - 1$ (%)')):
        ax.axhspan(-tol, tol, color=TOL, lw=0, zorder=0)
        ax.axhline(0, color=INK3, lw=0.5, zorder=1)
        for nd, sty in ((8, dict(color=BLUE, ls='-', marker='o', mfc=BLUE, mec='white', mew=0.5, ms=4.2, lw=1.3)),
                        (16, dict(color=BLUE, ls=(0, (4, 2)), marker='o', mfc='white', mec=BLUE, mew=0.9, ms=3.8, lw=1.0))):
            pts = sorted((r['L_nm'], 100 * r[key]) for r in rows if r['Tm'] == 300 and r['nd'] == nd)
            ax.plot([p[0] for p in pts], [p[1] for p in pts], zorder=3, **sty)
        for tm, mk in ((150, '^'), (700, 'v')):
            r = next(r for r in rows if r['Tm'] == tm and r['nd'] == 8)
            ax.plot([r['L_nm']], [100 * r[key]], mk, color=BLUE, mec='white', mew=0.5, ms=5.0, zorder=4)
            left = key == 'dR_vs_32' and tm == 700      # below it the 8-direction line passes
            ax.annotate(f'{tm} K', (r['L_nm'], 100 * r[key]), xytext=(-6, 0) if left else (0, -6),
                        ha='right' if left else 'center', va='center' if left else 'top',
                        textcoords='offset points', fontsize=7.5, color=INK2)
        ax.set_xscale('log')
        ax.set_xlim(7, 450)
        plain_log(ax, 'x', [10, 30, 100, 300])
        ax.set_xlabel(r'Cell size $L$ (nm)', labelpad=1)
        ax.set_ylabel(lab)
        panel(ax, letter, r'$h\to0$, 300 K unless marked')
    axa.set_ylim(-3.2, 4.6)                    # room above the band for the legend
    axb.set_ylim(-0.6, 0.8)
    axa.legend([Line2D([], [], color=BLUE, ls='-', marker='o', mfc=BLUE, mec='white', ms=4.2, lw=1.3),
                Line2D([], [], color=BLUE, ls=(0, (4, 2)), marker='o', mfc='white', mec=BLUE, ms=3.8, lw=1.0),
                Patch(facecolor=TOL, edgecolor=INK3, lw=0.5)], ['8 directions', '16 directions', 'bound fixed in advance'],
               loc='upper left', handlelength=2.0, ncol=1, borderaxespad=0.3)
    for (i, j), text in (((0, 1), r'rectification density $r_c$'), ((2, 3), r'$T_\Lambda - T$, $\Lambda$ = 1–10 µm')):
        x0 = (axm[i].get_position().x0 + axm[j].get_position().x1) / 2
        fig.text(x0, 47.5 / H, text, ha='center', va='bottom', fontsize=8.5, color=INK)
    # maps
    cmap = div_cmap()
    m8, m32 = ang.fields('ref', 300, 100.0, 'G6c', 8), ang.fields('ref', 300, 100.0, 'G6c', 32)
    r8, r32 = node_values(m8, 'density'), node_values(m32, 'density')
    vr = math.ceil(2 * np.percentile(np.abs(np.r_[r8, r32]), 99.5)) / 2
    f8, f32 = fr.F['100_8'], fr.F['100_32']
    ib = [str(x) for x in f8['band_names']].index('1-10 um')
    b8, b32 = nodal(f8, f8['Tb_F'][:, ib] - f8['T_F']), nodal(f32, f32['Tb_F'][:, ib] - f32['T_F'])
    vb = sym_range(np.r_[b8, b32], 0.5)
    maps = ((axm[0], m8, r8, vr, 'c', '8 directions'), (axm[1], m32, r32, vr, 'd', '32 directions'),
            (axm[2], f8, b8, vb, 'e', '8 directions'), (axm[3], f32, b32, vb, 'f', '32 directions'))
    tps = []
    for k, (a, F, v, vmax, letter, lab) in enumerate(maps):
        tps.append(a.tripcolor(F['nodes'][:, 0], F['nodes'][:, 1], F['triangles'], v, cmap=cmap,
                               norm=TwoSlopeNorm(0.0, -vmax, vmax), shading='gouraud', rasterized=True))
        map_axes(a, REFERENCE_DESIGN[0], k in (0, 2), text=False)
        if k in (1, 3):                         # the "1" of the left map and the "0" of the right one would touch
            a.set_xticks([0, 0.5, 1], ['', '0.5', '1'])
        panel(a, letter, lab)
    side_colorbar(fig, cax1, tps[1], [-math.floor(vr), 0, math.floor(vr)], r'% / $L^2$',
                  'both' if np.abs(np.r_[r8, r32]).max() > vr else 'neither')
    side_colorbar(fig, cax2, tps[3], [-vb, 0, vb], 'K', 'both' if np.abs(np.r_[b8, b32]).max() > vb else 'neither')
    save(fig, out, 'Fig_angular')
    plt.close(fig)
    l2 = lambda a, b, w: float(np.sqrt(np.sum(w * (a - b) ** 2) / np.sum(w * b ** 2)))
    cb8 = f8['Tb_F'][:, ib] - f8['T_F']
    cb32 = f32['Tb_F'][:, ib] - f32['T_F']
    return dict(range_rc=vr, range_band=vb, l2_rc=ang.sum['maps_G6c_100nm']['8']['l2_vs_32']['density'],
                l2_band=l2(cb8, cb32, f32['area']), ref64=ang.sum['ref64'], peaks=ang.sum['peaks_300K'])


# =====================================================================================================
# Fig_design (converged scan)
# =====================================================================================================
def fig_design(sd, out):
    plt = mpl()
    from matplotlib.lines import Line2D
    scan = [d for d in sd.scan if d['model'] == 'conv']
    Ls = sorted({float(d['L_nm']) for d in scan})
    radii = sorted({round(d['r'], 2) for d in scan})
    fig, ax = plt.subplots(1, len(Ls), figsize=(WIDTH, 62 * MM), layout='constrained', squeeze=False, sharey=True)
    ramp = [SEQ[i] for i in (0, 2, 4, 6, 8, 9)][:len(radii)]
    for i, L in enumerate(Ls):
        a = ax[0, i]
        for r, c in zip(radii, ramp):
            rr = sorted([d for d in scan if float(d['L_nm']) == L and abs(d['r'] - r) < 1e-9], key=lambda d: d['x_p'])
            a.plot([d['x_p'] for d in rr], [d['R'] for d in rr], '-', marker='o', color=c, mec='white', mew=0.3,
                   lw=1.1, ms=3.6, zorder=2)
        vc, vq = sd.verify('conv', L), sd.verify('q4', L)
        a.plot([v['x_p'] for v in vq], [v['R_inf'] for v in vq], ls='none', marker='s', ms=4.2, mfc='white',
               mec=ORANGE, mew=0.9, zorder=4)
        a.plot([v['x_p'] for v in vc], [v['R_inf'] for v in vc], ls='none', marker='D', ms=4.6, mfc='none',
               mec=INK, mew=0.9, zorder=5)
        ref = [v for v in vc if abs(v['x_p'] - REFERENCE_DESIGN[0]) < 1e-9 and abs(v['r'] - REFERENCE_DESIGN[1]) < 1e-9]
        if ref:
            a.plot([ref[0]['x_p']], [ref[0]['R_inf']], '*', ms=10, color=INK, mec='white', mew=0.6, zorder=6)
        a.axhline(0, color=INK3, lw=0.5, zorder=0)
        a.set_xlabel(r'Pore centre $x_p/L$')
        a.set_xlim(0.12, 0.53)
        a.set_ylim(-0.01, 0.34)
        a.set_xticks([0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50])
        a.text(0.04, 0.06, f'$L={L:g}$ nm', transform=a.transAxes, ha='left', va='bottom', fontsize=8)
        panel(a, 'ab'[i])
    hr = [Line2D([], [], color=c, marker='o', mec='white', mew=0.3, lw=1.1, ms=3.6) for c in ramp]
    ax[0, -1].legend(hr, [f'{r:.2f}' for r in radii], loc='upper right', ncol=2, title=r'$r/L$',
                     title_fontsize=7.5, columnspacing=1.0)
    hv = [Line2D([], [], ls='none', marker='D', ms=4.6, mfc='none', mec=INK, mew=0.9),
          Line2D([], [], ls='none', marker='s', ms=4.2, mfc='white', mec=ORANGE, mew=0.9),
          Line2D([], [], ls='none', marker='*', ms=10, color=INK, mec='white', mew=0.6)]
    ax[0, 0].legend(hv, [r'converged, verified ($h\to0$)', 'four groups, verified', 'reference design'],
                    loc='upper right')
    ax[0, 0].set_ylabel(r'$\mathcal{R}$ (%)')
    save(fig, out, 'Fig_design')
    plt.close(fig)
    return {L: max(sd.verify('conv', L), key=lambda v: v['R_inf']) for L in Ls}


# =====================================================================================================
def main():
    ap = argparse.ArgumentParser(description='Paper 6: all figures from the result files (version 9).')
    ap.add_argument('--converged', help='p6_aws_results.zip (AWS run of 23-24 Nov 2026), zip or folder')
    ap.add_argument('--specdesign', help='p6_specdesign_results.zip (AWS run of 24-25 Nov 2026), zip or folder')
    ap.add_argument('--adjoint')
    ap.add_argument('--angular', help='p6_angular_results.zip (AWS run of 26 Nov 2026), zip or folder')
    ap.add_argument('--fields', help='p6_fields_results.zip (AWS run of 26 Nov 2026), zip or folder')
    ap.add_argument('--out', default='p6_figures_out')
    a = ap.parse_args()
    log = []

    def say(s=''):
        print(s, flush=True)
        log.append(s)
    say('p6_figures.py version 9  python ' + sys.version.split()[0] + '  numpy ' + np.__version__)
    with open(os.path.abspath(__file__), 'rb') as fh:
        say('script md5 ' + md5_bytes(fh.read()))
    os.makedirs(a.out, exist_ok=True)
    failed, drawn = [], []

    def pinned(src, name):
        data = src.read(name)
        got = md5_bytes(data)
        ok = got == PINS[name]
        say(f'    {name:<30} {got}  {"as recorded" if ok else "<-- FAIL, expected " + PINS[name]}')
        return data, ok

    ang, ang_pin, fr, fr_ok = None, False, None, False
    if a.angular:
        src = Source(a.angular)
        say('F0/F9  angular check (AWS run of 26 Nov 2026): input')
        _, ang_pin = pinned(src, 'angular_summary.json')
        ang = Angular(src)
    if a.fields:
        say('F0/F10 temperature and heat-flux fields (AWS run of 26 Nov 2026)')
        src = Source(a.fields)
        _, okf = pinned(src, 'fields_summary.json')
        fr = FieldsRes(src)
        fr_ok = okf and fr.check(say, ang if ang_pin else None)
        if not fr_ok:
            failed.append('fields')
    conv = None
    if a.converged:
        say('F0/F7  converged spectrum (AWS run of 23-24 Nov 2026)')
        src = Source(a.converged)
        _, ok1 = pinned(src, 'groups_summary.json')
        _, ok2 = pinned(src, 'specmap_summary.json')
        conv = Converged(src)
        f7 = conv.check(say)
        if ok1 and ok2 and f7:
            tg, ts, tt = conv.table_groups(), conv.table_size(300), conv.table_temperature()
            write_csv(os.path.join(a.out, 'table_groups.csv'), tg)
            write_csv(os.path.join(a.out, 'table_size_300K.csv'), ts)
            write_csv(os.path.join(a.out, 'table_temperature.csv'), tt)
            m = fig_model(conv, a.out, fr.mesh() if fr_ok else None)
            say('    Fig_model: groups per T_m ' + ', '.join(f'{k}:{v}' for k, v in m['groups'].items()))
            # (b) dots = 50 % crossing of the GROUP curve; Table 3 gives the mode-resolved median Lambda_50,
            # which is larger because each group's whole share sits at the group mean free path
            say('    Fig_model (b): 50 % crossing of the group curve vs Lambda_50 of Table 3 (nm): ' +
                ', '.join(f'{t} K {m["median_step"][t]:.0f}/{conv.ssum["scales"][str(t)]["Lambda_50"]:.0f}'
                          for t in FIG1_TM))
            if m['mesh']:
                say(f'    Fig_model (c, d): G6c mesh {m["mesh"]["triangles"]} triangles; median element size '
                    f'{m["mesh"]["h_wall"]:.4f} L within 0.01 L of the wall, {m["mesh"]["h_far"]:.4f} L beyond 0.1 L')
            w = fig_groups(conv, tg, a.out)
            say('    Fig_groups: largest error over the nine points (R / k, %): ' +
                '; '.join(f'{s} {w[("errR", s)]:.1f} / {w[("errk", s)]:.1f}' for s in SCHEMES_Q + ['log2', 'log4', 'log16']))
            sz = fig_size(conv, ts, a.out)
            say('    Fig_sizemap: (R/dT)/(R/dT)_20K = ' + ', '.join(f'{d:g} K {q:.4f}' for d, q in sz['bias']) +
                '; full / second order - 1 = ' + ', '.join(f'{100 * x:+.2f} %' for x in sz['second_order']))
            fig_tempmap(conv, tt, a.out)
            drawn += ['Fig_model', 'Fig_groups', 'Fig_sizemap', 'Fig_tempmap']
            say('    Table 2 (300 K): L, R_inf +/- err (levels), MFP %, C %, S, S four groups, R four groups, '
                'independent / coupled')
            for t in ts:
                say(f'      {t["L_nm"]:5g}  {t["R_inf"]:.4f} +/- {t["R_err"]:.4f} ({t["levels"]})  '
                    f'{t["MFP_pct"]:5.1f} {t["C_pct"]:5.1f}  {t["S"]:.3f}  '
                    + (f'{t["S_q4"]:.3f}' if t['S_q4'] else '  -  ') + '  '
                    + (f'{t["R_q4"]:.4f}' if t['R_q4'] else '   -  ') + '  '
                    + (f'{t["ind_over_coupled"]:.3f}' if t['ind_over_coupled'] else '  -'))
            say('    Table 3: T_m, kappa_bulk, Lambda_50, L*, R_max, per K, R(100 nm), four groups L*, R_max, '
                'independent L*, R_max, MFP % at the peak, Newton vs 2nd order (G7c, max)')
            for t in tt:
                say(f'      {t["Tm"]:3d}  {t["kappa_bulk"]:6.1f}  {t["Lambda_50"]:7.1f}  {t["L_star"]:6.1f}  '
                    f'{t["R_max"]:.4f}  {t["per_K"]:.5f}  ' + (f'{t["R_100"]:.4f}' if t['R_100'] else '   -  ') +
                    f'  {t["L_star_q4"]:5.1f}  {t["R_max_q4"]:.4f}  {t["L_star_ind"]:6.1f}  {t["R_max_ind"]:.4f}'
                    f'  {t["MFP_pct_peak"]:5.1f}  {t["newton_vs_2nd_max_pct"]:.2f}')
        else:
            failed.append('converged')
            conv = None
    sd, best100 = None, None
    if a.specdesign:
        say('F0/F8  converged design scan and maps (AWS run of 24-25 Nov 2026)')
        src = Source(a.specdesign)
        _, ok1 = pinned(src, 'specdesign_summary.json')
        sd = SpecDesign(src)
        f8 = sd.check(say, conv)
        if ok1 and f8:
            write_csv(os.path.join(a.out, 'table_design.csv'), sd.table_design())
            write_csv(os.path.join(a.out, 'table_maps.csv'), sd.table_maps())
            dd = fig_density(sd, a.out)
            say(f'    Fig_density_map: hot half {dd["hot_half"]:+.4f} %, cold half {dd["cold_half"]:+.4f} %, '
                f'totals ' + ', '.join(f'{k} {v:+.4f} %' for k, v in dd['totals'].items()) + '; shares '
                + ', '.join(f'{v:.1f}' for v in dd['shares']) + f' %; colour ranges +/-{dd["vmax"]}, +/-{dd["vC"]} '
                f'(heat-capacity channel; largest value {dd["vC_all"]:.2f} next to the contacts)')
            bd = fig_design(sd, a.out)
            best100 = bd[100.0]['R_inf']
            for L, v in bd.items():
                say(f'    Fig_design: best verified converged design at {L:g} nm: x_p {v["x_p"]:.2f}, r {v["r"]:.2f}, '
                    f'R = {v["R_inf"]:.5f} %')
            for t in sd.table_design():
                say(f'      {t["model"]:4s} L {t["L_nm"]:5g}  x_p {t["x_p"]:.2f} r {t["r"]:.2f}  G6c {t["R_G6c"]:.5f}  '
                    f'G7c {t["R_G7c"]:.5f}  h->0 {t["R_inf"]:.5f}  MFP {t["MFP_pct"]:.1f} %' + ('  (reference)' if t['reference'] else ''))
            for k in ('conv_L30', 'conv_L100', 'q4_L30', 'q4_L100'):
                v = sd.sum['scan'][k]
                say(f'    {k}: slopes ' + ', '.join(f'{r} {x:.3f}' for r, x in v['slopes'].items()) +
                    f'; law residual {100 * v["law_residual"]:.1f} %; best {v["best"]["R"]:.5f} at x_p {v["best"]["x_p"]}, '
                    f'r {v["best"]["r"]}; reference {v["reference"]:.5f}')
            drawn += ['Fig_density_map', 'Fig_design']
        else:
            failed.append('specdesign')
            sd = None
    if ang is not None:
        say('F9   angular check: checks')
        f9 = ang_pin and ang.check(say, conv)
        if f9:
            ta = ang.table()
            write_csv(os.path.join(a.out, 'table_angular.csv'), ta)
            say('    R and kappa (h -> 0) relative to 32 directions: T_m, L, N_d, dR %, dk %, dR on G5c %, on G6c %')
            for t in ta:
                say(f'      {t["Tm"]:3d} {t["L_nm"]:5g} {t["directions"]:3d}  {t["dR_vs_32_pct"]:+6.2f} {t["dk_vs_32_pct"]:+6.2f}'
                    f'  {t["dR_vs_32_G5c_pct"]:+6.2f} {t["dR_vs_32_G6c_pct"]:+6.2f}')
            if fr_ok:
                g = fig_angular(ang, fr, a.out)
                say(f'    Fig_angular: maps 8 vs 32 directions (L2): r_c {100 * g["l2_rc"]:.1f} %, '
                    f'T_Lambda - T (1-10 um) {100 * g["l2_band"]:.1f} %; colour ranges +/-{g["range_rc"]}, +/-{g["range_band"]} K')
                r64 = g['ref64']
                say('    N_d = 64 check (G5c, 300 K, 30 nm): ' + ', '.join(
                    f'R({k})/R(64) - 1 = {100 * v["dR"]:+.2f} %' for k, v in r64['ratios'].items()))
                say('    300 K maximum: ' + '; '.join(f'N_d = {k}: L* {v[0]:.1f} nm, R_max {v[1]:.5f} %'
                                                  for k, v in g['peaks'].items()))
                drawn.append('Fig_angular')
            else:
                say('    Fig_angular needs --fields as well (not drawn)')
        else:
            failed.append('angular')
    if fr_ok:
        say('F10  fields: figure and table')
        tf = fr.table()
        write_csv(os.path.join(a.out, 'table_fields.csv'), tf)
        for t in tf:
            say(f'      {t["case"]:6s} {t["bias"]:7s} k {t["k"]:.4f}  k_cells {t["k_cells_minus_k_pct"]:+.2f} %  '
                f'T {t["T_min"]:.3f}-{t["T_max"]:.3f} K  jumps {t["jump_left"]:.3f} / {t["jump_right"]:.3f} K')
        ff = fig_fields(fr, a.out)
        say(f'    Fig_fields: T {ff["T_range"][0]:.3f}-{ff["T_range"][1]:.3f} K (100 nm, 32 directions); colour ranges '
            f'+/-{ff["range_b"]} K (1-10 um), +/-{ff["range_m"]} K (10-100 nm); profiles 8 vs 32 directions at 100 nm: '
            f'bands {ff["profile_8_vs_32"]:.3f} K, T {ff["T_8_vs_32"]:.3f} K')
        for case, v in ff['profiles'].items():
            say(f'      {case}: T {v["T_first"]:.2f} -> {v["T_last"]:.2f} K; phonons 1-10 um {v["ballistic_first"]:.2f} -> '
                f'{v["ballistic_last"]:.2f} K (first and last bin of x)')
        drawn.append('Fig_fields')
    if a.adjoint:
        say('F0/F4  adjoint run (gray kernel)')
        src = Source(a.adjoint)
        parts = {n: pinned(src, n) for n in ('kernel_adjoint.csv', 'kernel_superposition.json', 'maps_summary.json')}
        ok = all(v[1] for v in parts.values())
        krows = csv_rows(parts['kernel_adjoint.csv'][0])
        ksup = json.loads(parts['kernel_superposition.json'][0].decode())
        msum = json.loads(parts['maps_summary.json'][0].decode())
        mm = {r['geometry']: r['R_2nd'] for r in msum if r['level'] == 'G6c'}
        kmin = min((float(r['K']), float(r['kn'])) for r in krows if r['level'] == 'G6c')
        dev = max(abs(mm[k] - v) for k, v in MAPS_REF.items())
        f4 = dev < 1e-5 and abs(kmin[0] - KERNEL_MIN[0]) < 1e-4 and abs(kmin[1] - KERNEL_MIN[1]) < 1e-9
        say(f'    maps R_2nd vs reference {dev:.1e}; kernel minimum {kmin[0]:.4f} at Kn {kmin[1]:g}  '
            f'{"PASS" if f4 else "FAIL"}')
        if ok and f4:
            band = None
            if sd is not None:
                m = sd.maps['conv_x0.35_r0.18']
                b = next(x for x in m['bands'] if x['band'] == '10-100 nm')
                band = (0.1, 1.0, 100 * b['R'] / m['R_MFP'])
            k = fig_kernel(krows, ksup, a.out, band)
            say(f'    Fig_kernel_adjoint: ballistic K*Kn = {k["ballistic_K"]:.3f}, S*Kn = {k["ballistic_S"]:.4f}'
                + (f'; band Kn 0.1-1 carries {band[2]:.1f} % of the MFP channel at 100 nm' if band else ''))
            drawn.append('Fig_kernel_adjoint')
        else:
            failed.append('adjoint')
    say(f'\nwritten in {a.out}: ' + (', '.join(drawn) if drawn else 'nothing'))
    say('ALL CHECKS PASSED' if not failed else 'CHECKS FAILED for: ' + ', '.join(failed))
    with open(os.path.join(a.out, 'figures_numbers.txt'), 'w') as fh:
        fh.write('\n'.join(log) + '\n')
    return 0 if not failed and drawn else 1


if __name__ == '__main__':
    sys.exit(main())
