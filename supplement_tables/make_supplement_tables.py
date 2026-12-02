#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_supplement_tables.py  --  the tables of the Supplementary Material generated from the stored data
======================================================================================================

WHAT IT DOES
    Reads the archived data files (listed with their md5 in INPUTS below) and writes the LaTeX tables of
    the Supplementary Material into  tables/ :
        tabS3a_four.tex       the four conductivity-quartile groups at the five temperatures
        tabS3b_log8.tex       the converged grouping (equal bins of 1/8 decade of mean free path) at 300 K
        tabS5_angular.tex     angular convergence of the single cell
        tabS6_meshes.tex      every mesh of the pore arrangements
    (the file names keep the labels of the working drafts; the Supplement numbers its tables itself)
    and checks the numbers that the main text quotes. Nothing is written if an input md5 differs; the
    script stops at the first failed check.

    This is the full table script of the project with its other tables (which belong to a separate
    study) removed; the code of the four tables above is unchanged, line for line.

INPUTS (put them in  inputs/  next to this script)
    Si_Tm300_tm.zip, Si_Tm300_log8.zip, run_p6_aws_angular.out   are in the repository (inputs/)
    p6_arrange_meshes.zip                                          comes from the result archives (docs/ARCHIVES.md)

USAGE
    python make_supplement_tables.py
"""
import csv, hashlib, io, json, os, re, sys, zipfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.join(HERE, 'inputs')
OUT = os.path.join(HERE, 'tables')
sys.path.insert(0, HERE)

# ------------------------------------------------------------------------------------------------
# INPUTS (official files; md5 recorded when they were archived)
# ------------------------------------------------------------------------------------------------
INPUTS = {
    'Si_Tm300_tm.zip':          '3c1dc106477789f57633655396b68850',  # four groups, T_m = 300 K
    'Si_Tm300_log8.zip':        '2c9e656c81887f6c3484abe6000a40b8',  # converged grouping, 300 K
    'run_p6_aws_angular.out':   '64d5b81afeb077959e9e130f59c13151',  # angular study (AWS, 26 Nov)
    'p6_arrange_meshes.zip':    '8c0c1d2a74cdfd23f92f9ca8f5aa80c7',  # stage-1 meshes (AWS, 27 Nov)
}


def md5(path):
    return hashlib.md5(open(path, 'rb').read()).hexdigest()


def fail(msg):
    print('FAIL ', msg)
    sys.exit(1)


def check(cond, msg):
    print(('PASS ' if cond else 'FAIL ') + msg)
    if not cond:
        sys.exit(1)


def write(name, text):
    with open(os.path.join(OUT, name), 'w') as f:
        f.write(text)
    print('      wrote tables/' + name)


def f(x, nd):
    """Format x with nd decimals; a minus sign in LaTeX math."""
    s = f'{x:.{nd}f}'
    return '$' + s + '$' if s.startswith('-') else s


def sci(x, nd=2):
    """x as a LaTeX number in scientific notation, e.g. 1.39\\times10^{16}."""
    if x == 0:
        return '0'
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    return f'${m:.{nd}f}\\times10^{{{e}}}$'



def num(x, sig=3):
    """x with sig significant figures, never in exponent form; thin spaces in numbers >= 10000."""
    if x == 0:
        return '0'
    digits = sig - 1 - int(np.floor(np.log10(abs(x))))
    v = round(x, digits)
    t = f'{v:.{max(digits, 0)}f}'
    if abs(v) >= 1e4:
        t = f'{int(round(v)):,}'.replace(',', '\\,')
    return t

# ------------------------------------------------------------------------------------------------
# 0. inputs
# ------------------------------------------------------------------------------------------------
print('0  inputs')
for name, ref in INPUTS.items():
    p = os.path.join(IN, name)
    if not os.path.exists(p):
        fail(f'{name} missing')
    check(md5(p) == ref, f'{name} md5 {ref[:8]}')
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------------------------------------------
# S3. spectral groups
# ------------------------------------------------------------------------------------------------
print('S3 spectral groups')
def group_csv(zipname):
    z = zipfile.ZipFile(os.path.join(IN, zipname))
    r = list(csv.DictReader(io.StringIO(z.read('four_group_physical_moments_2D_EXPLORATORY.csv').decode())))
    meta = json.loads(z.read([n for n in z.namelist() if n.endswith('.json')][0]))
    return r, meta
four, meta4 = group_csv('Si_Tm300_tm.zip')
T_KNOTS = [250, 275, 300, 325, 350]
G4 = sorted({int(r['group']) for r in four})
check(G4 == [1, 2, 3, 4], 'four groups')
rec = {(int(float(r['temperature_K'])), int(r['group'])): r for r in four}
# model quantities: v_g^0 at T_m = 300 K; Lambda_g(T) = 2 kappa_g(T) / (C_g(T) v_g^0)
v0 = {g: float(rec[(300, g)]['speed_eff_m_s']) for g in G4}
lam = {(T, g): 2 * float(rec[(T, g)]['kappa_x_W_mK']) / (float(rec[(T, g)]['C_J_m3K']) * v0[g]) * 1e9
       for T in T_KNOTS for g in G4}
lam300 = [lam[(300, g)] for g in G4]
check(all(abs(a - b) / b < 0.01 for a, b in zip(lam300, [15.5, 116, 668, 7060])),
      'four-group mean free paths at 300 K = 15.5 / 116 / 668 / 7060 nm (Section 2.2): ' +
      ' / '.join(f'{x:.4g}' for x in lam300))
ktot = {T: sum(float(rec[(T, g)]['kappa_x_W_mK']) for g in G4) for T in T_KNOTS}
check(abs(ktot[300] - 160.4765) < 5e-4, f'bulk conductivity at 300 K = 160.4765 W/mK ({ktot[300]:.4f})')
edges = [0] + list(meta4['mfp_thresholds_nm']) + [np.inf]
rows3 = []
for g in G4:
    r3 = rec[(300, g)]
    lo, hi = edges[g - 1], edges[g]
    rng = (f'$<{hi:.0f}$' if g == 1 else (f'$>{lo:.0f}$' if g == 4 else f'{lo:.0f}--{hi:.0f}'))
    rows3.append(f"{g} & {rng} & {int(r3['n_modes'])} & {float(r3['kappa_share']):.4f} & "
                 f"{float(r3['group_C_fraction']):.4f} & {float(r3['speed_eff_m_s']):.0f} & "
                 f"{float(r3['tau_eff_ps']):.2f} & "
                 + ' & '.join(num(lam[(T, g)], 4) for T in T_KNOTS) + r' \\')
write('tabS3a_four.tex', r"""\begin{table}[htbp]
\centering
\caption{The four groups of equal conductivity (quartiles of the conductivity accumulated over the mode
mean free path $\lvert\boldsymbol v_\mu\rvert\tau_\mu$ at $300$~K). Shares of the bulk conductivity and
heat capacity, speed $v_g^0$ and effective relaxation time at $300$~K; mean free path
$\Lam_g(T)=2\kappa_g(T)/[C_g(T)v_g^0]$ of the transport model at the five tabulated temperatures. Bulk
conductivity $203.76$, $179.35$, $160.48$, $145.42$ and $133.10~\Kunit$ at $250$--$350$~K.}
\label{tab:S3a}
\scriptsize\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{ccrcccccccccc}
\toprule
 & Mode MFP & & \multicolumn{2}{c}{Share at 300 K} & $v_g^0$ & $\tau_g$ & \multicolumn{5}{c}{$\Lam_g$ (nm) at $T$ (K)}\\
\cmidrule(lr){4-5}\cmidrule(lr){8-12}
$g$ & (nm) & Modes & $\kappa$ & $C$ & (m/s) & (ps) & 250 & 275 & 300 & 325 & 350\\
\midrule
""" + '\n'.join(rows3) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
check(all(abs(ktot[T] - ref) < 0.01 for T, ref in zip(T_KNOTS, [203.7595, 179.3547, 160.4765, 145.4159, 133.1005])),
      'bulk conductivity at the five knots as in Section 2 / version 5.3')

l8, meta8 = group_csv('Si_Tm300_log8.zip')
rec8 = {(int(float(r['temperature_K'])), int(r['group'])): r for r in l8}
G8 = sorted({int(r['group']) for r in l8})
check(meta8['groups'] == len(G8) == 37, f'converged grouping: 37 groups at 300 K ({len(G8)})')
e8 = meta8['edges_nm']
# group g spans one or more bins (bins below 1e-5 of kappa merged): read its MFP range from the modes'
# own effective MFP is not possible here, so the range is reported from the metadata if present
# 36 interior edges -> 37 groups: g = 1 below the first edge, g = 37 above the last, the others between
# consecutive edges; consecutive edges differ by 1/8 decade, or 2/8 where a sparse bin was merged
check(len(e8) == len(G8) - 1, f'{len(e8)} interior edges for {len(G8)} groups')
steps = np.round(8 * np.diff(np.log10(e8)), 6)
check(set(steps) <= {1.0, 2.0}, 'edges 1/8 decade apart (2/8 where a bin was merged): '
      f'{int((steps == 2).sum())} merged')
check(meta8['mode_counts'] == [int(rec8[(300, g)]['n_modes']) for g in G8], 'mode counts as in the metadata')
def fmt_nm(x):
    return f'{x:.3g}' if x < 1e4 else f'{x/1e3:.3g}' + r'\,$\mu$m'
ranges = [(0.0, e8[0])] + [(e8[i], e8[i + 1]) for i in range(len(e8) - 1)] + [(e8[-1], np.inf)]
rows8 = []
share_sum = 0
for g in G8:
    r8 = rec8[(300, g)]
    v0g = float(r8['speed_eff_m_s'])
    lam_g = {T: 2 * float(rec8[(T, g)]['kappa_x_W_mK']) / (float(rec8[(T, g)]['C_J_m3K']) * v0g) * 1e9
             for T in T_KNOTS}
    share_sum += float(r8['kappa_share'])
    lo, hi = ranges[g - 1]
    rng = (f'$<{num(hi)}$' if lo == 0 else (f'$>{num(lo)}$' if np.isinf(hi) else f'{num(lo)}--{num(hi)}'))
    def pct(x):                                   # share in %, three significant figures
        v = 100 * x
        return f'{v:.3g}' if v >= 1e-3 else sci(v, 1)
    rows8.append(f"{g} & {rng} & {int(r8['n_modes'])} & {pct(float(r8['kappa_share']))} & "
                 f"{pct(float(r8['group_C_fraction']))} & {num(lam_g[300], 4)} & {num(lam_g[250], 4)} & {num(lam_g[350], 4)}" + r' \\')
check(abs(share_sum - 1) < 1e-9, f'converged grouping: conductivity shares add up to 1 ({share_sum:.12f})')
half = (len(rows8) + 1) // 2
def block(rs):
    return '\n'.join(rs)
write('tabS3b_log8.tex', r"""\begin{table}[htbp]
\centering
\caption{The converged grouping at $T_m=300$~K: equal bins of one eighth of a decade in the mode mean
free path, bins carrying less than $10^{-5}$ of the conductivity merged with a neighbour ($37$ groups;
$36$--$39$ at the other $T_m$). Shares of the bulk conductivity and heat capacity at $300$~K and
mean free path $\Lam_g$ of the transport model at $300$, $250$ and $350$~K.}
\label{tab:S3b}
\scriptsize\setlength{\tabcolsep}{3pt}
\begin{tabular}{crrcccccc}
\toprule
 & MFP range & & \multicolumn{2}{c}{Share at 300 K (\%)} & \multicolumn{3}{c}{$\Lam_g$ (nm)}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-8}
$g$ & (nm) & Modes & $\kappa$ & $C$ & 300 K & 250 K & 350 K\\
\midrule
""" + block(rows8) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
print('      log8 metadata keys:', sorted(meta8.keys()))

# ------------------------------------------------------------------------------------------------
# S5. angular convergence of the single cell (parsed from the official AWS log)
# ------------------------------------------------------------------------------------------------
print('S5 angular convergence')
ang = open(os.path.join(IN, 'run_p6_aws_angular.out')).read()
nd_rows = re.findall(r'^\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d\.\d+)\s+(\d+\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+'
                     r'([-+]\d+\.\d+)%\s+([-+]\d+\.\d+)%\s+([-+]\d+\.\d+)%\s+([-+]\d+\.\d+)%', ang, re.M)
check(len(nd_rows) == 19, f'19 angular rows read ({len(nd_rows)})')
low8 = [abs(float(r[7])) for r in nd_rows if r[2] == '8']
check(abs(min(low8) - 0.27) < 0.006 and abs(max(low8) - 2.66) < 0.006,
      f'N_d = 8 low by {min(low8):.2f}-{max(low8):.2f} % (main text: 0.3-2.7 %)')
r64 = re.findall(r'N_d = +(\d+): R/R64 - 1 = ([-+]\d+\.\d+) %\s+k/k64 - 1 = ([-+]\d+\.\d+) %', ang)
cen = re.findall(r'PASS  N_d = +(\d+): R ([-+]\d\.\d+) %', ang)
check(len(r64) == 3 and len(cen) == 3, 'N_d = 64 reference and centred control read')
rows5 = []
for r in nd_rows:
    Tm, L, nd, R, k, Rm, Rc, dR, dk = r[:9]
    rows5.append(f"{Tm} & {L} & {nd} & {float(R):.4f} & {float(k):.3f} & {float(Rm):.4f} & {float(Rc):.4f} & "
                 f"{f(float(dR), 2)} & {f(float(dk), 2)}" + r' \\')
write('tabS5_angular.tex', r"""\begin{table}[htbp]
\centering
\caption{Angular convergence of the single cell (reference pore, converged spectrum). Values
extrapolated to $h\to0$ from G5c and G6c; $\Rr_\Lambda$ and $\Rr_C$, the mean-free-path and heat-capacity
channels of the second-order formula; last two columns relative to $N_d=32$. $N_d=8$ reproduces the
production runs exactly. Reference check with $N_d=64$ (G5c, $300$~K, $30$~nm): $N_d=8$, $16$ and $32$
differ from it by """ + ', '.join(f"${float(x[1]):+.2f}$" for x in r64) + r"""\,\% in $\Rr$ and by """ +
', '.join(f"${float(x[2]):+.3f}$" for x in r64) + r"""\,\% in $\kef$. Centred pore ($x_p=0.5L$, G6c, $100$~nm):
$\Rr=""" + ', '.join(x[1] for x in cen) + r"""\,\%$ for $N_d=8$, $16$, $32$.}
\label{tab:S5}
\footnotesize\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}rrrcccccc@{}}
\toprule
$T_m$ (K) & $L$ (nm) & $N_d$ & $\Rr$ (\%) & $\kef$ ($\Kunit$) & $\Rr_\Lambda$ (\%) & $\Rr_C$ (\%) &
$\Rr/\Rr_{32}-1$ (\%) & $\kef/\kappa_{32}-1$ (\%)\\
\midrule
""" + '\n'.join(rows5) + r"""
\bottomrule
\end{tabular}
\end{table}
""")

# ------------------------------------------------------------------------------------------------
# S6. meshes of the pore arrangements (read from the archived mesh files)
# ------------------------------------------------------------------------------------------------
print('S6 meshes')
z = zipfile.ZipFile(os.path.join(IN, 'p6_arrange_meshes.zip'))
NAMES = {'A100': 'basic, gap 100 nm', 'A200': 'basic, gap 200 nm', 'B100': 'compressed, 100',
         'B200': 'compressed, 200', 'C100': 'staggered, 100', 'C200': 'staggered, 200',
         'D100': 'compressed-staggered, 100', 'D200': 'compressed-staggered, 200',
         'E100': 'right triangle, 100', 'F100': 'triangle, 100', 'G100': 'graded triangle, 100',
         'A100c': 'basic, gap to the first centre', 'A100s': 'basic, four rows (drawing)',
         'N2': 'two unit cells in series', 'N4': 'four unit cells in series',
         'ref1': 'one unit cell (strip generator)', 'S1': 'mirrored unit cell'}
mesh = {}
for n in z.namelist():
    if not n.endswith('.npz'):
        continue
    dct = np.load(io.BytesIO(z.read(n)), allow_pickle=True)
    info = json.loads(str(dct['info']))
    check(int(info['triangles']) == len(dct['triangles']), f"{os.path.basename(n)}: {len(dct['triangles'])} triangles")
    mesh[(info['geom'], info['level'])] = info
# the coarse levels of stage 2 (G1s, G2s) are recorded in its summary (not archived as files)
STAGE2 = {('A100', 'G1s'): 4646, ('C100', 'G1s'): 4708, ('A100', 'G2s'): 9132, ('C100', 'G2s'): 9202}
QUOTED = {('A100', 'G4s'): 35330, ('A100', 'G5s'): 68650, ('B100', 'G4s'): 35080, ('B100', 'G5s'): 68494,
          ('C100', 'G4s'): 35196, ('C100', 'G5s'): 68754, ('D100', 'G4s'): 33372, ('D100', 'G5s'): 65324,
          ('E100', 'G4s'): 155599, ('E100', 'G5s'): 302941, ('F100', 'G4s'): 155511, ('F100', 'G5s'): 303213,
          ('G100', 'G4s'): 231564, ('G100', 'G5s'): 452022, ('N4', 'G5s'): 39364, ('N2', 'G5s'): 19672,
          ('ref1', 'G5s'): 9879}
check(all(int(mesh[k]['triangles']) == v for k, v in QUOTED.items()), 'triangle counts quoted in the paper')
order = ['A100', 'A200', 'B100', 'B200', 'C100', 'C200', 'D100', 'D200', 'E100', 'F100', 'G100',
         'A100c', 'A100s', 'ref1', 'N2', 'N4', 'S1']
rows6 = []
for gname in order:
    lv = {lvl: mesh[(gname, lvl)] for (g2, lvl) in mesh if g2 == gname}
    any_info = next(iter(lv.values()))
    def cnt(level):
        if (gname, level) in STAGE2:
            return f'{STAGE2[(gname, level)]:,}'.replace(',', '\\,')
        return f"{int(lv[level]['triangles']):,}".replace(',', '\\,') if level in lv else '--'
    hw = any_info.get('hwall_nm'); hf = any_info.get('hfar_nm')
    err = max(abs(float(i['check']['solid_area_error_percent'])) for i in lv.values())
    rows6.append(f"{NAMES[gname]} & {float(any_info['Lx_nm']):.0f} & {len(any_info['pores'])} & "
                 f"{cnt('G1s')} & {cnt('G2s')} & {cnt('G4s')} & {cnt('G5s')} & {err:.4f}" + r' \\')
write('tabS6_meshes.tex', r"""\begin{table}[htbp]
\centering
\caption{Meshes of the pore arrangements (Section~\ref{M-sec:res_arrange} of the paper). Strip length $L_x$, number of pores
in the strip, triangle counts on the four levels, and the largest relative error of the solid area.
Target element sizes at the wall and far from it: G1s $2.00/10.0$~nm, G2s $1.40/7.00$~nm, G4s
$""" + f"{float(mesh[('A100','G4s')]['hwall_nm']):.2f}/{float(mesh[('A100','G4s')]['hfar_nm']):.2f}" + r"""$~nm, G5s $""" + f"{float(mesh[('A100','G5s')]['hwall_nm']):.2f}/{float(mesh[('A100','G5s')]['hfar_nm']):.2f}" + r"""$~nm; the median edge is $0.49$~nm at the walls and $2.50$~nm far from
them on G5s.}
\label{tab:S6}
\scriptsize\setlength{\tabcolsep}{4pt}
\begin{tabular}{lrrrrrrr}
\toprule
Structure & $L_x$ (nm) & Pores & G1s & G2s & G4s & G5s & Area error (\%)\\
\midrule
""" + '\n'.join(rows6) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
print('      G4s target sizes as recorded:', mesh[('A100', 'G4s')]['hwall_nm'], mesh[('A100', 'G4s')]['hfar_nm'])
print('ALL CHECKS PASSED')
