#!/usr/bin/env python3
"""Reconstruct 300K four-group 1D linear reference and diagnostic figure locally."""
from pathlib import Path
import sys, csv, json, hashlib
import numpy as np
from phase52_1d_multigroup_reference import solve
ROOT=Path(__file__).resolve().parent.parent
IN=ROOT/'inputs'/'four_group_physical_moments_2D_EXPLORATORY.csv'
OUT=ROOT/'offline_checks';OUT.mkdir(exist_ok=True)
with IN.open() as fh:
    rows=[r for r in csv.DictReader(fh) if float(r['temperature_K'])==300]
assert len(rows)==4
N=8
xs=[12,24,48,96,192,384]
results=[]
for method,values in [('upwind',xs),('exact',[96,192,384,768,1536])]:
    for n in values:
        r=solve(rows,cells=n,n_phi=N,method=method)
        assert r['contact_mismatch_relative']<1e-8,r
        assert r['collision_closure_K']<1e-8,r
        results.append(r)
with (OUT/'phase52_offline_reference.json').open('w') as f:json.dump({
    'material_csv_sha256':hashlib.sha256(IN.read_bytes()).hexdigest(),
    'physics':'300 K; 100 nm; four Phase16 effective MFP groups; N=8 half-bin angles; ideal hot/cold; no pore',
    'benchmarks':results,
    'caveats':['independent 1D slab model, not third party software',
               'no finite-temperature rectification','exact characteristic refers to integration within each constant-source cell']
},f,indent=2)
with (OUT/'phase52_offline_reference.csv').open('w',newline='') as f:
    keys=['method','cells','kappa_left_W_mK','kappa_right_W_mK','contact_mismatch_relative','collision_closure_K','iterations']
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader()
    for r in results:w.writerow({k:r[k] for k in keys})
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','figure.facecolor':'white'})
fig,axes=plt.subplots(1,2,figsize=(10.8,4.2),gridspec_kw={'width_ratios':[1.35,1]},constrained_layout=True)
a=axes[0]
for method,style,color,label in [('upwind','o-','#275a80','First-order upwind'),('exact','s-','#bd634c','Characteristic integration')]:
    r=[v for v in results if v['method']==method]
    a.plot([100/v['cells'] for v in r],[v['kappa_right_W_mK'] for v in r],style,color=color,markersize=4.8,linewidth=1.9,label=label)
    a.set_xlim(0,9)
a.axhline(results[-1]['kappa_right_W_mK'],color='#4c555e',linestyle=(0,(3,2)),linewidth=1,label='Fine characteristic reference')
a.set_xlabel('One-dimensional cell width (nm)')
a.set_ylabel('Apparent conductivity (W m$^{-1}$ K$^{-1}$)')
a.set_title('(a) Numerical-resolution behavior',loc='left',fontweight='bold')
a.legend(loc='upper right',fontsize=8,frameon=False)
a.grid(alpha=.17)
b=axes[1]
r=results[-1]; ks=np.array(r['group_contact_kappa_W_mK'])
b.barh(np.arange(4),ks,color=['#1d5a80','#4a7fa0','#85acbd','#c6dbe0'])
b.set_yticks(np.arange(4),[f'Group {g}' for g in (1,2,3,4)])
b.invert_yaxis();b.set_xlabel('Contribution (W m$^{-1}$ K$^{-1}$)')
b.set_title('(b) Four-group slab contribution',loc='left',fontweight='bold')
b.grid(axis='x',alpha=.17);b.set_axisbelow(True)
for j,k in enumerate(ks):b.text(k+0.3,j,f'{k:.2f}',va='center',fontsize=9)
b.set_xlim(0,max(ks)*1.23)
fig.suptitle('Paper 6 · Phase 52 | 300 K independent slab reference',fontsize=14,fontweight='bold')
for ext in ['svg','png']:
    fig.savefig(ROOT/'figures'/f'Phase52_FourGroup_Independent_Slab_Reference.{ext}',dpi=260,bbox_inches='tight')
plt.close(fig)
print('Reference last 3',[(r['method'],r['cells'],r['kappa_right_W_mK']) for r in results[-3:]])
