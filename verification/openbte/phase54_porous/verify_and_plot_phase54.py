#!/usr/bin/env python3
"""Phase 55: reproducible independent audit of user-produced Phase 54 ZIP.
Read-only; no solver is rerun. Requires numpy, matplotlib.
Usage: python verify_and_plot_phase54.py input.zip output_directory
"""
import argparse, csv, hashlib, io, json, math, re, zipfile
from pathlib import Path
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from matplotlib.colors import TwoSlopeNorm


def load_npz(z, prefix, name):
    a=np.load(io.BytesIO(z.read(prefix+name)), allow_pickle=False)
    return {k:a[k] for k in a.files}

def sha(data): return hashlib.sha256(data).hexdigest()


def main(zip_in, output_dir):
    out=Path(output_dir);(out/'figures').mkdir(parents=True,exist_ok=True);(out/'data').mkdir(parents=True,exist_ok=True)
    prefix='Paper6_Phase54_Porous_Benchmark_Results/'
    with zipfile.ZipFile(zip_in) as z:
        assert z.testzip() is None, 'ZIP CRC error'
        report=json.loads(z.read(prefix+'phase54_summary.json'))
        log=z.read(prefix+'phase54_run_stdout.txt').decode()
        patch=z.read(prefix+'source_patch/OpenBTE_3.0.16_groupwise_wall_only.py')
        orig=load_npz(z,prefix,'frozen_phase28_fields.npz')
        common=load_npz(z,prefix,'openbte_common_wall_fields.npz')
        matched=load_npz(z,prefix,'openbte_groupwise_wall_fields.npz')
    assert sha(patch)==report['patch']['groupwise_sha256'],'Source patch hash mismatch'
    for z in [orig,common,matched]:
        assert np.array_equal(z['triangles'],orig['triangles']), 'mismatched mesh triangles'
        assert np.array_equal(z['nodes_nm'],orig['nodes_nm']), 'mismatched mesh nodes'
    n=orig['nodes_nm'];tr=orig['triangles']; nv=n[tr]
    e1=nv[:,1]-nv[:,0]; e2=nv[:,2]-nv[:,0]
    area=.5*np.abs(e1[:,0]*e2[:,1]-e1[:,1]*e2[:,0])
    assert np.all(area>0)
    a=area.sum(); assert abs(a/10000-report['frozen_phase28']['total_solid_area']) < 1e-12
    Tf=orig['collision_temperature_K']; Tc=common['collision_temperature_K']; Tg=matched['collision_temperature_K']; delta=Tc-Tg
    assert Tf.shape==Tg.shape==Tc.shape==(len(tr),)
    d_Tmatch=np.max(np.abs(Tg-Tf)); assert np.isclose(d_Tmatch,report['matched_cross_code']['collision_temperature_Linf_K'],rtol=1e-6)
    kf=report['frozen_phase28']['k_effective_W_mK']; kg=report['openbte_groupwise_wall']['contact_kappa_W_mK']; kc=report['openbte_common_wall']['contact_kappa_W_mK']
    assert np.isclose(100*(kg/kf-1),report['matched_cross_code']['contact_difference_percent'],atol=1e-11)
    assert np.isclose(kc-kg, report['different_wall_physics']['native_common_minus_groupwise_kappa_W_mK'],atol=1e-12)
    flux_avg={mode:float(np.sum(area*data['flux_W_m2'][:,0])/a*100e-9) for mode,data in [('common',common),('groupwise',matched)]}
    assert np.isclose(flux_avg['common'],report['openbte_common_wall']['cell_average_kappa_W_mK'],atol=1e-10)
    assert np.isclose(flux_avg['groupwise'],report['openbte_groupwise_wall']['cell_average_kappa_W_mK'],atol=1e-10)
    iterations={}
    for key in ('openbte_common_wall','openbte_groupwise_wall'):
        m=re.search(r'RUN '+key+r'\s*(.*?)\s*CASE_RESULT '+key,log,re.S)
        assert m, f'Cannot find iteration log: {key}'
        lines=re.findall(r'Kappa \(BTE\):\s*([0-9E+.\-]+), Iterations\s+(\d+), Error\s+([0-9E+.\-]+)',m.group(1))
        assert lines
        iterations[key]={'count':len(lines),'final_iteration':int(lines[-1][1]),'final_temperature_norm_change':float(lines[-1][2]),'passed_requested_rtol_1e_minus_11':float(lines[-1][2])<=1e-11,'hit_iteration_cap':int(lines[-1][1])>=200}
    result={'source_archive':str(Path(zip_in).name),'scope':'linear 300 K, four group, 566-triangle porous, 1 K bias; no FCT, no nonlinear rectification','mesh_elements':int(len(tr)),'mesh_nodes':int(len(n)), 'solid_area_nm2':float(a),'actual_porosity_fraction':float(1-a/10000), 'input_k_values_W_mK':{'frozen_phase28':kf,'openbte_groupwise':kg,'openbte_common':kc},'cross_code':{'relative_contact_difference_percent':float(100*(kg/kf-1)),'T_Linf_K':float(d_Tmatch),'frozen_relative_contact_current_mismatch':float(report['frozen_phase28']['relative_contact_flux_mismatch']),'frozen_max_equation_residual':float(report['frozen_phase28']['max_equation_residual'])},'wall_model_difference':{'contact_delta_k_W_mK':float(kc-kg),'contact_relative_to_groupwise_percent':float(100*(kc/kg-1)),'temperature_Linf_K':float(np.max(np.abs(delta))),'temperature_area_rms_K':float(np.sqrt(np.sum(area*delta*delta)/a)),'temperature_area_mean_abs_K':float(np.sum(area*np.abs(delta))/a),'volume_flux_delta_k_W_mK':float(flux_avg['common']-flux_avg['groupwise'])},'contact_vs_cell_estimators':{},'iteration_logs':iterations,'interpretation':'Discretization/cross-code validation only; nonlinear/continuum accuracy not demonstrated'}
    for key,k in [('common',kc),('groupwise',kg)]:
        vol=flux_avg[key]
        result['contact_vs_cell_estimators'][key]={'contact_W_mK':float(k),'cell_average_W_mK':vol,'difference_W_mK':float(k-vol),'relative_to_cell_percent':float(100*(k/vol-1))}
    (out/'data'/'phase55_independently_verified_metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    with (out/'data'/'phase55_comparison.csv').open('w',newline='') as h:
        wr=csv.writer(h); wr.writerow(['configuration','contact_k_W_mK','volume_k_W_mK','T_min_K','T_max_K'])
        wr.writerow(['OpenBTE native common wall',kc,flux_avg['common'],Tc.min(),Tc.max()])
        wr.writerow(['OpenBTE groupwise wall',kg,flux_avg['groupwise'],Tg.min(),Tg.max()])
        wr.writerow(['Frozen Paper6 groupwise wall',kf,'',Tf.min(),Tf.max()])
    # Figure A: real geometry + saved temperature fields + their difference.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'savefig.pad_inches':.10})
    tri=Triangulation(n[:,0],n[:,1],tr)
    fig,ax=plt.subplots(2,2,figsize=(10,8.25),layout='constrained')
    ax=ax.flatten()
    ax[0].triplot(tri,lw=.25,color='#697884',alpha=.75)
    ax[0].set_title('(a) Shared Gmsh mesh · 566 triangles',loc='left',fontweight='bold')
    im1=ax[1].tripcolor(tri,facecolors=Tg,cmap='coolwarm',vmin=-.5,vmax=.5,shading='flat',rasterized=True)
    ax[1].set_title('(b) Groupwise wall · collision T',loc='left',fontweight='bold')
    im2=ax[2].tripcolor(tri,facecolors=Tc,cmap='coolwarm',vmin=-.5,vmax=.5,shading='flat',rasterized=True)
    ax[2].set_title('(c) Common wall · collision T',loc='left',fontweight='bold')
    md=1000*float(np.max(np.abs(delta)))
    im3=ax[3].tripcolor(tri,facecolors=1000*delta,cmap='PuOr_r',norm=TwoSlopeNorm(vmin=-md,vcenter=0,vmax=md),shading='flat',rasterized=True)
    ax[3].set_title('(d) Common - groupwise · difference',loc='left',fontweight='bold')
    for a0 in ax:
        a0.set_aspect('equal');a0.set_xlim(-52,52);a0.set_ylim(-52,52)
        a0.set_xlabel('x (nm)');a0.set_ylabel('y (nm)')
        a0.set_xticks([-50,-25,0,25,50]);a0.set_yticks([-50,-25,0,25,50])
    for i in [1,2]:
        cb=fig.colorbar(im1 if i==1 else im2,ax=ax[i],shrink=.8,pad=.015);cb.set_label('Temperature departure from 300 K (K)')
    cb=fig.colorbar(im3,ax=ax[3],shrink=.8,pad=.015);cb.set_label('Collision-temperature difference (mK)')
    fig.suptitle('Same-mesh porous BTE: diffuse-wall model comparison',fontweight='bold',fontsize=13)
    stem=out/'figures'/'Phase55_Actual_Porous_Mesh_and_Wall_Model_Fields'
    fig.savefig(str(stem)+'.png',dpi=210,facecolor='white');fig.savefig(str(stem)+'.pdf',facecolor='white');fig.savefig(str(stem)+'.svg',facecolor='white');plt.close(fig)
    # Figure B: both estimators and direct solver reproduction
    fig,ax=plt.subplots(figsize=(9.3,4.7),layout='constrained')
    xpos=np.array([0,1]);w=.29
    ax.bar(xpos-w/2,[kc,kg],width=w,label='Contact-current estimator',color='#284A72')
    ax.bar(xpos+w/2,[flux_avg['common'],flux_avg['groupwise']],width=w,label='Cell-averaged flux estimator',color='#E5A75F')
    ax.scatter([1-w/2],[kf],s=85,marker='x',zorder=3,c='black',label='Frozen Paper 6 contact current')
    for x,k in zip(xpos-w/2,[kc,kg]):ax.text(x,k+.16,f'{k:.3f}',ha='center',va='bottom',fontsize=8)
    for x,k in zip(xpos+w/2,[flux_avg['common'],flux_avg['groupwise']]):ax.text(x,k+.16,f'{k:.3f}',ha='center',va='bottom',fontsize=8)
    ax.set_xticks(xpos,['Native OpenBTE\ncommon diffuse wall','Matched OpenBTE / Paper 6\ngroupwise diffuse wall'])
    ax.set_ylim(0,48);ax.set_ylabel('Effective conductivity (W m$^{-1}$ K$^{-1}$)')
    ax.set_title('Same-mesh contact-current and cell-flux estimators',fontweight='bold')
    ax.legend(loc='upper right',fontsize=8,frameon=False)
    ax.text(.02,.97,f'Wall-model contrast, contact current: {kc-kg:+.4f} W/(m·K) ({100*(kc/kg-1):+.3f}%)',transform=ax.transAxes,va='top',fontsize=8,color='#555555')
    stem=out/'figures'/'Phase55_Contact_and_Cell_Flux_Comparison'
    fig.savefig(str(stem)+'.png',dpi=200,facecolor='white');fig.savefig(str(stem)+'.pdf',facecolor='white');fig.savefig(str(stem)+'.svg',facecolor='white');plt.close(fig)
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('zip_input');p.add_argument('output_dir');a=p.parse_args();main(a.zip_input,a.output_dir)
