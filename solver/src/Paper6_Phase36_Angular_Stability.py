#!/usr/bin/env python3
"""Phase 36: controlled angular FCT stability test; NO publication-quality rectification.

Starts from UNCONVERGED Phase 35B 16-angle checkpoints or converged 8-angle
checkpoints. Uses conservative, bounded Phase33 update with a separate
antidiffusive flux strength. Scale=0.15 is a NEW finite-mesh scheme; never
label outputs as the original full-strength Phase35B solver.
"""
from __future__ import annotations
import io, os, sys, json, csv, hashlib, zipfile, time, argparse
from pathlib import Path
import numpy as np
from Paper6_Phase31_Local_FCT_Prototype import build_mesh,local_correction
import Paper6_Phase33_Temperature_Dependent_FCT as source
from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16
from Paper6_Phase29_Unstructured_Reconstruction import read_gmsh
from Paper6_Phase34_Asymmetric_Pore_Control import shift_pore

CASES={
 'angular16_forward':(16,310.,290.),
 'angular16_reverse':(16,290.,310.),
 'grid342_forward':(8,310.,290.),
 'grid342_reverse':(8,290.,310.),
}

def build(phase16,phase27,nd):
    mat=source.Material(phase16);mom=load_phase16(phase16)
    nodes,tri=read_gmsh(phase27,2)
    nodes,_=shift_pore(nodes,tri,-.15)
    mesh=build_mesh(nodes,tri,mom,nd=nd)
    lam_all=np.stack([mat.props(t)[1] for t in mat.Ts]);lam_min=lam_all.min(axis=0)
    outgoing=np.zeros((mesh['nc'],nd))
    np.add.at(outgoing,mesh['fa'],np.maximum(mesh['dot'],0))
    np.add.at(outgoing,mesh['fb'],np.maximum(-mesh['dot'],0))
    for side in mesh['bd'].values():np.add.at(outgoing,side['cell'],np.abs(side['dot']))
    mesh['dt_max']=float((mesh['geo']['area'][:,None,None]/(outgoing[:,None,:]+mesh['geo']['area'][:,None,None]/(lam_min[None,:,None]/mesh['L']))*mesh['L']/mesh['v'][None,:,None]).min())
    return mat,mesh,nodes,tri

def expected_old_fingerprint(case,nd,TL,TR,nodes,tri,mat,mesh):
    ident={'case':case,'nd':nd,'TL':TL,'TR':TR,'cfl':.65,
           'cells':int(mesh['nc']),
           'geometry_sha256':hashlib.sha256(nodes.tobytes()+tri.tobytes()).hexdigest(),
           'material_sha256':hashlib.sha256(mat.C.tobytes()+mat.k.tobytes()+mat.v0.tobytes()).hexdigest()}
    return hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()

def step_scaled(state,mesh,mat,TL,TR,scale=.15,cfl=.65):
    # Phase33 advance calls source.local_correction by module name; install a
    # temporary scaled face-local version to avoid altering all other equations.
    original=source.local_correction
    def scaled(s,lo,m,dt,blo,bhi,scale=1.):
        return local_correction(s,lo,m,dt,blo,bhi,scale=scale_setting)
    scale_setting=scale
    try:
        source.local_correction=scaled
        return source.advance(state,mesh,mat,TL,TR,cfl=cfl)
    finally:
        source.local_correction=original

def run_case(phase16,phase27,phase35b,out_dir,case,scale=.15,
             max_extra=12000,seconds=160,chunk=250,cfl=.65,tol_update=1e-9,tol_flux=1e-6):
    assert case in CASES
    assert 0 <= scale<=1
    out_dir=Path(out_dir);out_dir.mkdir(parents=True,exist_ok=True)
    nd,TL,TR=CASES[case]
    mat,mesh,nodes,tri=build(phase16,phase27,nd)
    with zipfile.ZipFile(phase35b) as z:
        original_blob=z.read(f'{case}_checkpoint.npz')
        with np.load(io.BytesIO(original_blob),allow_pickle=False) as f:
            orig_state=f['state'].copy();orig_steps=int(f['iterations']);prior_id=str(f['fingerprint'].item())
    assert orig_state.shape==(mesh['nc'],4,nd),'Input state shape does not match mesh'
    assert prior_id==expected_old_fingerprint(case,nd,TL,TR,nodes,tri,mat,mesh),'Phase35B input fingerprint mismatch'
    prefix=f'phase36_{case}_scale{int(scale*1000):04d}'
    old_state_hash=hashlib.sha256(original_blob).hexdigest()
    ident={'case':case,'scale':scale,'cfl':cfl,'original_checkpoint_sha256':old_state_hash,
           'source':'Phase33 FCT face-local correction with revised scale'}
    fingerprint=hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()
    ckpt=out_dir/f'{prefix}_checkpoint.npz'
    if ckpt.exists():
        with np.load(ckpt,allow_pickle=False) as f:
            if str(f['fingerprint'].item())!=fingerprint:raise RuntimeError('Phase36 checkpoint provenance mismatch')
            state=f['state'].copy();n=int(f['additional_iterations'])
        print('Resumed',prefix,n,flush=True)
    else:state=orig_state;n=0
    history_file=out_dir/f'{prefix}_history.json'
    history=json.loads(history_file.read_text()) if history_file.exists() else []
    # Measure residual of the chosen scheme, not a cfl-scaled post-filtered update.
    t0=time.monotonic();converged=False;diag=None;mismatch=float('inf')
    while n < max_extra and time.monotonic()-t0 < seconds:
        for _ in range(min(chunk,max_extra-n)):
            state,diag=step_scaled(state,mesh,mat,TL,TR,scale=scale,cfl=cfl)
            n+=1
        J=source.current(mesh,state,mat,TL,TR)
        mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1.)
        t=mat.temperature(state.mean(axis=2),TL,TR)[0]
        lo,hi=sorted((TL,TR));blo=mat.props(lo)[0];bhi=mat.props(hi)[0]
        bound_error=max(0.,float(np.max(blo[None,:,None]-state)),float(np.max(state-bhi[None,:,None])))
        converged=(diag['max_update']<tol_update and mismatch<tol_flux
                   and bound_error<2e-8 and diag['collision_closure_rel']<1e-10
                   and diag['facewise_balance_error']<1e-10)
        rec={'additional_steps':n,'full_map_update':diag['max_update'],
             'contact_mismatch':mismatch,'collision_closure_rel':diag['collision_closure_rel'],
             'facewise_balance_error':diag['facewise_balance_error'],
             'bound_error':bound_error,'fraction_faces_limited':diag['limiter_fraction_below_1'],
             'elapsed_seconds_this_call':round(time.monotonic()-t0,3),'converged':converged}
        history.append(rec)
        tmp=ckpt.with_suffix('.partial.npz')
        np.savez_compressed(tmp,state=state,additional_iterations=n,fingerprint=fingerprint)
        tmp.replace(ckpt)
        history_file.write_text(json.dumps(history,indent=2))
        print(prefix,'additional_steps',n,'state_resid %.3e'%diag['max_update'],
              'flux %.3e'%mismatch,'steady',converged,flush=True)
        if converged:break
    J=source.current(mesh,state,mat,TL,TR)
    k=float(.5*(J['left']+J['right'])*mesh['L']/(TL-TR)) if converged else None
    result={'case':case,'nd':nd,'ntriangles':int(mesh['nc']),
            'correction_scale':scale,'method':'modified face-local FCT, NOT original Phase35B',
            'base_iterations':orig_steps,'additional_iterations':n,'converged':bool(converged),
            'k_W_mK':k,'Jleft_W_m2':J['left'],'Jright_W_m2':J['right'],
            'contact_mismatch':mismatch,'full_map_residual':diag['max_update'] if diag else None,
            'collision_closure_rel':diag['collision_closure_rel'] if diag else None,
            'max_bound_error':bound_error if diag else None,
            'face_balance_error':diag['facewise_balance_error'] if diag else None,
            'checkpoint_sha256':old_state_hash,'temperature_pair_K':[TL,TR],
            'disclaimer':'Convergence of modified scheme does not establish original full-FCT angular convergence.'}
    (out_dir/f'{prefix}_result.json').write_text(json.dumps(result,indent=2))
    return result

def export(out_dir,zip_path):
    out_dir=Path(out_dir)
    results=[json.loads(p.read_text()) for p in sorted(out_dir.glob('phase36_*_result.json'))]
    pairs=[]
    for nd,fw,rv in [(16,'angular16_forward','angular16_reverse'),(8,'grid342_forward','grid342_reverse')]:
        a=next((x for x in results if x['case']==fw),None)
        b=next((x for x in results if x['case']==rv),None)
        kf= a['k_W_mK'] if a else None;kr= b['k_W_mK'] if b else None
        s=100*(kf-kr)/max(abs(kf),abs(kr)) if kf is not None and kr is not None and a['correction_scale']==b['correction_scale'] else None
        pairs.append({'nd':nd,'correction_scale':a['correction_scale'] if a else None,
                      'forward_k_W_mK':kf,'reverse_k_W_mK':kr,'rectification_pct':s,
                      'fully_converged':s is not None})
    summary={'phase':36,'scope':'Numerical angular stability, controlled antidiffusion-strength sensitivity',
       'results':results,'pairs':pairs,
       'warning':'Comparing nd=8 and nd=16 valid only when same correction_scale and same geometry and convergence requirements; still mesh-morphed geometry.'}
    (out_dir/'phase36_summary.json').write_text(json.dumps(summary,indent=2))
    with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(out_dir.glob('*')):
            if p.is_file():z.write(p,p.name)
    return summary,Path(zip_path)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('phase16');p.add_argument('phase27');p.add_argument('phase35b')
    p.add_argument('--out',default='phase36_workout');p.add_argument('--case',choices=list(CASES),default='angular16_forward')
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--max-extra',type=int,default=12000)
    a=p.parse_args();r=run_case(a.phase16,a.phase27,a.phase35b,a.out,a.case,seconds=a.seconds,max_extra=a.max_extra)
    print(json.dumps(r,indent=2));summary,path=export(a.out,Path(a.out).parent/'paper6_phase36_stability_results.zip');print(path)
