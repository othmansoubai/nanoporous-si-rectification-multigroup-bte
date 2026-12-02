#!/usr/bin/env python3
"""Phase 31: *time-marching* conservative per-face FCT feasibility study.

Uses actual Phase16 300K four-group moments, Phase27 Gmsh pore meshes,
and Phase28 diffuse wall physics. Each explicit Euler step combines a
monotone first-order BTE predictor with locally limited antidiffusive fluxes
at shared interior and periodic faces. Contact and pore wall fluxes retain
first-order discretization, to isolate the facewise streaming correction.

This IS a local conservative FCT step, with a provable box-bound argument
for the accepted correction, GIVEN that the low-order predictor is bounded.
It is NOT a validated converged second-order steady BTE solver.
"""
from __future__ import annotations
import argparse, json, csv, time, hashlib, zipfile, warnings
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16, structured_slab
from Paper6_Phase29_Unstructured_Reconstruction import read_gmsh, extended_geometry, gradient_stencils


def build_mesh(nodes, tri, mom, nd=8, L_um=0.1):
    geo, faces = extended_geometry(nodes, tri)
    C=np.asarray(mom['C'],dtype=float)
    vel=np.asarray(mom['v'],dtype=float)
    lam=np.asarray(mom['lam'],dtype=float)/(L_um*1e-6)
    W=np.asarray(mom['W'],dtype=float);W=W/W.sum()
    nc=len(geo['area']);nf=len(faces); G=len(C);D=nd
    ang=(np.arange(D)+.5)*2*np.pi/D
    dirs=np.stack([np.cos(ang),np.sin(ang)],axis=1)
    f_a=np.array([f[0] for f in faces],dtype=int);f_b=np.array([f[1] for f in faces],dtype=int)
    norm=np.stack([f[2] for f in faces]);dot=norm @ dirs.T
    up=np.where(dot>0,f_a[:,None],f_b[:,None])
    midpoint_a=np.stack([f[3] for f in faces]);midpoint_b=np.stack([f[4] for f in faces]);
    centers=geo['centers'];mid=np.where((dot>0)[:,:,None],midpoint_a[:,None,:],midpoint_b[:,None,:]);
    displacement=mid-centers[up]
    stencils,_=gradient_stencils(nc,faces)
    rr=[];cc=[];xvals=[];yvals=[]
    for c,st in enumerate(stencils):
        for j,x,y in st:rr.append(c);cc.append(j);xvals.append(x);yvals.append(y)
    Gx=coo_matrix((xvals,(rr,cc)),shape=(nc,nc)).tocsr()
    Gy=coo_matrix((yvals,(rr,cc)),shape=(nc,nc)).tocsr()
    # Boundary tuples (cell, signed streaming N-dot-direction) for vectorized flux.
    bd={}
    for side in ('left','right','pore'):
        ent=geo['boundaries'][side]
        bd[side]={'cell':np.array([x[0] for x in ent],int),
                  'dot':np.stack([dirs@x[1] for x in ent]) if ent else np.zeros((0,D))}
    # Conservative sufficient CFL based on ALL absolute per-cell face strengths.
    outgoing=np.zeros((nc,D),float)
    np.add.at(outgoing,f_a,np.maximum(dot,0))
    np.add.at(outgoing,f_b,np.maximum(-dot,0))
    for side in bd.values():
        np.add.at(outgoing,side['cell'],np.abs(side['dot']))
    a=geo['area']
    dt_max=np.min((a[:,None,None]/(outgoing[:,None,:]+a[:,None,None]/lam[None,:,None]))
                  * (L_um*1e-6)/vel[None,:,None])
    if not np.isfinite(dt_max) or dt_max<=0:raise ValueError('Bad CFL')
    return dict(geo=geo,faces=faces,nc=nc,nf=nf,nd=D,ng=G,C=C,v=vel,lam=lam,W=W,dir=dirs,
                fa=f_a,fb=f_b,dot=dot,up=up,disp=displacement,bd=bd,Gx=Gx,Gy=Gy,
                dt_max=float(dt_max),L=L_um*1e-6)


def predictor(state, mesh, TL,TR, dt):
    m=mesh;nc=m['nc'];C=m['C'];v=m['v'];lam=m['lam'];
    ff=m['dot'];a=m['fa'];b=m['fb'];D=m['nd'];ng=m['ng'];area=m['geo']['area']
    div=np.zeros_like(state)
    # Conservative shared-face upwind flux.
    i_up=state[m['up'],:,np.arange(D)[None,:]].transpose(0,2,1)
    flux=ff[:,None,:]*i_up
    np.add.at(div,a,flux);np.add.at(div,b,-flux)
    # Thermalized reservoirs and zero-net-flux diffusely reflecting pore.
    for side in ('left','right'):
        bc=m['bd'][side];c=bc['cell'];sd=bc['dot'];
        if not len(c):continue
        val=np.where(sd[:,None,:]>0,state[c], TL if side=='left' else TR)
        np.add.at(div,c,sd[:,None,:]*val)
    pore=m['bd']['pore'];c=pore['cell'];sd=pore['dot'];
    if len(c):
        outgoing=np.maximum(sd,0)
        incoming=np.maximum(-sd,0)
        cap=incoming.sum(axis=1)/D
        if np.any(cap<1e-14):raise RuntimeError('Degenerate diffuse wall angular quadrature')
        qout=np.sum(state[c]*outgoing[:,None,:]/D,axis=2)
        wallI=qout/cap[:,None]
        val=np.where(sd[:,None,:]>0,state[c],wallI[:,:,None]);
        np.add.at(div,c,sd[:,None,:]*val)
    T=np.einsum('g,cg->c',m['W'],state.mean(axis=2))
    rhs=-div/area[:,None,None]-(state-T[:,None,None])/lam[None,:,None]
    low=state + dt*v[None,:,None]/m['L']*rhs
    return low,div,T


def local_correction(state, low, mesh, dt,lower,upper,scale=1.0):
    m=mesh;nc=m['nc'];G=m['ng'];D=m['nd'];nf=m['nf']
    gX=(m['Gx']@state.reshape(nc,-1)).reshape(nc,G,D)
    gY=(m['Gy']@state.reshape(nc,-1)).reshape(nc,G,D)
    up=m['up'];ds=m['disp']; dot=m['dot']
    grad_x=gX[up,:,np.arange(D)[None,:]].transpose(0,2,1)
    grad_y=gY[up,:,np.arange(D)[None,:]].transpose(0,2,1)
    antidiff=scale*dot[:,None,:]*(ds[:,:,0][:,None,:]*grad_x+ds[:,:,1][:,None,:]*grad_y)
    # Contributions to the *extensive pseudo-time* update in each group/direction.
    # Mass units = area * L / (dt*v_g). Pair transfers are +/- F, exact.
    mass=m['geo']['area'][:,None,None]*m['L']/(dt*m['v'][None,:,None]);
    pplus=np.zeros_like(low);pminus=np.zeros_like(low)
    plus=np.maximum(antidiff,0);minus=np.maximum(-antidiff,0)
    # Flux +F moves intensity from cell a to b; -F opposite.
    np.add.at(pminus,m['fa'],plus)
    np.add.at(pplus,m['fb'],plus)
    np.add.at(pplus,m['fa'],minus)
    np.add.at(pminus,m['fb'],minus)
    allowed_plus=np.maximum(0,(upper-low))*mass
    allowed_minus=np.maximum(0,(low-lower))*mass
    ratio_plus=np.minimum(1,allowed_plus/np.maximum(pplus,1e-100))
    ratio_minus=np.minimum(1,allowed_minus/np.maximum(pminus,1e-100))
    limiter=np.where(antidiff>=0,
      np.minimum(ratio_minus[m['fa']],ratio_plus[m['fb']]),
      np.minimum(ratio_plus[m['fa']],ratio_minus[m['fb']]))
    corrected_flux=limiter*antidiff
    corr=np.zeros_like(low)
    np.add.at(corr,m['fa'],-corrected_flux)
    np.add.at(corr,m['fb'],corrected_flux)
    new=low+corr/np.broadcast_to(mass,(nc,G,D))
    # Per-group, per-direction integral correction must be exactly zero.
    conservation=np.sum(corr,axis=0)
    scale_norm=max(1.0,float(np.max(np.sum(np.abs(antidiff),axis=0))))
    conservation_error=float(np.max(np.abs(conservation))/scale_norm)
    return new,dict(limiter_min=float(limiter.min()),limiter_mean=float(limiter.mean()),
                    limiter_fraction_below_1=float(np.mean(limiter<1-1e-12)),
                    raw_antidiffusive_L1=float(np.sum(np.abs(antidiff))),
                    limited_antidiffusive_L1=float(np.sum(np.abs(corrected_flux))),
                    facewise_balance_error=conservation_error,
                    corrected_state_min=float(new.min()),corrected_state_max=float(new.max()))


def step(state,mesh,TL=.5,TR=-.5,cfl=0.65,fct=True,scale=1.0):
    dt=cfl*mesh['dt_max'];lower=min(TL,TR);upper=max(TL,TR)
    lo,div,T=predictor(state,mesh,TL,TR,dt)
    if lo.min()<lower-1e-9 or lo.max()>upper+1e-9:
        raise RuntimeError(f'Low-order predictor violated positivity: [{lo.min()},{lo.max()}]')
    if fct:
        result,diag=local_correction(state,lo,mesh,dt,lower,upper,scale=scale)
    else:
        result=lo;diag=dict(limiter_min=0.,limiter_mean=0.,limiter_fraction_below_1=1.,
            raw_antidiffusive_L1=0.,limited_antidiffusive_L1=0.,facewise_balance_error=0.,
            corrected_state_min=float(lo.min()),corrected_state_max=float(lo.max()))
    if result.min()<lower-1e-9 or result.max()>upper+1e-9:
        raise RuntimeError('FCT corrected update violated global bounds')
    diag['max_step_state_change']=float(np.max(np.abs(result-state)))
    diag['dt_seconds']=dt
    return result,diag


def contact_current(mesh,state,TL,TR):
    curr={}
    for side in ('left','right'):
        bc=mesh['bd'][side];c=bc['cell'];dot=bc['dot'];
        if not len(c):curr[side]=0;continue
        intensity=np.where(dot[:,None,:]>0,state[c],TL if side=='left' else TR)
        # Normal to +x contact flux; contact area in dimensionless domain.
        lengths=np.abs(dot[:,0]/mesh['dir'][0,0]) if False else None
        # recover boundary length from stored N-dot vectors
        length=np.linalg.norm(np.array([x[1] for x in mesh['geo']['boundaries'][side]]),axis=1)
        # x-component + physical material prefactor
        cur=np.sum(intensity * (mesh['C']*mesh['v'])[None,:,None]
              *mesh['dir'][:,0][None,None,:]/mesh['nd'] *length[:,None,None])
        curr[side]=float(cur)
    return curr


def run_one(nodes,tri,mom,name,nd=8,cfl=.65,nsteps=150,seed=2026,TL=.5,TR=-.5,
            correction_scale=1.0):
    mesh=build_mesh(nodes,tri,mom,nd=nd)
    rng=np.random.default_rng(seed)
    # Highly non-smooth random state is a stress test for the local correction.
    random_state=rng.uniform(min(TL,TR),max(TL,TR),(mesh['nc'],mesh['ng'],mesh['nd']))
    random_low,random_diag=step(random_state,mesh,TL,TR,cfl=cfl,scale=correction_scale)
    # Initialize with physical reservoir temperature profile, no invented steady result.
    xx=mesh['geo']['centers'][:,0]
    field=(TL+(TR-TL)*xx)[:,None,None]*np.ones((1,mesh['ng'],mesh['nd']))
    history=[];start=time.monotonic()
    for i in range(nsteps):
        next_state,diag=step(field,mesh,TL,TR,cfl=cfl,scale=correction_scale)
        if i in (0,1,2,9,24,49,99,nsteps-1):
            history.append(dict(step=i+1,min_I=float(next_state.min()),max_I=float(next_state.max()),
                max_update=diag['max_step_state_change'],limiter_mean=diag['limiter_mean'],
                fraction_limited=diag['limiter_fraction_below_1'],balance=diag['facewise_balance_error']))
        field=next_state
    J=contact_current(mesh,field,TL,TR)
    mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1.)
    k=(J['left']+J['right'])*.5*mesh['L']/(TL-TR) if abs(TL-TR)>1e-15 else None
    steady=bool(diag['max_step_state_change']<1e-9 and mismatch<1e-6)
    result=dict(case=name,cells=mesh['nc'],nsteps=nsteps,cfl=cfl,dt_seconds=diag['dt_seconds'],
       total_pseudotime_ns=float(nsteps*diag['dt_seconds']*1e9),
       stress_input_min=float(random_state.min()),stress_input_max=float(random_state.max()),
       stress_output_min=float(random_low.min()),stress_output_max=float(random_low.max()),
       maximum_stress_facewise_conservation_error=random_diag['facewise_balance_error'],
       max_state_change_last=diag['max_step_state_change'],I_min=float(field.min()),I_max=float(field.max()),
       fraction_limited_last=diag['limiter_fraction_below_1'],
       average_face_limiter_last=diag['limiter_mean'],
       contact_flux_mismatch=float(mismatch),
       steady_state_converged=steady,
       k_diagnostic_W_mK=float(k) if steady and k is not None else None,
       k_is_steady_prediction=steady,
       runtime_seconds=time.monotonic()-start,
       status='FACE_LOCAL_FCT_PROTOTYPE; MESH_CONVERGENCE_NOT_ESTABLISHED')
    return result,history


def study(phase16,phase27,outdir,full=False):
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    mom=load_phase16(phase16)
    # Quick includes two resolved steady pore runs plus equilibrium.
    cases=[('slab_8',None,8,4000),('pore_178',1,None,5000),
           ('pore_178_reversed',1,None,5000),('pore_178_equilibrium',1,None,12)]
    if full:
        cases.extend([('pore_342',2,None,7500),('pore_645_transient_ONLY',3,None,350)])
    results=[];errors=[];histories={};ts=time.monotonic()
    for name,mid,n,steps in cases:
        try:
            nodes,tri=read_gmsh(phase27,mid) if mid else structured_slab(n)
            TL,TR=(-.5,.5) if name.endswith('reversed') else ((0.,0.) if name.endswith('equilibrium') else (.5,-.5))
            r,h=run_one(nodes,tri,mom,name,nd=8,nsteps=steps,TL=TL,TR=TR)
            r['numerical_pass']=bool(r['I_min']>=min(TL,TR)-1e-9 and r['I_max']<=max(TL,TR)+1e-9
                and r['maximum_stress_facewise_conservation_error']<1e-12)
            results.append(r);histories[name]=h
            print(name,'cells',r['cells'],'numerical_pass',r['numerical_pass'],
                  'steady',r['steady_state_converged'], 'k',r['k_diagnostic_W_mK'],'time',round(r['runtime_seconds'],1),flush=True)
        except Exception as e:
            errors.append({'case':name,'error':repr(e)})
            print('ERROR',name,repr(e),flush=True)
        (out/'phase31_cases.json').write_text(json.dumps(results,indent=2))
        (out/'phase31_errors.json').write_text(json.dumps(errors,indent=2))
        (out/'phase31_histories.json').write_text(json.dumps(histories,indent=2))
    # Short one-step randomized-state tests for every Gmsh mesh, including the
    # finest 1,656-triangle one. These do NOT imply a steady BTE solution.
    stress=[]
    for mid in range(1,6):
        nodes,tri=read_gmsh(phase27,mid)
        for nd in (8,16):
            try:
                mesh=build_mesh(nodes,tri,mom,nd=nd)
                rng=np.random.default_rng(1300+17*mid+nd)
                u=rng.uniform(-.5,.5,(mesh['nc'],4,nd))
                corrected,diagnostic=step(u,mesh,TL=.5,TR=-.5,cfl=.65)
                stress.append(dict(mesh_index=mid,cells=mesh['nc'],directions=nd,
                  bounded=bool(corrected.min()>=-.5-1e-10 and corrected.max()<=.5+1e-10),
                  conservation=bool(diagnostic['facewise_balance_error']<1e-12),
                  min_I=float(corrected.min()),max_I=float(corrected.max()),
                  limiter_mean=diagnostic['limiter_mean'],
                  fraction_limited=diagnostic['limiter_fraction_below_1'],
                  facewise_balance_error=diagnostic['facewise_balance_error']))
            except Exception as e:
                errors.append({'case':f'stress_mesh{mid}_nd{nd}','error':repr(e)})
    (out/'phase31_one_step_stress.json').write_text(json.dumps(stress,indent=2))
    if stress:
        with (out/'phase31_one_step_stress.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=stress[0].keys());w.writeheader();w.writerows(stress)
    if results:
        with (out/'phase31_cases.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
    summary=dict(phase=31,scope='Local conservative explicit face-FCT; preliminary converged fixed-property steady cases and transient stress tests; not a validated high-order solver',
      n_cases=len(results),n_pass=sum(r['numerical_pass'] for r in results),errors=errors,
      n_steady=sum(r['steady_state_converged'] for r in results),
      n_one_step_stress=len(stress),n_one_step_stress_pass=sum(z['bounded'] and z['conservation'] for z in stress),
      elapsed_seconds=time.monotonic()-ts,
      phase16_sha256=hashlib.sha256(Path(phase16).read_bytes()).hexdigest(),
      phase27_sha256=hashlib.sha256(Path(phase27).read_bytes()).hexdigest(),
      limitations=['Only steady-state-converged cases have a diagnostic conductivity; numerical mesh convergence is not established',
       'Explicit global CFL may be slow on smallest Gmsh triangles',
       'Pore and contact boundary streaming use first-order treatment',
       'Only four-group 300 K 2D isotropic surrogate; no spectral pore specularity',
       'No nonlinear rectification; facewise FCT is a time-marching algorithm and global higher-order accuracy is unproven'])
    (out/'phase31_summary.json').write_text(json.dumps(summary,indent=2))
    zpath=out.parent/'paper6_phase31_local_FCT_results.zip'
    with zipfile.ZipFile(zpath,'w',zipfile.ZIP_DEFLATED) as z:
        for p in out.glob('*'):z.write(p,p.name)
    return summary,zpath

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase16');p.add_argument('phase27');p.add_argument('--outdir',default='phase31_results');p.add_argument('--full',action='store_true')
    a=p.parse_args();print(json.dumps(study(a.phase16,a.phase27,a.outdir,a.full)[0],indent=2))
