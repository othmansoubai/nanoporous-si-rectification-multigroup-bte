#!/usr/bin/env python3
"""Phase 33, nonlinear-temperature material integration pilot.

Fixed 300 K 2D effective velocities; use Phase16 250-350 K C_g(T), k_g(T).
Define U_g(T)=integral_300^T C_g(s) ds and theta_g=U_g/C_g(300).
Lambda_g(T)=2*k_g(T)/(C_g(T)*v_g(300)), so the local diffusion
limit matches the measured modal bulk conductivity by construction.
Local collision temperature solves sum_g C0_g*v_g/Lambda_g(T)*
  (mean_d theta_g - U_g(T)/C0_g) =0; physical collision-energy conservation.

2D explicit conservative flux-limited transport with Gmsh diffuse pore;
not a validated spectral rough-wall or rectification prediction.
"""
from __future__ import annotations
import io, csv, json, hashlib, time, zipfile
from pathlib import Path
import numpy as np
from Paper6_Phase31_Local_FCT_Prototype import build_mesh, local_correction
from Paper6_Phase28_Gmsh_Linear_BTE import structured_slab,load_phase16
from Paper6_Phase29_Unstructured_Reconstruction import read_gmsh

class Material:
    def __init__(self,phase16):
        with zipfile.ZipFile(phase16) as z:
            rec=np.genfromtxt(io.StringIO(z.read('four_group_physical_moments_2D_EXPLORATORY.csv').decode()),delimiter=',',names=True)
        self.Ts=np.array(sorted(set(rec['temperature_K'])),float)
        assert np.array_equal(self.Ts,[250,275,300,325,350])
        rows=[np.sort(rec[rec['temperature_K']==t],order='group') for t in self.Ts]
        self.C=np.stack([r['C_J_m3K'] for r in rows])
        self.k=np.stack([r['kappa_x_W_mK'] for r in rows])
        self.v0=np.array(rows[2]['speed_eff_m_s'],float)
        self.C0=np.array(self.C[2],float)
        # Integrate piecewise-linear heat capacities exactly, anchored at 300 K.
        parts=.5*(self.C[1:]+self.C[:-1])*np.diff(self.Ts)[:,None]
        cum=np.vstack([np.zeros(4),np.cumsum(parts,axis=0)])
        self.U_at_knots=cum-cum[2]
        self.lam0=2*self.k[2]/(self.C0*self.v0)
    def props(self,T):
        T=np.asarray(T,float)
        if np.any((T<self.Ts[0]-1e-9)|(T>self.Ts[-1]+1e-9)):
            raise ValueError('Temperature exceeds AlmaBTE data range 250-350 K')
        ti=np.clip(T,self.Ts[0],self.Ts[-1]);j=np.clip(np.searchsorted(self.Ts,ti,side='right')-1,0,len(self.Ts)-2)
        d=ti-self.Ts[j];gap=self.Ts[j+1]-self.Ts[j]
        C=self.C[j]+d[...,None]*(self.C[j+1]-self.C[j])/gap[...,None]
        k=self.k[j]+d[...,None]*(self.k[j+1]-self.k[j])/gap[...,None]
        U=self.U_at_knots[j]+self.C[j]*d[...,None]+.5*(self.C[j+1]-self.C[j])/gap[...,None]*d[...,None]**2
        lam=2*k/(C*self.v0)
        return U/self.C0,lam,C,k
    def temperature(self,means,TL,TR):
        # Damped quasi-Newton with final conservative bisection only when needed.
        lo,hi=float(min(TL,TR)),float(max(TL,TR))
        w0=self.C0*self.v0/self.lam0
        temp=np.clip(300+np.sum(means*w0[None,:],axis=1)/np.sum(w0),lo,hi)
        for _ in range(10):
            eq,lam,C,_=self.props(temp)
            rate=self.C0*self.v0/lam
            F=np.sum((means-eq)*rate,axis=1)
            denom=np.sum(rate*C/self.C0,axis=1)
            temp=np.clip(temp+F/denom,lo,hi)
        eq,lam,_,_=self.props(temp)
        source=(means-eq)*self.C0[None,:]*self.v0[None,:]/lam
        mismatch=np.abs(source.sum(axis=1)) / np.maximum(np.sum(self.C0[None,:]*self.v0[None,:]/lam,axis=1)*max(abs(TL-TR),1.),1.)
        if np.max(mismatch)>1e-10:
            # Rare difficult cell: verified bracketed solution, not guessed temperature.
            lower=np.full_like(temp,lo);upper=np.full_like(temp,hi)
            for _ in range(40):
                t=.5*(lower+upper)
                e,l,_,_=self.props(t)
                ff=np.sum((means-e)*self.C0[None,:]*self.v0[None,:]/l,axis=1)
                lower=np.where(ff>0,t,lower);upper=np.where(ff>0,upper,t)
            temp=.5*(lower+upper)
            eq,lam,_,_=self.props(temp)
            source=(means-eq)*self.C0[None,:]*self.v0[None,:]/lam
            mismatch=np.abs(source.sum(axis=1)) / np.maximum(np.sum(self.C0[None,:]*self.v0[None,:]/lam,axis=1)*max(abs(TL-TR),1.),1.)
        return temp,eq,lam, float(mismatch.max())

def initialise(mesh,mat,TL,TR):
    x=mesh['geo']['centers'][:,0];field=mat.props(TL+(TR-TL)*x)[0]
    return np.broadcast_to(field[:,:,None],(mesh['nc'],4,mesh['nd'])).copy()

def advance(state,mesh,mat,TL,TR,cfl=.65):
    m=mesh;dt=cfl*m['dt_max'];a=m['fa'];b=m['fb'];D=m['nd'];area=m['geo']['area']
    mean=state.mean(axis=2)
    T,eq,lam,closure=mat.temperature(mean,TL,TR)
    div=np.zeros_like(state)
    up=state[m['up'],:,np.arange(D)[None,:]].transpose(0,2,1)
    faceflux=m['dot'][:,None,:]*up
    np.add.at(div,a,faceflux);np.add.at(div,b,-faceflux)
    for side in ('left','right'):
        bc=m['bd'][side];idx=bc['cell'];dot=bc['dot']
        if len(idx):
            eq_contact=mat.props(TL if side=='left' else TR)[0]
            val=np.where(dot[:,None,:]>0,state[idx],eq_contact[None,:,None])
            np.add.at(div,idx,dot[:,None,:]*val)
    pore=m['bd']['pore'];idx=pore['cell'];dot=pore['dot']
    if len(idx):
        outgoing=np.maximum(dot,0);incoming=np.maximum(-dot,0)
        cap=incoming.sum(axis=1)/D
        if (cap<=1e-14).any():raise RuntimeError('Zero incoming diffuse-wall quadrature')
        wallI=np.sum(state[idx]*outgoing[:,None,:]/D,axis=2)/cap[:,None]
        val=np.where(dot[:,None,:]>0,state[idx],wallI[:,:,None])
        np.add.at(div,idx,dot[:,None,:]*val)
    rhs=-div/area[:,None,None]-(state-eq[:,:,None])/(lam[:,:,None]/m['L'])
    low=state+dt*m['v'][None,:,None]/m['L']*rhs
    lo,hi=sorted([TL,TR]);boundlo=mat.props(lo)[0];boundhi=mat.props(hi)[0]
    if np.min(low-boundlo[None,:,None])<-2e-8 or np.max(low-boundhi[None,:,None])>2e-8:
        raise RuntimeError('Low-order predictor violated temperature-derived energy bounds: lowmin %.7g limmin %.7g lowmax %.7g limmax %.7g; collision residual %.3g' % (np.min(low-boundlo[None,:,None]),np.min(low),np.max(low-boundhi[None,:,None]),np.max(low),closure))
    corr,diag=local_correction(state,low,m,dt,boundlo[None,:,None],boundhi[None,:,None],scale=1.)
    if np.min(corr-boundlo[None,:,None])<-2e-8 or np.max(corr-boundhi[None,:,None])>2e-8:
        raise RuntimeError('FCT state violated energy bounds')
    diag.update(max_update=float(np.max(np.abs(corr-state))), collision_closure_rel=closure,
                local_temperature_min=float(T.min()),local_temperature_max=float(T.max()))
    return corr,diag

def current(mesh,state,mat,TL,TR):
    out={}
    for side in ('left','right'):
        bc=mesh['bd'][side];idx=bc['cell'];dot=bc['dot'];length=np.linalg.norm(
            np.array([x[1] for x in mesh['geo']['boundaries'][side]]),axis=1)
        eq=mat.props(TL if side=='left' else TR)[0]
        I=np.where(dot[:,None,:]>0,state[idx],eq[None,:,None])
        out[side]=float(np.sum(I*mesh['C'][None,:,None]*mesh['v'][None,:,None]
                         *mesh['dir'][:,0][None,None,:]*length[:,None,None]/mesh['nd']))
    return out

def solve_case(nodes,tri,mom,mat,TL,TR,nd=8,cfl=.65,chunk=200,maxsteps=10000,
               maxtime=100,save_dir=None,case='case',tol_update=1e-9,tol_flux=1e-6):
    mesh=build_mesh(nodes,tri,mom,nd=nd)
    # Stable CFL over the whole 250-350 K parameter range rather than at 300 K.
    lam_all=np.stack([mat.props(t)[1] for t in mat.Ts]);lam_min=lam_all.min(axis=0)
    outgoing=np.zeros((mesh['nc'],mesh['nd']))
    np.add.at(outgoing,mesh['fa'],np.maximum(mesh['dot'],0))
    np.add.at(outgoing,mesh['fb'],np.maximum(-mesh['dot'],0))
    for side in mesh['bd'].values():np.add.at(outgoing,side['cell'],np.abs(side['dot']))
    worst=mesh['geo']['area'][:,None,None]/(outgoing[:,None,:]+mesh['geo']['area'][:,None,None]/
                         (lam_min[None,:,None]/mesh['L'])) * mesh['L']/mesh['v'][None,:,None]
    mesh['dt_max']=float(worst.min())
    ident={'case':case,'nd':nd,'TL':TL,'TR':TR,'cfl':cfl,'cells':int(mesh['nc']),
           'geometry_sha256':hashlib.sha256(nodes.tobytes()+tri.tobytes()).hexdigest(),
           'material_sha256':hashlib.sha256(mat.C.tobytes()+mat.k.tobytes()+mat.v0.tobytes()).hexdigest()}
    fingerprint=hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()
    saved=Path(save_dir) if save_dir else None
    if saved:
        saved.mkdir(parents=True,exist_ok=True);checkpoint=saved/f'{case}_checkpoint.npz'
    else:checkpoint=None
    if checkpoint is not None and checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as a:
            if a['fingerprint'].item()!=fingerprint:raise ValueError('Checkpoint physics mismatch')
            state=a['state'].copy();n=int(a['iterations'])
        print('Resume',case,'step',n,flush=True)
    else:state=initialise(mesh,mat,TL,TR);n=0
    t0=time.monotonic();history=[];converged=False
    if TL==TR:
        diag={'max_update':0.,'collision_closure_rel':0.,'facewise_balance_error':0.}
        converged=True
    else:
        while n<maxsteps and time.monotonic()-t0 < maxtime:
            for _ in range(min(chunk,maxsteps-n)):
                state,diag=advance(state,mesh,mat,TL,TR,cfl=cfl)
                n+=1
            J=current(mesh,state,mat,TL,TR)
            mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1.)
            converged=diag['max_update']<tol_update and mismatch<tol_flux
            entry={'steps':n,'state_change':diag['max_update'],'contact_mismatch':mismatch,
                'closure_rel':diag['collision_closure_rel'],'facewise_error':diag['facewise_balance_error'],
                'elapsed_s':time.monotonic()-t0,'converged':converged}
            history.append(entry)
            if checkpoint is not None:
                tmp=checkpoint.with_suffix('.partial.npz')
                np.savez_compressed(tmp,state=state,iterations=n,fingerprint=fingerprint)
                tmp.replace(checkpoint)
                (saved/f'{case}_progress.json').write_text(json.dumps(entry,indent=2))
            print(case,n,'change',f"{diag['max_update']:.2e}",'flux',f'{mismatch:.2e}',
                  'closure',f"{diag['collision_closure_rel']:.2e}",'steady',converged,flush=True)
            if converged:break
    J=current(mesh,state,mat,TL,TR)
    mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1.)
    T,eq,lam,closure=mat.temperature(state.mean(axis=2),TL,TR)
    k_eff=float((J['left']+J['right'])*.5*mesh['L']/(TL-TR)) if converged and abs(TL-TR)>1e-14 else None
    result=dict(case=case,temperature_left_K=TL,temperature_right_K=TR,
        nd=nd,ntriangles=mesh['nc'],steps=n,converged=converged,k_W_mK=k_eff,
        Jleft_W_m2=J['left'],Jright_W_m2=J['right'],flux_mismatch=mismatch,
        state_change=diag['max_update'],collision_closure_rel=closure,
        min_temperature_K=float(T.min()),max_temperature_K=float(T.max()),
        min_state=float(state.min()),max_state=float(state.max()),
        face_balance_error=diag['facewise_balance_error'],elapsed_s=time.monotonic()-t0,
        comment='Nonlinear temperature-dependent four-group surrogate; diffuse wall; NOT spectral rectification')
    if saved:
        (saved/f'{case}_result.json').write_text(json.dumps(result,indent=2))
        (saved/f'{case}_history.json').write_text(json.dumps(history,indent=2))
    return result

if __name__=='__main__':
    import sys
    p16,p27=sys.argv[1:3]
    mat=Material(p16);mom=load_phase16(p16)
    for t in mat.Ts:
        eq,lam,C,k=mat.props(t)
        reconstructed=.5*C*mat.v0*lam
        print('bulk κ at',t,'reconstructed',reconstructed.sum(),'target',k.sum(),
             'rel err',max(abs(reconstructed-k)/k))
    out=Path('phase33_results');out.mkdir(exist_ok=True)
    for name,mid,left,right in [('slab_forward',0,310.,290.),('slab_reverse',0,290.,310.),
        ('center_pore_forward',1,310.,290.),('center_pore_reverse',1,290.,310.)]:
        nodes,tri=structured_slab(8) if mid==0 else read_gmsh(p27,mid)
        res=solve_case(nodes,tri,mom,mat,left,right,save_dir=out,case=name,maxtime=60)
        print(res)
