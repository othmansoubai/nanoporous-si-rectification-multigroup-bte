#!/usr/bin/env python3
"""Independent 1D characteristic and upwind 4-group BTE references, 300 K.
No OpenBTE dependency; no porous geometry or nonlinear temperature dependence.
"""
import numpy as np

def solve(groups,n_phi=8,length_nm=100.,cells=160,method='exact',tol=2e-12,maxiter=1200):
    if method not in ('exact','upwind') or n_phi%4: raise ValueError('bad method or N')
    kappa=np.array([float(g['kappa_x_W_mK']) for g in groups])
    lam=np.array([float(g['MFP_eff_nm']) for g in groups])
    W=np.array([float(g['collision_W_J_m3K_s']) for g in groups])
    weights=W/W.sum()
    theta=(np.arange(n_phi)+0.5)*2*np.pi/n_phi
    mu=np.cos(theta)
    h=length_nm/cells
    x=(np.arange(cells)+.5)*h
    T=.5-x/length_nm
    U=np.empty((4,n_phi,cells))
    left=np.empty((4,n_phi));right=np.empty_like(left)
    for iteration in range(1,maxiter+1):
        for g in range(4):
            for d,m in enumerate(mu):
                a=h/(lam[g]*abs(m))
                if method=='exact':
                    e=np.exp(-a);p=-np.expm1(-a); f=p/a
                else:
                    e=1/(1+a);p=1-e;f=p
                if m>0:
                    inc=.5;left[g,d]=inc
                    for j in range(cells):
                        U[g,d,j]=T[j]+(inc-T[j])*f if method=='exact' else e*inc+p*T[j]
                        inc=e*inc+p*T[j]
                    right[g,d]=inc
                else:
                    inc=-.5;right[g,d]=inc
                    for j in range(cells-1,-1,-1):
                        U[g,d,j]=T[j]+(inc-T[j])*f if method=='exact' else e*inc+p*T[j]
                        inc=e*inc+p*T[j]
                    left[g,d]=inc
        newT=np.einsum('g,gdc->c',weights,U)/n_phi
        update=float(np.max(np.abs(newT-T)))
        T=newT
        if update<tol:break
    else: raise RuntimeError(f'1D {method} iteration failed, update={update}')
    # After closure, one further angular sweep is used for contact fluxes
    for g in range(4):
        for d,m in enumerate(mu):
            a=h/(lam[g]*abs(m))
            if method=='exact':e=np.exp(-a);p=-np.expm1(-a)
            else: e=1/(1+a);p=1-e
            if m>0:
                inc=.5;left[g,d]=inc
                for j in range(cells):inc=e*inc+p*T[j]
                right[g,d]=inc
            else:
                inc=-.5;right[g,d]=inc
                for j in range(cells-1,-1,-1):inc=e*inc+p*T[j]
                left[g,d]=inc
    sig=(2*kappa[:,None]/lam[:,None]/n_phi)*mu[None,:]
    group_left=np.einsum('gn,gn->g',sig,left)*length_nm
    group_right=np.einsum('gn,gn->g',sig,right)*length_nm
    kL=float(np.sum(group_left));kR=float(np.sum(group_right))
    closure=float(np.max(np.abs(np.einsum('g,gdc->c',weights,U)/n_phi-T)))
    return {'method':method,'cells':cells,'n_phi':n_phi,'kappa_left_W_mK':kL,
            'kappa_right_W_mK':kR,'contact_mismatch_relative':abs(kL-kR)/max(abs(kL),abs(kR)),
            'group_contact_kappa_W_mK':group_right.tolist(),
            'collision_closure_K':closure,'iterations':iteration,'final_max_update_K':update,
            'bulk_discrete_W_mK':float(np.sum(kappa)),
            'temperature_extrema_K':[float(T.min()),float(T.max())]}
