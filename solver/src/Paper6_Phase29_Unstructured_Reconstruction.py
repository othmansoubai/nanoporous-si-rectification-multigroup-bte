#!/usr/bin/env python3
"""Phase 29: conservative face-reconstructed, linear 4-group BTE pilot.

Adds a least-squares linear face reconstruction to Phase28's cell-centered
first-order upwind finite volume system. BOTH cells of each shared face use
one flux, so conservation is exact at the algebraic level.

NOT a positivity-preserving nonlinear limiter. At curved pore walls and ideal
contacts the baseline first-order boundary closure is retained (outgoing
contact extrapolation is reconstructed). This is an accuracy/stability pilot;
no global second-order or physically calibrated boundary claims are made.
"""
from __future__ import annotations
import csv, io, json, time, zipfile, hashlib, argparse
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16,structured_slab,geometry,solve as base_solve

def extended_geometry(nodes, triangles):
    geo=geometry(nodes,triangles)
    nds=np.asarray(nodes,float);tri=np.asarray(triangles,int)
    centers=geo['centers'];faces=[]
    for a,b,N in geo['faces']:
        N=np.asarray(N,float)
        if abs(N[0])<1e-14 and N[1]<0 and centers[a,1]<0.20 and centers[b,1]>0.80:
            # periodic seam: two partner faces need not share vertices
            bot=[];top=[]
            for c,nn,length,p,q in geo['boundaries']['bottom']:
                if c==a:bot.append((min(p[0],q[0]),max(p[0],q[0])))
            for c,nn,length,p,q in geo['boundaries']['top']:
                if c==b:top.append((min(p[0],q[0]),max(p[0],q[0])))
            ov=[(max(x0,y0),min(x1,y1)) for x0,x1 in bot for y0,y1 in top if min(x1,y1)-max(x0,y0)>1e-13]
            if not ov:raise ValueError('Periodic overlap missing')
            xmid=sum((lo+hi)*(hi-lo)/2 for lo,hi in ov)/sum(hi-lo for lo,hi in ov)
            mid_a=np.array([xmid,0.]);mid_b=np.array([xmid,1.])
            # periodic row b is copied below row a
            d_ab=centers[b]-centers[a]-np.array([0.,1.])
        else:
            shared=list(set(tri[a].tolist()) & set(tri[b].tolist()))
            if len(shared)!=2:raise ValueError(f'Unrecognized interior face {a},{b}')
            mid_a=mid_b=np.mean(nds[shared],axis=0)
            d_ab=centers[b]-centers[a]
        faces.append((a,b,N,mid_a,mid_b,d_ab))
    return geo,faces

def gradient_stencils(nc,faces):
    """Coordinate-aware weighted LS gradient stencils, including periodic wrap.
    Each stencil is a list of (cell ID, coeff_x, coeff_y) for grad U_c.
    Reconstruction is deactivated where 2D neighbor geometry is rank deficient.
    """
    nei=[[] for _ in range(nc)]
    for a,b,N,ma,mb,dr in faces:
        nei[a].append((b,dr));nei[b].append((a,-dr))
    stencils=[];condition=[]
    for c,nb in enumerate(nei):
        if len(nb)<2:
            stencils.append([]);condition.append(float('inf'));continue
        r=np.array([item[1] for item in nb]); weight=1/np.maximum(np.sum(r*r,axis=1),1e-24)
        gram=np.einsum('n,ni,nj->ij',weight,r,r)
        cond=np.linalg.cond(gram);condition.append(float(cond))
        if not np.isfinite(cond) or cond>1e9:
            stencils.append([]);continue
        grads=np.linalg.solve(gram, (r*weight[:,None]).T).T
        coeffs=defaultdict(lambda:np.zeros(2))
        for (other,rr),v in zip(nb,grads):coeffs[other]+=v
        coeffs[c]-=np.sum(grads,axis=0)
        stencils.append([(cell,float(v[0]),float(v[1])) for cell,v in coeffs.items()])
    return stencils,condition

def solve(nodes, triangles, mom, nd=8, theta=.6,L_um=.1, TL=.5,TR=-.5,
          return_fields=False,limiter=None):
    if nd%4:raise ValueError('nd must be divisible by 4')
    if not (0<=theta<=1):raise ValueError('theta must lie in [0,1]')
    geo,faces=extended_geometry(nodes,triangles)
    nc=geo['n_cells'];G=4;D=nd;stride=G*D+1
    stencil,conditions=gradient_stencils(nc,faces)
    center=geo['centers'];area=geo['area'];ang=(np.arange(D)+.5)*2*np.pi/D
    dirs=np.column_stack([np.cos(ang),np.sin(ang)]);w=np.full(D,1/D)
    cw=np.asarray(mom['W'],float);cw/=sum(cw)
    lam=np.asarray(mom['lam'],float)/(L_um*1e-6)
    if limiter is None: limiter=np.ones((nc,G,D),float)
    else:
        limiter=np.asarray(limiter,float)
        if limiter.shape!=(nc,G,D) or np.min(limiter)<0 or np.max(limiter)>1:
            raise ValueError('Invalid limiter shape or coefficients')
    rows=[];cols=[];vals=[];rhs=np.zeros(stride*nc)
    def ix(c,g,d):return stride*c+g*D+d
    def it(c):return stride*c+G*D
    def add(r,c,v):
        if abs(v)>1e-17:
            rows.append(r);cols.append(c);vals.append(float(v))
    for c in range(nc):
        for g in range(G):
            rate=area[c]/lam[g]
            for d in range(D):
                add(ix(c,g,d),ix(c,g,d),rate)
                add(ix(c,g,d),it(c),-rate)
        add(it(c),it(c),1.)
        for g in range(G):
            for d in range(D):add(it(c),ix(c,g,d),-cw[g]*w[d])
    # interior / periodically shared faces (ONE reconstructed flux; two residuals)
    for a,b,N,mid_a,mid_b,dr in faces:
        dot=dirs@N
        for d,flux in enumerate(dot):
            if abs(flux)<1e-15:continue
            up=a if flux>0 else b; mid=mid_a if flux>0 else mid_b
            disp=mid-center[up]
            for g in range(G):
                col=ix(up,g,d)
                add(ix(a,g,d),col,flux)
                add(ix(b,g,d),col,-flux)
                if theta:
                    for cc,gx,gy in stencil[up]:
                        val=theta*limiter[up,g,d]*flux*(gx*disp[0]+gy*disp[1])
                        add(ix(a,g,d),ix(cc,g,d),val)
                        add(ix(b,g,d),ix(cc,g,d),-val)
    # contacts: thermalized incoming; reconstruction of outgoing states only
    for side in ('left','right'):
        Tb=TL if side=='left' else TR
        for c,N,ln,p,q in geo['boundaries'][side]:
            dot=dirs@N;offset=.5*(p+q)-center[c]
            for d,flux in enumerate(dot):
                if abs(flux)<1e-15:continue
                for g in range(G):
                    if flux>0:
                        add(ix(c,g,d),ix(c,g,d),flux)
                        if theta:
                            for cc,gx,gy in stencil[c]:
                                add(ix(c,g,d),ix(cc,g,d),theta*limiter[c,g,d]*flux*(gx*offset[0]+gy*offset[1]))
                    else:rhs[ix(c,g,d)]-=flux*Tb
    # Linear, per-group energy-balanced pore-wall scattering as in Phase 28.
    for c,N,ln,p,q in geo['boundaries']['pore']:
        dot=dirs@N;out=np.flatnonzero(dot>1e-15);inn=np.flatnonzero(dot<-1e-15)
        capacity=float(np.sum(-w[inn]*dot[inn]))
        if not out.size or not inn.size or capacity<1e-15:
            raise ValueError('Degenerate wall quadrature')
        for g in range(G):
            for d in out:add(ix(c,g,int(d)),ix(c,g,int(d)),dot[d])
            for d in inn:
                for od in out:
                    add(ix(c,g,int(d)),ix(c,g,int(od)),dot[d]*w[od]*dot[od]/capacity)
    mat=coo_matrix((vals,(rows,cols)),shape=(nc*stride,nc*stride)).tocsr()
    t0=time.monotonic();sol=spsolve(mat,rhs);runtime=time.monotonic()-t0
    if not np.all(np.isfinite(sol)):raise ValueError('Non-finite solution')
    data=sol.reshape(nc,stride);field=data[:,:G*D].reshape(nc,G,D);T=data[:,-1]
    eq=float(np.max(np.abs(mat@sol-rhs)))
    coll=float(np.max(np.abs(np.sum(cw[None,:]*(field.mean(axis=2)-T[:,None]),axis=1))))
    minI=float(np.min(field));maxI=float(np.max(field))
    # Independent shared-face heat flux balance + contact heat flux
    contact_q={}
    for side in ('left','right'):
        curr=0.
        for c,N,ln,p,q in geo['boundaries'][side]:
            doto=dirs@N;off=(p+q)*.5-center[c]
            for g in range(G):
                for d,v in enumerate(doto):
                    I=TL if side=='left' else TR
                    if v>0:
                        I=field[c,g,d]
                        if theta:
                            I+=theta*limiter[c,g,d]*sum((gx*off[0]+gy*off[1])*field[cc,g,d] for cc,gx,gy in stencil[c])
                    curr+=mom['C'][g]*mom['v'][g]*w[d]*dirs[d,0]*I*ln
        contact_q[side]=float(curr)
    qc=(contact_q['left']+contact_q['right'])/2.
    fluxmis=abs(contact_q['left']-contact_q['right'])/max(abs(qc),1e-30)
    k=(qc*L_um*1e-6/(TL-TR)) if abs(TL-TR)>1e-14 else None
    result=dict(k_effective_W_mK=float(k) if k is not None else None,
        qleft_W_m2=contact_q['left'],qright_W_m2=contact_q['right'],
        flux_mismatch=float(fluxmis),equation_residual=eq,
        collision_temperature_residual_K=coll,
        T_min=float(T.min()),T_max=float(T.max()),I_min=minI,I_max=maxI,
        T_bounded=bool(T.min()>=min(TL,TR)-1e-5 and T.max()<=max(TL,TR)+1e-5),
        I_bounded=bool(minI>=min(TL,TR)-1e-5 and maxI<=max(TL,TR)+1e-5),
        cells=nc,nd=nd,theta=theta, solve_seconds=runtime,
        rank_deficient_cells=sum(not st for st in stencil),
        max_ls_condition=float(max(x for x in conditions if np.isfinite(x))) if any(np.isfinite(x) for x in conditions) else None,
        pore_faces=len(geo['boundaries']['pore']),limiter_min=float(limiter.min()),limiter_mean=float(limiter.mean()))
    if return_fields:return result,dict(I=field,T=T,centers=center,areas=area)
    return result

def frozen_barth_jespersen_limiter(nodes,triangles,baseline_fields,TL=.5,TR=-.5,
                                    safety=.95):
    """Freeze scalar gradient limiter from bounded Phase28 field.

    Limits reconstructed face states of the BASELINE intensity to the local
    neighbor extrema. NOT a proof of max principle for the corrected solve.
    """
    geo,faces=extended_geometry(nodes,triangles)
    stencils,_=gradient_stencils(geo['n_cells'],faces)
    U=baseline_fields['I'];nc,G,D=U.shape
    neigh=[{c} for c in range(nc)];ofs=[[] for _ in range(nc)]
    for a,b,N,ma,mb,dr in faces:
        neigh[a].add(b);neigh[b].add(a)
        ofs[a].append(ma-geo['centers'][a]);ofs[b].append(mb-geo['centers'][b])
    contact_values=[[] for _ in range(nc)]
    for side in ('left','right'):
        for c,N,ln,p,q in geo['boundaries'][side]:
            ofs[c].append((p+q)/2-geo['centers'][c]);
            contact_values[c].append(TL if side=='left' else TR)
    limiter=np.ones((nc,G,D))
    for c in range(nc):
        if not stencils[c] or not ofs[c]:continue
        neighbor_values=U[list(neigh[c])]
        local_min=neighbor_values.min(axis=0);local_max=neighbor_values.max(axis=0)
        if contact_values[c]:
            local_min=np.minimum(local_min,min(contact_values[c]));local_max=np.maximum(local_max,max(contact_values[c]))
        dx=np.array(ofs[c]);coeff=stencils[c]
        grad=np.zeros((G,D,2))
        for cc,gx,gy in coeff:
            grad[:,:,0]+=gx*U[cc];grad[:,:,1]+=gy*U[cc]
        delta=np.einsum('kgd,fg->kfd',grad,dx) if False else np.einsum('gdi,fi->fgd',grad,dx)
        v0=U[c][None,:,:];hi=np.maximum(local_max[None,:,:]-v0,0);lo=np.minimum(local_min[None,:,:]-v0,0)
        ratio=np.ones_like(delta)
        pos=delta>1e-14;neg=delta<-1e-14
        ratio[pos]=np.broadcast_to(hi,delta.shape)[pos]/delta[pos]
        ratio[neg]=np.broadcast_to(lo,delta.shape)[neg]/delta[neg]
        limiter[c]=safety*np.clip(np.min(ratio,axis=0),0,1)
    return limiter

def read_gmsh(archive, number):
    with zipfile.ZipFile(archive) as z:
        name=[x for x in z.namelist() if x.startswith(f'gmsh_circle_{number:02d}_') and x.endswith('_mesh_and_solution.npz')][0]
        zarr=np.load(io.BytesIO(z.read(name)));return zarr['nodes'],zarr['triangles']

def run_suite(phase16, phase27, outdir, full=False):
    """Controlled comparison. Unsafe stress cases are retained as rejected diagnostics."""
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    mom=load_phase16(phase16)
    records=[];execution_errors=[]
    cases=[('slab_8',None,8,8),('slab_12',None,12,8),('pore_01',1,None,8)]
    if full: cases += [('slab_16',None,16,8),('pore_02',2,None,8)]
    for name,gid,nx,nd in cases:
        nodes,tri=read_gmsh(phase27,gid) if gid is not None else structured_slab(nx)
        for label,theta in [('phase28_upwind',0.),('low_correction',.05),('strong_stress_test',.5)]:
            try:
                r=solve(nodes,tri,mom,nd=nd,theta=theta)
                r.update(case=name,scheme=label,angle_count=nd)
                r['conservation_pass']=bool(r['flux_mismatch']<1e-8 and r['equation_residual']<1e-7 and r['collision_temperature_residual_K']<1e-8)
                r['boundedness_pass']=bool(r['T_bounded'] and r['I_bounded'])
                r['accepted_numerical_control']=bool(r['conservation_pass'] and r['boundedness_pass'])
                print(name,label,'k',r['k_effective_W_mK'],
                      'conservation',r['conservation_pass'],
                      'bounded',r['boundedness_pass'],flush=True)
                records.append(r)
            except Exception as e:
                print('EXECUTION ERROR',name,label,repr(e),flush=True)
                execution_errors.append(dict(case=name,scheme=label,error=repr(e)))
            if records:
                with (out/'phase29_cases.csv').open('w',newline='') as ff:
                    wr=csv.DictWriter(ff,fieldnames=records[0].keys());wr.writeheader();wr.writerows(records)
    accepted=sum(r['accepted_numerical_control'] for r in records)
    rejected=[dict(case=r['case'],scheme=r['scheme'],I_min=r['I_min'],I_max=r['I_max'],k=r['k_effective_W_mK']) for r in records if not r['accepted_numerical_control']]
    summary={'phase':29,'scope':'Conservative face-linear least-squares reconstruction feasibility; eight directions, 300 K',
        'n_completed':len(records),'n_numerically_accepted':accepted,
        'n_rejected_for_numerical_checks':len(rejected),'rejected_results':rejected,
        'execution_errors':execution_errors,'completed_without_execution_errors':not execution_errors,
        'phase16_sha256':hashlib.sha256(Path(phase16).read_bytes()).hexdigest(),
        'phase27_sha256':hashlib.sha256(Path(phase27).read_bytes()).hexdigest(),
        'slab_8_direction_reference_W_mK':50.773173228567316,
        'limitations':['Stronger reconstruction develops angular-intensity overshoots around pores',
                       'Accepted 5% correction has not established higher-order mesh convergence',
                       'Full mesh convergence not demonstrated; optional finer cases computationally expensive',
                       'No positivity-preserving nonlinear limiter or FCT has been validated',
                       'Linear-response four-group isotropic 2D surrogate; diffuse walls only',
                       'A future bounded nonlinear/high-order scheme must be validated independently'],
        'status':'FEASIBILITY_ONLY_NOT_A_VALIDATED_HIGH_ORDER_SOLVER'}
    (out/'phase29_summary.json').write_text(json.dumps(summary,indent=2))
    zpath=out.parent/'paper6_phase29_unstructured_reconstruction_results.zip'
    with zipfile.ZipFile(zpath,'w',zipfile.ZIP_DEFLATED) as z:
        for p in out.iterdir():z.write(p,p.name)
    return summary,zpath

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase16');ap.add_argument('phase27');
    ap.add_argument('--outdir',default='phase29_results');ap.add_argument('--full',action='store_true')
    a=ap.parse_args();s,z=run_suite(a.phase16,a.phase27,a.outdir,a.full)
    print(json.dumps(s,indent=2));print(z)
    if s['execution_errors']:raise SystemExit(2)
