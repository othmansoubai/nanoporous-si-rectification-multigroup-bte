#!/usr/bin/env python3
"""Phase 28: conservative cell-centered four-group linear BTE on Gmsh triangles.

Scope: deterministic, linearized 2D isotropic surrogate at 300 K, first-order
upwind cell-centroid streaming, diffuse pore walls, periodic top/bottom,
ideal diffuse thermalized reservoirs at left/right. No nonlinear rectification,
no spectral wall roughness, and no claim of spatial convergence.

Every face uses a single shared directed upwind numerical flux. The within-group
Lambert wall condition conserves each group's energy weighted angular flux.
Collision temperature enforces sum_g W_g (<I_g> - T) = 0 in every cell.
"""
from __future__ import annotations
import io, csv, json, argparse, pathlib, time, zipfile, math, hashlib
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def load_phase16(path):
    with zipfile.ZipFile(path) as z:
        data=np.genfromtxt(io.StringIO(z.read('four_group_physical_moments_2D_EXPLORATORY.csv').decode()),delimiter=',',names=True,encoding='utf8')
    a=np.sort(data[data['temperature_K']==300],order='group')
    if len(a)!=4 or list(a['group']) != [1,2,3,4]:
        raise ValueError('Expected exactly four Phase16 groups at 300 K')
    return {'C':np.asarray(a['C_J_m3K'],float),'v':np.asarray(a['speed_eff_m_s'],float),
            'W':np.asarray(a['collision_W_J_m3K_s'],float),
            'lam':np.asarray(a['MFP_eff_nm'],float)*1e-9,
            'k':np.asarray(a['kappa_x_W_mK'],float)}


def structured_slab(nx,ny=None,skew=0.):
    if ny is None:ny=nx
    nodes=np.array([(i/nx,j/ny) for j in range(ny+1) for i in range(nx+1)],float)
    if skew:
        x,y=nodes.T;nodes[:,1]+=skew*np.sin(np.pi*x)*np.sin(np.pi*y)
    tri=[]
    for j in range(ny):
        for i in range(nx):
            a=j*(nx+1)+i;b=a+1;c=a+(nx+1);d=c+1
            if (i+j)%2:tri.extend(((a,b,c),(b,d,c)))
            else:tri.extend(((a,b,d),(a,d,c)))
    return nodes,np.asarray(tri,int)


def geometry(nodes,triangles,tol=1e-8):
    nodes=np.asarray(nodes,float);triangles=np.asarray(triangles,int)
    cell_nodes=nodes[triangles];centers=cell_nodes.mean(axis=1)
    vec1=cell_nodes[:,1]-cell_nodes[:,0]
    vec2=cell_nodes[:,2]-cell_nodes[:,0]
    area=0.5*np.abs(vec1[:,0]*vec2[:,1]-vec1[:,1]*vec2[:,0])
    if np.min(area)<1e-15:raise ValueError('Degenerate triangle')
    conn=defaultdict(list)
    for c,t in enumerate(triangles):
        for ia,ib in ((0,1),(1,2),(2,0)):
            aa,bb=int(t[ia]),int(t[ib]); key=tuple(sorted((aa,bb)))
            p=nodes[aa];q=nodes[bb];tang=q-p
            L=float(np.linalg.norm(tang));N=np.array([tang[1],-tang[0]])
            if np.dot(N,(p+q)/2-centers[c])<0:N=-N
            if np.dot(N,(p+q)/2-centers[c]) <=-1e-10:raise ValueError('Normal not outward')
            conn[key].append((c,N,L,p,q))
    faces=[]; bc={'left':[],'right':[],'bottom':[],'top':[],'pore':[]}
    for key,adj in conn.items():
        if len(adj)==2:
            a,Na,L,_,_=adj[0];b,Nb,L2,_,_=adj[1]
            if np.linalg.norm(Na+Nb)>1e-9:raise ValueError('Internal normal mismatch')
            faces.append((a,b,Na));continue
        if len(adj)!=1:raise ValueError('Nonmanifold edge')
        c,N,L,p,q=adj[0];xs=(p[0],q[0]);ys=(p[1],q[1])
        if max(abs(xs[0]),abs(xs[1]))<tol:side='left'
        elif max(abs(xs[0]-1),abs(xs[1]-1))<tol:side='right'
        elif max(abs(ys[0]),abs(ys[1]))<tol:side='bottom'
        elif max(abs(ys[0]-1),abs(ys[1]-1))<tol:side='top'
        else:side='pore'
        bc[side].append((c,N,L,p,q))
    # Flux-unique, conservative nonmatching periodic seam y=0 -> y=1.
    bottom=sorted([(min(p[0],q[0]),max(p[0],q[0]),c) for c,N,L,p,q in bc['bottom']])
    top=sorted([(min(p[0],q[0]),max(p[0],q[0]),c) for c,N,L,p,q in bc['top']])
    if bottom and top:
        i=j=0;span=0.
        while i<len(bottom) and j<len(top):
            x0,x1,a=bottom[i];y0,y1,b=top[j]
            overlap=max(0.,min(x1,y1)-max(x0,y0))
            if overlap>1e-13:
                faces.append((a,b,np.array([0.,-overlap])));span+=overlap
            if x1<=y1+1e-12:i+=1
            if y1<=x1+1e-12:j+=1
        if abs(span-1)>1e-8:raise ValueError(f'Periodic seam lost length {span}')
    elif bottom or top:raise ValueError('Missing periodic partner')
    for side in ('left','right'):
        aperture=sum(z[2] for z in bc[side])
        if abs(aperture-1)>1e-8:raise ValueError(f'Contact {side} length wrong: {aperture}')
    pore_len=sum(z[2] for z in bc['pore'])
    return {'centers':centers,'area':area,'faces':faces,'boundaries':bc,
            'total_solid_area':float(area.sum()),'perimeter_pore':pore_len,
            'n_cells':len(area),'n_internal_periodic_faces':len(faces),
            'n_wall_faces':len(bc['pore'])}


def solve(nodes,triangles,mom,nd=8,L_um=.1,TL=.5,TR=-.5,return_fields=False):
    if nd%4:raise ValueError('nd must be divisible by 4')
    geom=geometry(nodes,triangles);nc=geom['n_cells'];G=4;D=nd
    theta=2*np.pi*(np.arange(D)+.5)/D
    u=np.column_stack([np.cos(theta),np.sin(theta)]); w=np.ones(D)/D
    A=geom['area'];ll=np.asarray(mom['lam'])/(L_um*1e-6)
    CW=np.asarray(mom['W'])/sum(mom['W'])
    m=G*D+1; nvar=nc*m
    rr=[];cc=[];vv=[];rhs=np.zeros(nvar)
    def idx(c,g,d):return c*m+g*D+d
    def iT(c):return c*m+G*D
    def add(r,c,v):
        if abs(v)>1e-17:rr.append(r);cc.append(c);vv.append(float(v))
    for c in range(nc):
        for g in range(G):
            coef=A[c]/ll[g]
            for d in range(D):
                row=idx(c,g,d);add(row,row,coef);add(row,iT(c),-coef)
        add(iT(c),iT(c),1.)
        for g in range(G):
            for d in range(D):add(iT(c),idx(c,g,d),-CW[g]*w[d])
    # A face shared by two adjacent triangles (or paired periodic cells)
    # gets an identical and opposite contribution to BOTH cell balances.
    for a,b,N in geom['faces']:
        dot=u@N
        for d,val in enumerate(dot):
            if abs(val)<1e-15:continue
            upstream=a if val>0 else b
            for g in range(G):
                add(idx(a,g,d),idx(upstream,g,d),val)
                add(idx(b,g,d),idx(upstream,g,d),-val)
    for side in ('left','right'):
        Tb=TL if side=='left' else TR
        for c,N,L,p,q in geom['boundaries'][side]:
            dot=u@N
            for d,val in enumerate(dot):
                if abs(val)<1e-15:continue
                for g in range(G):
                    if val>0:add(idx(c,g,d),idx(c,g,d),val)
                    else:rhs[idx(c,g,d)]-=val*Tb
    # Incident intensities are diffusely reflected at the pore, conserving
    # each group independently. Same wall condition as Phase26 quadtree.
    for c,N,L,p,q in geom['boundaries']['pore']:
        dot=u@N;out=np.flatnonzero(dot>1e-15);inn=np.flatnonzero(dot< -1e-15)
        capacity=float(np.sum(-w[inn]*dot[inn]))
        if not out.size or not inn.size or capacity<1e-15:
            raise ValueError('Degenerate diffuse wall angular quadrature')
        for g in range(G):
            for d in out:add(idx(c,g,int(d)),idx(c,g,int(d)),dot[d])
            for d in inn:
                row=idx(c,g,int(d))
                for od in out:add(row,idx(c,g,int(od)),dot[d]*w[od]*dot[od]/capacity)
    mat=coo_matrix((vv,(rr,cc)),shape=(nvar,nvar)).tocsr()
    begin=time.monotonic();solution=spsolve(mat,rhs);elapsed=time.monotonic()-begin
    if not np.isfinite(solution).all():raise RuntimeError('Nonfinite solution')
    f=solution.reshape(nc,m);field=f[:,:G*D].reshape(nc,G,D);Tc=f[:,-1]
    resid=mat@solution-rhs
    # Weighted energy closure: sum_g W_g (<I_g> - T) == 0
    coll=np.sum(CW[None,:]*(np.mean(field,axis=2)-Tc[:,None]),axis=1)
    max_wall_flux=0.
    for c,N,L,p,q in geom['boundaries']['pore']:
        dot=u@N;inc=dot< -1e-15;out=dot>1e-15;capacity=np.sum(-w[inc]*dot[inc])
        for g in range(G):
            fout=np.sum(w[out]*dot[out]*field[c,g,out])
            fin=np.sum(w[inc]*dot[inc])*(fout/capacity)
            max_wall_flux=max(max_wall_flux,abs(fout+fin)*mom['C'][g]*mom['v'][g])
    contacts={};contact_q={}
    for side in ('left','right'):
        cur=0.;area_contact=0.
        for c,N,L,p,q in geom['boundaries'][side]:
            # Left/right face current in +x direction, with thermalized incident phonons.
            for g in range(G):
                incoming=(u@N)<0
                vals=np.where(incoming,TL if side=='left' else TR,field[c,g])
                cur+=mom['C'][g]*mom['v'][g]*float(np.dot(w*u[:,0],vals))*L
            area_contact+=L
        contacts[side]=area_contact;contact_q[side]=cur
    denom=max(1e-30,abs(contact_q['left']),abs(contact_q['right']))
    rel=abs(contact_q['left']-contact_q['right'])/denom
    k=((contact_q['left']+contact_q['right'])/2*L_um*1e-6/(TL-TR)) if abs(TL-TR)>1e-14 else None
    rec=dict(k_effective_W_mK=(float(k) if k is not None else None),
             k_left_W_mK=(float(contact_q['left']*L_um*1e-6/(TL-TR)) if k is not None else None),
             k_right_W_mK=(float(contact_q['right']*L_um*1e-6/(TL-TR)) if k is not None else None),
             qleft_W_m2=float(contact_q['left']),qright_W_m2=float(contact_q['right']),
             max_abs_intensity=float(np.max(abs(field))),
             relative_contact_flux_mismatch=float(rel),max_collision_energy_residual=float(np.max(abs(coll))),
             max_equation_residual=float(np.max(abs(resid))),max_pore_wall_energy_flux_W_m2=float(max_wall_flux),
             temperature_min_K=float(Tc.min()),temperature_max_K=float(Tc.max()),
             equilibrium_max_deviation_K=float(max(np.max(abs(field-TL)),np.max(abs(Tc-TL)))) if TL==TR else None,
             unknowns=nvar,n_cells=nc,nd=nd,wall_faces=geom['n_wall_faces'],
             internal_and_periodic_faces=geom['n_internal_periodic_faces'],solve_seconds=elapsed,
             total_solid_area=geom['total_solid_area'],pore_polygon_perimeter=geom['perimeter_pore'])
    if return_fields: return rec,dict(T=Tc,I=field,centers=geom['centers'],cell_area=A)
    return rec


def run(phase16,phase27_zip,out='phase28_results',full=False):
    out=pathlib.Path(out);out.mkdir(exist_ok=True,parents=True)
    mat=load_phase16(phase16);cases=[];errors=[];t0=time.monotonic()
    # One replicated pore-free benchmark on different triangular resolutions
    specs=[('slab_triangular_8x8',None,8,8),('slab_triangular_12x12',None,12,8),
           ('gmsh_circle_01_hwall_0.052', 'gmsh_circle_01_hwall_0.052_mesh_and_solution.npz',None,8)]
    if full:
        specs += [('slab_triangular_16x16',None,16,8),
                  ('slab_triangular_24x24',None,24,8),
                  ('slab_triangular_32x32',None,32,8)]
        # Run angle/reversal/equilibrium controls before the largest meshes,
        # avoiding retained sparse-solver memory from masking their completion.
        specs += [('gmsh_circle_01_hwall_0.052_ang16',
                   'gmsh_circle_01_hwall_0.052_mesh_and_solution.npz',None,16),
                  ('gmsh_circle_01_reverse',
                   'gmsh_circle_01_hwall_0.052_mesh_and_solution.npz',None,8),
                  ('gmsh_circle_01_zero_bias',
                   'gmsh_circle_01_hwall_0.052_mesh_and_solution.npz',None,8)]
        specs += [(f'gmsh_circle_{i:02d}_hwall_{h:.3f}',
                   f'gmsh_circle_{i:02d}_hwall_{h:.3f}_mesh_and_solution.npz',None,8)
                  for i,h in [(2,.032),(3,.020),(4,.014),(5,.010)]]
    with zipfile.ZipFile(phase27_zip) as zp:
        for name,npzfile,nx,nd in specs:
            try:
                if npzfile:
                    za=np.load(io.BytesIO(zp.read(npzfile)));nodes=za['nodes'];tri=za['triangles']
                else:nodes,tri=structured_slab(nx)
                tl,tr=(0.,0.) if name=='gmsh_circle_01_zero_bias' else ((-.5,.5) if name=='gmsh_circle_01_reverse' else (.5,-.5))
                a,fields=solve(nodes,tri,mat,nd=nd,TL=tl,TR=tr,return_fields=True)
                a.update(case=name,pass_checks=bool(a['relative_contact_flux_mismatch']<1e-8 and
                            a['max_collision_energy_residual']<1e-8 and a['max_equation_residual']<1e-8 and
                            a['temperature_min_K']>=min(tl,tr)-.02 and a['temperature_max_K']<=max(tl,tr)+.02 and
                            (a['equilibrium_max_deviation_K'] is None or a['equilibrium_max_deviation_K']<1e-8)))
                cases.append(a)
                if npzfile and name not in ('gmsh_circle_01_reverse','gmsh_circle_01_zero_bias'):
                    np.savez_compressed(out/f'{name}_BTE_fields.npz',nodes=nodes,triangles=tri,
                                        collision_temperature_K=fields['T'],angular_intensity_K=fields['I'])
                if not a['pass_checks']:errors.append(f'{name}: failed checks')
                # Checkpoint after every successful case, even if a later large
                # sparse solve is interrupted by a notebook/runtime timeout.
                with (out/'phase28_unstructured_BTE_cases.csv').open('w',newline='') as ff:
                    writer=csv.DictWriter(ff,fieldnames=list(cases[0]));writer.writeheader();writer.writerows(cases)
                print(name,'k=',a['k_effective_W_mK'],'flux mismatch',a['relative_contact_flux_mismatch'],'t=',a['solve_seconds'],flush=True)
            except Exception as exc:
                errors.append(name+': '+repr(exc));print('FAILED',name,repr(exc),flush=True)
    a=next((x for x in cases if x['case']=='gmsh_circle_01_hwall_0.052'),None)
    b=next((x for x in cases if x['case']=='gmsh_circle_01_reverse'),None)
    if b and a:
        if abs(a['k_effective_W_mK']-b['k_effective_W_mK'])>1e-8:
            errors.append('Contact reversal conductivity mismatch')
        if abs(a['qleft_W_m2']+b['qleft_W_m2'])/max(1e-15,abs(a['qleft_W_m2']))>1e-8:
            errors.append('Contact reversal flux sign mismatch')
    with (out/'phase28_unstructured_BTE_cases.csv').open('w',newline='') as f:
        if cases:
            w=csv.DictWriter(f,fieldnames=list(cases[0]));w.writeheader();w.writerows(cases)
    def sha256(path):
        x=hashlib.sha256()
        with open(path,'rb') as f:
            for b in iter(lambda:f.read(1024*1024),b''):x.update(b)
        return x.hexdigest()
    summary=dict(phase=28,inputs_sha256={'phase16':sha256(phase16),'phase27':sha256(phase27_zip)},scope='300K 4-group linear BTE triangular first-order FVM; diffuse pores only',
                 n_attempted=len(specs),n_passed=len(cases)-sum(not x['pass_checks'] for x in cases),
                 failures=errors,phase16_bulk_k_W_mK=float(np.sum(mat['k'])),
                 phase17_0p1um_slab_reference_k_W_mK=50.4247,
                 elapsed_seconds=time.monotonic()-t0,
                 limitations=['First-order spatial upwind discretization; not grid-converged',
                  '2D isotropic group surrogate; NOT physical silicon branch-resolved 3D BTE',
                  'Diffuse pore walls only; Phase20 spectral reflection not yet integrated',
                  'Linear response only; no rectification',
                  'Polygonal pore representation; Gmsh geometry error distinct from streaming error',
                  'Pore-free triangular mesh is structured, pore meshes exported by user Gmsh Phase27'])
    (out/'phase28_summary.json').write_text(json.dumps(summary,indent=2))
    result_zip=out.parent/'paper6_phase28_gmsh_linear_BTE_results.zip'
    with zipfile.ZipFile(result_zip,'w',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(out.iterdir()):z.write(path,path.name)
    return summary,result_zip

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase16');p.add_argument('phase27');p.add_argument('--output',default='phase28_results');p.add_argument('--full',action='store_true')
    args=p.parse_args();s,z=run(args.phase16,args.phase27,args.output,args.full)
    print('SUMMARY',json.dumps(s,indent=2));print('RESULTS',z)
    if s['failures']:raise SystemExit(2)
