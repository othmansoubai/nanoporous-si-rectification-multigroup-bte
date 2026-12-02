#!/usr/bin/env python3
"""Phase 38: independently generated OCC Gmsh off-center Si pore meshes + controlled BTE.

These are numerical geometry and fixed-model diagnostics. No calibrated spectral wall
specularity, no experimental/physical rectification claim. Results only on convergence.

Requires Gmsh 4.13.1 (installed by Colab notebook), numpy/scipy and Phase 16 zip.
"""
from __future__ import annotations
import hashlib, json, csv, os, time, zipfile, argparse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16,geometry
from Paper6_Phase31_Local_FCT_Prototype import build_mesh
from Paper6_Phase33_Temperature_Dependent_FCT import Material, initialise, current
from Paper6_Phase36_Angular_Stability import step_scaled

RADIUS=.18
VERSION='phase38_direct_occ_gmsh_checkpointed_v1'


def mesh_direct(center_x, hwall=.032,hfar=.14,distfar=.20,seed=2026,save_path=None):
    """True new Gmsh OCC cut for each pore location (not coordinate-morphed)."""
    import gmsh
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for k,v in [('Mesh.MeshSizeFromPoints',0),('Mesh.MeshSizeFromCurvature',0),
                    ('Mesh.MeshSizeExtendFromBoundary',0),('Mesh.ElementOrder',1),
                    ('Mesh.RandomFactor',0),('Mesh.RandomSeed',seed),('Mesh.Algorithm',6)]:
            gmsh.option.setNumber(k,v)
        gmsh.model.add('phase38_direct_pore')
        square=gmsh.model.occ.addRectangle(0,0,0,1,1)
        pore=gmsh.model.occ.addDisk(center_x,.5,0,RADIUS,RADIUS)
        objects,_=gmsh.model.occ.cut([(2,square)],[(2,pore)],removeObject=True,removeTool=True)
        gmsh.model.occ.synchronize()
        if len(objects)!=1 or objects[0][0]!=2:
            raise RuntimeError('Unexpected Gmsh OCC surface difference')
        edges=gmsh.model.getBoundary(objects,oriented=False,recursive=False)
        pore_tags=[]
        for dim,tag in edges:
            box=gmsh.model.getBoundingBox(dim,tag)
            if box[0]>.03 and box[3]<.97 and box[1]>.03 and box[4]<.97:
                pore_tags.append(tag)
        if not pore_tags:raise RuntimeError('Circular wall not detected')
        gmsh.model.mesh.field.add('Distance',1)
        gmsh.model.mesh.field.setNumbers(1,'CurvesList',pore_tags)
        gmsh.model.mesh.field.setNumber(1,'Sampling',120)
        gmsh.model.mesh.field.add('Threshold',2)
        for field,val in [('InField',1),('SizeMin',hwall),('SizeMax',hfar),
                          ('DistMin',.02),('DistMax',distfar)]:
            gmsh.model.mesh.field.setNumber(2,field,val)
        gmsh.model.mesh.field.setAsBackgroundMesh(2)
        gmsh.model.mesh.generate(2)
        tag,coords,_=gmsh.model.mesh.getNodes()
        nodes=np.asarray(coords,float).reshape(-1,3)[:,:2]
        types,taglist,node_list=gmsh.model.mesh.getElements(2)
        if set(types)!={2}:raise RuntimeError(f'Unexpected surface element types {types}')
        mapping={int(t):i for i,t in enumerate(tag)}
        triangle_tags=np.asarray(node_list[0],int).reshape(-1,3)
        tri=np.array([[mapping[int(j)] for j in t] for t in triangle_tags],int)
        if save_path is not None:gmsh.write(str(save_path))
        return nodes,tri,dict(center_x=float(center_x),hwall=hwall,hfar=hfar,distfar=distfar,
                              random_seed=seed,pore_curve_count=len(pore_tags),
                              mesh_generation='Gmsh OCC Boolean cut (direct, not deformed)')
    finally:
        gmsh.finalize()


def exact_reflection(nodes,tri):
    x=np.array(nodes,copy=True);x[:,0]=1-x[:,0]
    t=np.array(tri,copy=True);t[:,[1,2]]=t[:,[2,1]]
    return x,t


def signed_areas(nodes,tri):
    a,b,c=np.asarray(nodes)[tri[:,0]],np.asarray(nodes)[tri[:,1]],np.asarray(nodes)[tri[:,2]]
    return .5*((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]))


def mesh_checks(nodes,tri,expected_center):
    tri=np.asarray(tri,int);nodes=np.asarray(nodes,float)
    if not len(tri) or not np.isfinite(nodes).all():raise ValueError('Empty/nonfinite mesh')
    if np.any(tri<0) or np.any(tri>=len(nodes)):raise ValueError('Invalid element connectivity')
    areas=signed_areas(nodes,tri)
    if np.min(np.abs(areas))<1e-14:raise ValueError('Degenerate triangles')
    geo=geometry(nodes,tri)
    wall=geo['boundaries']['pore']
    if not wall:raise ValueError('Pore boundary missing')
    wall_nodes=np.concatenate([[p,q] for _,_,_,p,q in wall],axis=0)
    rr=np.linalg.norm(wall_nodes-np.array([expected_center,.5]),axis=1)
    # The mesh is a polygonal approximation; use radial location of vertices.
    radial_err=float(np.max(np.abs(rr-RADIUS)))
    exact_area=1-np.pi*RADIUS*RADIUS
    solid=float(geo['total_solid_area']);wall_perim=float(geo['perimeter_pore'])
    return dict(nodes=len(nodes),triangles=len(tri),pore_edges=len(wall),
                solid_area=solid,solid_area_error_percent=100*abs(solid-exact_area)/exact_area,
                pore_perimeter=wall_perim,perimeter_error_percent=100*abs(wall_perim-2*np.pi*RADIUS)/(2*np.pi*RADIUS),
                radial_wall_vertex_error=radial_err,
                min_absolute_triangle_area=float(np.min(np.abs(areas))),
                inverted_signed_area_count=int(min(np.count_nonzero(areas<0),np.count_nonzero(areas>0))),
                contact_length_left=float(sum(edge[2] for edge in geo['boundaries']['left'])),
                contact_length_right=float(sum(edge[2] for edge in geo['boundaries']['right'])),
                periodic_length_bottom=float(sum(edge[2] for edge in geo['boundaries']['bottom'])),
                periodic_length_top=float(sum(edge[2] for edge in geo['boundaries']['top'])),
                expected_center_x=expected_center,
                pore_wall_normal_closure=float(np.linalg.norm(np.sum([edge[1] for edge in wall],axis=0))))


def compare_independent_mirror(left_nodes,right_nodes):
    mirrored=np.array(left_nodes,copy=True);mirrored[:,0]=1-mirrored[:,0]
    tree=cKDTree(right_nodes)
    d,_=tree.query(mirrored)
    return dict(left_to_independent_right_nearest_median=float(np.median(d)),
                left_to_independent_right_nearest_max=float(np.max(d)),
                note='Nonzero distance is expected from independently triangulated meshes; not a solution error')


def prepare_all(out_dir,hwall=.032,hfar=.14,distfar=.20):
    out=Path(out_dir);out.mkdir(exist_ok=True,parents=True)
    configs={'left_direct':.35,'right_independent':.65,'center_direct':.50}
    records={};meshdata={}
    for key,cx in configs.items():
        msh=out/f'{key}.msh'
        nodes,tri,gm=mesh_direct(cx,hwall,hfar,distfar,save_path=msh)
        info=mesh_checks(nodes,tri,cx)
        info.update(gm)
        if info['solid_area_error_percent']>.3 or info['radial_wall_vertex_error']>.005:
            raise RuntimeError(f'Geometry accuracy unacceptable for {key}: {info}')
        np.savez_compressed(out/f'{key}_mesh.npz',nodes=nodes,triangles=tri)
        records[key]=info;meshdata[key]=(nodes,tri)
    nodes,tri=exact_reflection(*meshdata['left_direct'])
    info=mesh_checks(nodes,tri,.65)
    info['mesh_generation']='EXACT discrete mirror of left_direct; not independent Gmsh remesh'
    records['right_exact_mirror']=info;meshdata['right_exact_mirror']=(nodes,tri)
    np.savez_compressed(out/'right_exact_mirror_mesh.npz',nodes=nodes,triangles=tri)
    records['independent_mirror_comparison']=compare_independent_mirror(meshdata['left_direct'][0],meshdata['right_independent'][0])
    (out/'phase38_geometry_audit.json').write_text(json.dumps(records,indent=2))
    print('Gmsh direct meshes generated:',[(k,v['triangles']) for k,v in records.items() if 'triangles' in v],flush=True)
    return records


def make_model(phase16,nodes,tri,nd=8):
    from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16
    mat=Material(phase16);mom=load_phase16(phase16)
    mesh=build_mesh(nodes,tri,mom,nd=nd)
    lam_all=np.stack([mat.props(t)[1] for t in mat.Ts]);lam_min=lam_all.min(axis=0)
    outgoing=np.zeros((mesh['nc'],nd))
    np.add.at(outgoing,mesh['fa'],np.maximum(mesh['dot'],0))
    np.add.at(outgoing,mesh['fb'],np.maximum(-mesh['dot'],0))
    for side in mesh['bd'].values():np.add.at(outgoing,side['cell'],np.abs(side['dot']))
    mesh['dt_max']=float((mesh['geo']['area'][:,None,None]/(
        outgoing[:,None,:]+mesh['geo']['area'][:,None,None]/(lam_min[None,:,None]/mesh['L']))
        *mesh['L']/mesh['v'][None,:,None]).min())
    return mat,mesh


def _save_checkpoint(path,state,n,fp):
    tmp=path.with_name(path.stem+'.partial.npz')
    np.savez_compressed(tmp,state=state,nsteps=int(n),fingerprint=fp)
    os.replace(tmp,path)


def run_one(phase16,geometry_folder,out_folder,geom_key,order,scale=.15,nd=8,
            seconds=240,maxsteps=30000,chunk=250,cfl=.65,tol_update=1e-9,tol_flux=1e-6):
    if geom_key not in ['left_direct','right_independent','right_exact_mirror','center_direct']:
        raise ValueError('Bad mesh name')
    if order not in ('forward','reverse'):raise ValueError('Bad contact order')
    if not 0<=scale<=1:raise ValueError('Bad scale')
    out=Path(out_folder);out.mkdir(exist_ok=True,parents=True)
    geom_file=Path(geometry_folder)/f'{geom_key}_mesh.npz'
    with np.load(geom_file,allow_pickle=False) as f:
        nodes=f['nodes'].copy();tri=f['triangles'].copy()
    mat,mesh=make_model(phase16,nodes,tri,nd)
    TL,TR=(310.,290.) if order=='forward' else (290.,310.)
    tag=f'{geom_key}_nd{nd}_fct{int(scale*100):03d}_{order}'
    ident=dict(version=VERSION,geometry_file_sha256=hashlib.sha256(geom_file.read_bytes()).hexdigest(),
               material_sha256=hashlib.sha256(Path(phase16).read_bytes()).hexdigest(),
               scale=scale,nd=nd,TL=TL,TR=TR,cfl=cfl,tol_update=tol_update,tol_flux=tol_flux)
    fp=hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()
    ck=out/f'{tag}_checkpoint.npz';jp=out/f'{tag}_result.json';histpath=out/f'{tag}_history.json'
    if ck.exists():
        with np.load(ck,allow_pickle=False) as f:
            if str(f['fingerprint'].item())!=fp:raise RuntimeError('Checkpoint fingerprint mismatch')
            state=f['state'].copy();n=int(f['nsteps'])
        if state.shape!=(mesh['nc'],4,nd):raise RuntimeError('Checkpoint shape mismatch')
    else:state=initialise(mesh,mat,TL,TR);n=0
    history=json.loads(histpath.read_text()) if histpath.exists() else []
    lo,hi=sorted((TL,TR));lower=mat.props(lo)[0];upper=mat.props(hi)[0]
    t0=time.monotonic();diag=None;accepted=False
    # Confirm the frozen state under an additional update, never just trust checkpoint.
    while n<maxsteps and (time.monotonic()-t0)<seconds:
        for _ in range(min(chunk,maxsteps-n)):
            state,diag=step_scaled(state,mesh,mat,TL,TR,scale=scale,cfl=cfl)
            n+=1
            if not np.isfinite(state).all():raise FloatingPointError('nonfinite intensity')
        J=current(mesh,state,mat,TL,TR)
        mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1)
        bound=max(0.,float(np.max(lower[None,:,None]-state)),float(np.max(state-upper[None,:,None])))
        accepted=bool(diag['max_update']<tol_update and mismatch<tol_flux
                      and bound<2e-8 and diag['collision_closure_rel']<1e-10
                      and diag['facewise_balance_error']<1e-10)
        history.append(dict(nsteps=n,update=float(diag['max_update']),flux_mismatch=float(mismatch),
                            bound_violation=bound,converged=accepted,
                            elapsed_seconds_this_run=time.monotonic()-t0))
        _save_checkpoint(ck,state,n,fp)
        histpath.write_text(json.dumps(history,indent=2))
        print(tag,'steps=',n,'residual=%.2e'%diag['max_update'],
              'contact_mismatch=%.2e'%mismatch,'converged=',accepted,flush=True)
        if accepted:break
    if diag is None:
        _,diag=step_scaled(state,mesh,mat,TL,TR,scale=scale,cfl=cfl)
    J=current(mesh,state,mat,TL,TR)
    mismatch=abs(J['left']-J['right'])/max(abs(J['left']),abs(J['right']),1)
    bound=max(0.,float(np.max(lower[None,:,None]-state)),float(np.max(state-upper[None,:,None])))
    accepted=bool(diag['max_update']<tol_update and mismatch<tol_flux and bound<2e-8
                  and diag['collision_closure_rel']<1e-10 and diag['facewise_balance_error']<1e-10)
    k=float(.5*(J['left']+J['right'])*mesh['L']/(TL-TR)) if accepted else None
    record=dict(case=tag,geometry=geom_key,order=order,center_x=float({'left_direct':.35,
          'right_independent':.65,'right_exact_mirror':.65,'center_direct':.5}[geom_key]),
          scale=scale,nd=nd,triangles=mesh['nc'],k_W_mK=k,converged=accepted,nsteps=n,
          max_update=float(diag['max_update']),contact_flux_mismatch=float(mismatch),
          energy_bound_error=bound,collision_balance_error=float(diag['collision_closure_rel']),
          shared_face_balance_error=float(diag['facewise_balance_error']),
          heat_flux_left_W_m2=float(J['left']),heat_flux_right_W_m2=float(J['right']),
          geometry_file_sha256=ident['geometry_file_sha256'],material_sha256=ident['material_sha256'],
          checkpoint_fingerprint=fp,method='Fixed 15 percent FCT, diffuse walls, phase16 temperature material',
          disclaimer='Diagnostic finite-mesh prediction; not calibrated silicon rectification')
    jp.write_text(json.dumps(record,indent=2))
    return record


def export(geom_dir,calc_dir,outzip):
    calc_dir=Path(calc_dir);geom_dir=Path(geom_dir)
    rows=[json.loads(p.read_text()) for p in sorted(calc_dir.glob('*_result.json'))]
    records={(r['geometry'],r['order'],r['nd'],r['scale']):r for r in rows}
    pairs=[]
    for geom in ['left_direct','right_independent','right_exact_mirror','center_direct']:
        pair=[records.get((geom,o,8,.15)) for o in ('forward','reverse')]
        ka,kb=[r['k_W_mK'] if r and r['converged'] else None for r in pair]
        R=100*(ka-kb)/max(abs(ka),abs(kb)) if ka is not None and kb is not None else None
        pairs.append(dict(geometry=geom,forward_k_W_mK=ka,reverse_k_W_mK=kb,
                          signed_R_percent=R,pair_accepted=R is not None))
    with (calc_dir/'phase38_pairs.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(pairs[0]));w.writeheader();w.writerows(pairs)
    (calc_dir/'phase38_summary.json').write_text(json.dumps({'phase':38,'pairs':pairs,
       'status':'Geometry and solver diagnostic only; not a validated rectification claim',
       'warning':'Independent-mesh parity defect estimates geometric/numerical sensitivity; paired meshes have different discretizations.'},indent=2))
    outzip=Path(outzip);outzip.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(outzip,'w',zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
        for fold,name in [(geom_dir,'meshes'),(calc_dir,'calculations')]:
            for p in sorted(fold.glob('*')):
                if p.is_file():z.write(p,f'{name}/{p.name}')
    print('EXPORT',outzip,outzip.stat().st_size,'bytes',flush=True)
    return pairs,outzip

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--material');a.add_argument('--mesh-dir',default='phase38_meshes')
    a.add_argument('--results-dir',default='phase38_cases');a.add_argument('--geom',default='left_direct')
    a.add_argument('--order',default='forward');a.add_argument('--seconds',type=float,default=180)
    a.add_argument('--prepare',action='store_true');a.add_argument('--export',action='store_true')
    o=a.parse_args()
    if o.prepare:prepare_all(o.mesh_dir)
    if o.material and not o.export:print(run_one(o.material,o.mesh_dir,o.results_dir,o.geom,o.order,seconds=o.seconds))
    if o.export:export(Path(o.mesh_dir),Path(o.results_dir),'paper6_phase38_direct_gmsh_results.zip')
