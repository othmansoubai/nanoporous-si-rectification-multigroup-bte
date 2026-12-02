#!/usr/bin/env python3
"""Phase34: exploratory off-center / mirror-pore controls with variable-T FCT BTE.

Morphs an existing verified Gmsh triangular centered-pore mesh without remeshing.
A flat-topped piecewise-affine x transformation rigidly translates the pore's
polygonal boundary but adjusts surrounding elements. This is NOT an independently
optimized off-center Gmsh mesh; mesh-independence and physical calibration remain.
"""
from pathlib import Path
import numpy as np
import json,hashlib,time,csv,zipfile
from Paper6_Phase28_Gmsh_Linear_BTE import load_phase16,geometry
from Paper6_Phase29_Unstructured_Reconstruction import read_gmsh
from Paper6_Phase33_Temperature_Dependent_FCT import Material,solve_case

def signed_areas(nodes,tri):
    a,b,c=nodes[tri[:,0]],nodes[tri[:,1]],nodes[tri[:,2]]
    return .5*((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]))

def shift_pore(nodes,tri,shift=-.15,mirror=False):
    """Move centered x=.5 pore rigidly to x=.35 (or mirror to x=.65)."""
    geo=geometry(nodes,tri)
    wall=np.unique(np.array([i for _,_,_,p,q in geo['boundaries']['pore'] for i in ()],dtype=int))
    # Verify whole pore segment lies within x=.30...70 (r=.18).
    wp=np.concatenate([np.array([p,q]) for _,_,_,p,q in geo['boundaries']['pore']])
    if np.min(wp[:,0]) < .3-1e-10 or np.max(wp[:,0]) > .7+1e-10:
        raise ValueError('Unexpected pore: shifting would distort circular wall')
    if not (-.20<shift<.20):raise ValueError('Shift would invert near-contact cells')
    x=nodes[:,0];flat=np.where(x<.30,x/.30,np.where(x>.70,(1-x)/.30,1.))
    out=nodes.copy();out[:,0]=x+shift*flat
    if mirror:out[:,0]=1-out[:,0]
    a0=signed_areas(nodes,tri);a1=signed_areas(out,tri)
    if not np.all(a1*a0*( -1 if mirror else 1)>0):
        raise ValueError('One or more triangles inverted')
    gm=geometry(out,tri)
    w1=np.concatenate([np.array([p,q]) for _,_,_,p,q in gm['boundaries']['pore']])
    cx=.5+shift if not mirror else .5-shift
    err=np.max(np.abs(np.linalg.norm(w1-np.array([cx,.5]),axis=1)-.18))
    # Underlying Gmsh mesh may approximate the circle with polygons, but
    # the full boundary is rigidly translated: radial-error profile unchanged.
    orig_err=np.max(np.abs(np.linalg.norm(wp-np.array([.5,.5]),axis=1)-.18))
    if abs(err-orig_err)>1e-10:raise ValueError('Pore-wall geometry unexpectedly changed')
    return out,dict(pore_center_x=cx,triangles=len(tri),solid_area=gm['total_solid_area'],
                    boundary_radius_error_max=err,minimum_triangle_area=float(np.min(np.abs(a1))))

def run(phase16,phase27,out='phase34_offcenter_results',full=False,seconds_each=75):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    mat=Material(phase16); mom=load_phase16(phase16)
    tasks=[('offcenter_forward_20K',1,-.15,False,310,290),
           ('offcenter_reverse_20K',1,-.15,False,290,310),
           ('mirror_forward_20K',1,-.15,True,310,290),
           ('mirror_reverse_20K',1,-.15,True,290,310)]
    if full:
        tasks.extend([('offcenter_342_forward_20K',2,-.15,False,310,290),
                      ('offcenter_342_reverse_20K',2,-.15,False,290,310),
                      ('mirror_342_forward_20K',2,-.15,True,310,290),
                      ('mirror_342_reverse_20K',2,-.15,True,290,310)])
    rec=[];meta=[]
    for tag,gid,shift,mirror,tl,tr in tasks:
        nodes,tri=read_gmsh(phase27,gid)
        modified,info=shift_pore(nodes,tri,shift,mirror)
        meta.append(dict(case=tag,**info))
        result=solve_case(modified,tri,mom,mat,tl,tr,nd=8,case=tag,
                          save_dir=out,maxsteps=22000,maxtime=seconds_each,chunk=200)
        rec.append(result)
        (out/'phase34_cases.json').write_text(json.dumps(rec,indent=2))
        with (out/'phase34_cases.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,rec[0].keys());w.writeheader();w.writerows(rec)
        (out/'phase34_geometry_checks.json').write_text(json.dumps(meta,indent=2))
    d={a['case']:a for a in rec}
    def sig(f,r):
        a,b=d[f]['k_W_mK'],d[r]['k_W_mK']
        return None if a is None or b is None else 100*(a-b)/max(abs(a),abs(b))
    off=sig('offcenter_forward_20K','offcenter_reverse_20K')
    mir=sig('mirror_forward_20K','mirror_reverse_20K')
    kvals={a['case']:a['k_W_mK'] for a in rec}
    summary=dict(phase=34,goal='Exploratory forward/reverse off-center pore and exact mirrored-mesh controls',
        n_cases=len(rec),n_converged=sum(c['converged'] for c in rec),
        offcenter_rectification_signed_pct=off,mirror_rectification_signed_pct=mir,
        mirror_signed_sum_pct=None if off is None or mir is None else off+mir,
        centered_pore_phase33_apparent_R_pct=0.0011735970984621633,
        k_W_mK=kvals,phase16_sha256=hashlib.sha256(Path(phase16).read_bytes()).hexdigest(),
        phase27_sha256=hashlib.sha256(Path(phase27).read_bytes()).hexdigest(),
        limitations=['This is a MESH-MORPHED Gmsh geometry, not an independently remeshed asymmetric pore.',
                     'Diffuse wall only, NO wavelength-dependent specularity, NO roughness grading.',
                     'Eight directions, coarse mesh, not spatial/angular converged.',
                     'An off-center difference or mirror-parity test alone does not establish publishable physical rectification.',
                     'The centered-pore apparent rectification from Phase33 is a numerical symmetry baseline.'])
    (out/'phase34_summary.json').write_text(json.dumps(summary,indent=2))
    path=out.parent/'paper6_phase34_offcenter_controls_results.zip'
    with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(out.glob('*')):
            if p.is_file(): z.write(p,p.name)
    return summary,path

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('phase16');p.add_argument('phase27');p.add_argument('--out',default='phase34_offcenter_results');p.add_argument('--full',action='store_true');p.add_argument('--seconds_each',type=float,default=75)
 a=p.parse_args();summary,zipout=run(a.phase16,a.phase27,a.out,a.full,a.seconds_each)
 print('FINAL_SUMMARY:',json.dumps(summary,indent=2));print('RESULT_ZIP:',zipout)
