#!/usr/bin/env python3
"""Paper 6 Phase 52, matched 300K 4-group LINEAR slab benchmark.

Run ONLY with isolated Python 3.10 OpenBTE 3.0.16 environment:
 /content/openbte310/bin/python /content/Paper6_Phase52_Matched_FourGroup/code/run_phase52_matched_fourgroup.py -np 2

8 half-shifted angular directions EXACTLY matched to frozen Paper 6 Phase28.
Same Gmsh triangles passed to both solvers. Pore-free (no rectification claim).
Do not add --output CLI args: OpenBTE parses sys.argv for -np internally.
"""
from __future__ import annotations
import sys, pickle, os, json, csv, hashlib, shutil, traceback, time
from pathlib import Path
sys.modules.setdefault('pickle5', pickle)
import numpy as np
import gmsh
from openbte import Geometry, rectangle, get_mesh, Fourier, BTE_RTA
from openbte.objects import BoundaryConditions, EffectiveThermalConductivity, Material
from Paper6_Phase28_Gmsh_Linear_BTE_FROZEN import load_phase16, solve as frozen_paper6_solver
from phase52_1d_multigroup_reference import solve as exact_1d

HERE=Path(__file__).resolve().parent.parent
RESULTS=Path('/content/Paper6_Phase52_Matched_FourGroup_Results')
MATERIAL=HERE/'inputs'/'paper6_phase16_bulk_reduction_results.zip'
SIDE_NM=100.
DELTA_T=1.0
NPHI=8
H_CONTACT=1e10 # W/m^2/K; applies to Fourier only; BTE has ideal thermalizing reservoirs.


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_mat(mom):
    k=np.asarray(mom['k'],dtype=float)
    lam=np.asarray(mom['lam'],dtype=float)*1e9
    C=np.asarray(mom['C'],dtype=float)
    v=np.asarray(mom['v'],dtype=float)
    W=np.asarray(mom['W'],dtype=float)
    angles=(np.arange(NPHI)+0.5)*2*np.pi/NPHI
    directions=np.column_stack([np.cos(angles),np.sin(angles)])
    # mat.sigma in OpenBTE 2D is per nm; mat.mfps in nm.
    sigma=np.asarray([(2*k[g]/lam[g]/NPHI)*directions for g in range(4)])
    t_coeff=np.repeat((W/W.sum())[:,None]/NPHI,NPHI,axis=1)
    bulk=np.eye(2)*float(k.sum())
    # Local 2D isotropic kappa: sum sigma_gn,i * Lambda_g * direction_n,j
    reconstructed=np.einsum('gni,g, nj->ij',sigma,lam,directions)
    assert np.allclose(reconstructed,bulk,rtol=5e-13,atol=1e-11),(reconstructed,bulk)
    assert abs(t_coeff.sum()-1)<1e-13
    assert np.allclose(C*v*(lam*1e-9)/2,k,rtol=5e-12)
    assert np.allclose(C*v/(lam*1e-9),W,rtol=5e-12)
    # h field is not used in this benchmark because explicit BC conductance is supplied.
    mat=Material(thermal_conductivity=bulk,sigma=sigma,vmfp=directions,
                 t_coeff=t_coeff,mfps=lam,grid=(4,NPHI),
                 h=float(4/np.pi*np.sum(k/lam)),heat_source_coeff=1.)
    material_meta={
        'group_kappa_W_mK':k.tolist(),'group_MFP_nm':lam.tolist(),
        'group_C_J_m3K':C.tolist(),'group_speed_m_s':v.tolist(),
        'group_collision_weight_normalized':(W/W.sum()).tolist(),
        'group_count':4,'angular_directions_xy':directions.tolist(),
        'angular_phase_offset':'half-bin, (n+0.5)*2pi/8, exact frozen Phase28 convention',
        'kappa_bulk_W_mK':float(k.sum()),
        'reconstructed_openbte_bulk_tensor_W_mK':reconstructed.tolist(),
        'sigma_shape':list(sigma.shape),'t_coeff_sum':float(t_coeff.sum()),
        'material_basis':'Phase16 effective 300K MFP groups, not silicon phonon branches',
    }
    return mat,material_meta


def make_mesh(case_folder,step):
    cwd=Path.cwd();case_folder.mkdir(parents=True,exist_ok=True)
    try:
        os.chdir(case_folder)
        geo=Geometry(step)
        geo.add_shape(rectangle(area=SIDE_NM**2))
        geo.set_boundary_region(selector='left',region='Hot')
        geo.set_boundary_region(selector='right',region='Cold')
        geo.set_periodicity(direction='y',region='Periodic_y')
        geo.save()
        gmsh.initialize()
        try:
            gmsh.option.setNumber('General.Terminal',0)
            gmsh.open(str(case_folder/'mesh.geo'))
            gmsh.option.setNumber('Mesh.MshFileVersion',2.2)
            gmsh.model.mesh.generate(2)
            gmsh.write(str(case_folder/'mesh.msh'))
        finally:
            gmsh.finalize()
        mesh=get_mesh()
        assert mesh.n_elems>5
        assert len(mesh.periodic_sides['Periodic_y'])>0
        for b in ('Hot','Cold'):
            assert len(mesh.side_physical_regions[b])>0
        return mesh
    finally:
        os.chdir(cwd)


def run_one(case_folder,step,mat,mom):
    start=time.monotonic();mesh=make_mesh(case_folder,step)
    bcs=BoundaryConditions(mixed={
        'Hot':{'value':+.5,'boundary_conductance':H_CONTACT},
        'Cold':{'value':-.5,'boundary_conductance':H_CONTACT}},
        periodic={'Periodic_y':0.})
    norm=SIDE_NM/(SIDE_NM*DELTA_T)
    cold=EffectiveThermalConductivity(contact='Cold',normalization=norm)
    hot=EffectiveThermalConductivity(contact='Hot',normalization=-norm)
    print('Mesh nodes',mesh.n_nodes,'triangles',mesh.n_elems,'periodic faces',len(mesh.periodic_sides['Periodic_y']),flush=True)
    fourier=Fourier(mesh,mat.thermal_conductivity,bcs,
        effective_thermal_conductivity=cold,verbose=False)
    Tf=np.asarray(fourier.variables['Temperature_Fourier']['data'])
    kfourier_cold=float(cold.get_diffusive(Tf,mesh,bcs,mat.thermal_conductivity))
    kfourier_hot=float(hot.get_diffusive(Tf,mesh,bcs,mat.thermal_conductivity))
    print('Fourier independently reconstructed contacts',kfourier_hot,kfourier_cold,flush=True)
    assert abs(kfourier_hot-kfourier_cold)/max(abs(kfourier_cold),1e-20)<1e-6
    assert abs(kfourier_cold/np.trace(mat.thermal_conductivity)*2-1)<1e-4
    # Work directory of script must be /content: OpenBTE multiprocessing -np parsing.
    bte=BTE_RTA(mesh,mat,bcs,fourier=fourier,
        effective_thermal_conductivity=cold,direct=True,
        bte_max_iter=180,bte_rtol=1e-10)
    k_obte_contact=float(bte.kappa_eff)
    J=np.asarray(bte.variables['Flux_BTE']['data'])
    assert J.shape==(mesh.n_elems,2),J.shape
    k_obte_volume=float(np.average(J[:,0],weights=mesh.elem_volumes)*SIDE_NM*1e-9/DELTA_T)
    # Import the EXACT same OpenBTE nodes/triangles into frozen Paper 6 solver.
    # Normalize nm (-50,+50) to unit square (0,1).
    nodes=np.asarray(mesh.nodes,dtype=float)
    nodes01=(nodes-nodes.min(axis=0))/SIDE_NM
    tri=np.asarray(mesh.elems,dtype=int)
    assert tri.shape[1]==3
    frozen,fields=frozen_paper6_solver(nodes01,tri,mom,nd=NPHI,L_um=SIDE_NM/1000,
                                       TL=+.5,TR=-.5,return_fields=True)
    # Save the side-by-side same-mesh computed fields; NOT G4 nonlinear fields.
    np.savez_compressed(case_folder/'phase52_paper6_linear_fields.npz',
        nodes_nm=nodes,triangles=tri,
        collision_temperature_K=fields['T'],angular_intensity_K=fields['I'])
    # OpenBTE returns only collision temperature and cell flux, not all mode intensities.
    np.savez_compressed(case_folder/'phase52_openbte_fields.npz',
        nodes_nm=nodes,triangles=tri,
        collision_temperature_K=bte.variables['Temperature_BTE']['data'],
        flux_W_m2=J)
    rec={
        'mesh_step_nominal_nm':step,'mesh_triangles':int(mesh.n_elems),
        'mesh_nodes':int(mesh.n_nodes),'n_phi':NPHI,
        'kappa_bulk_input_W_mK':float(np.trace(mat.thermal_conductivity)/2),
        'kappa_fourier_cold_reconstructed_W_mK':kfourier_cold,
        'kappa_fourier_hot_reconstructed_W_mK':kfourier_hot,
        'openbte_kappa_cold_contact_W_mK':k_obte_contact,
        'openbte_kappa_cell_flux_W_mK':k_obte_volume,
        'frozen_phase28_kappa_W_mK':float(frozen['k_effective_W_mK']),
        'frozen_phase28_contact_mismatch':float(frozen['relative_contact_flux_mismatch']),
        'frozen_phase28_max_energy_closure':float(frozen['max_collision_energy_residual']),
        'frozen_phase28_max_matrix_residual':float(frozen['max_equation_residual']),
        'same_mesh_openbte_minus_phase28_contact_percent':
            100*(k_obte_contact/frozen['k_effective_W_mK']-1),
        'same_mesh_openbte_vs_phase28_collision_temp_Linf_K':
            float(np.max(np.abs(np.asarray(bte.variables['Temperature_BTE']['data'])-fields['T']))),
        'openbte_contact_minus_cell_flux_percent':
            100*(k_obte_contact/k_obte_volume-1),
        'seconds_total':time.monotonic()-start,
        'qualified_status':'linear pore-free 300K surrogate only; not nonlinear rectification validation',
        'openbte_iteration_limitation':'OpenBTE 3.0.16 checks scalar temperature norm update, not full transport residual'
    }
    (case_folder/'case_result.json').write_text(json.dumps(rec,indent=2))
    return rec


def main():
    ROOT=RESULTS;ROOT.mkdir(parents=True,exist_ok=True)
    material=load_phase16(MATERIAL);mat,metadata=build_mat(material)
    (ROOT/'material_verified.json').write_text(json.dumps(metadata,indent=2))
    r1=exact_1d([dict(zip(['kappa_x_W_mK','MFP_eff_nm','collision_W_J_m3K_s'],vals))
                  for vals in zip(material['k'],np.asarray(material['lam'])*1e9,material['W'])],
                cells=384,n_phi=NPHI,method='exact')
    (ROOT/'independent_1d_reference.json').write_text(json.dumps(r1,indent=2))
    summ={'phase':52,'objective':'third-party OpenBTE versus frozen Paper6 linear BTE, exact same mesh and 300K groups',
          'openbte':'3.0.16 in isolated Python 3.10',
          'material_SHA256':sha256(MATERIAL),
          'phase28_source_SHA256':sha256(HERE/'code'/'Paper6_Phase28_Gmsh_Linear_BTE_FROZEN.py'),
          'fourgroup_exact_1d_reference_W_mK':r1['kappa_right_W_mK'],
          'baseline_linear_response_only':True,'cases':[],
          'limitations':['No pore walls','No temperature dependence','No nonlinear rectification',
                         'Source iteration residual not independently known for OpenBTE',
                         'Material is four-effective-MFP-group 2D surrogate']}
    for step in [25.,12.5]:
        label=f'mesh_{step:g}nm'
        print('RUN',label,flush=True)
        try:
            case=run_one(ROOT/label,step,mat,material)
            summ['cases'].append(case)
            print('COMPARISON',json.dumps({k:case[k] for k in (
                'mesh_triangles','openbte_kappa_cold_contact_W_mK',
                'frozen_phase28_kappa_W_mK','same_mesh_openbte_minus_phase28_contact_percent',
                'same_mesh_openbte_vs_phase28_collision_temp_Linf_K')}),flush=True)
        except BaseException as exc:
            summ['error']={'case':label,'message':repr(exc),'traceback':traceback.format_exc()}
            (ROOT/'phase52_summary.json').write_text(json.dumps(summ,indent=2))
            raise
        (ROOT/'phase52_summary.json').write_text(json.dumps(summ,indent=2))
    print('PHASE52 COMPLETE',str(ROOT/'phase52_summary.json'),flush=True)
    
if __name__=='__main__': main()
