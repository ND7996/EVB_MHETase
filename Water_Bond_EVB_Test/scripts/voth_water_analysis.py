"""Shared constrained scan for the reference-matched Voth cluster restriction."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.optimize import minimize
from check_proton_sharing import geometry, classify_center, write_svg, SPECTATORS
from voth_water_model import ROOT


def scan(model, amplitude, destination, config=None):
    cfg=config or json.loads((ROOT/'configs/voth_water_scan.json').read_text())
    count=cfg['delta_points'];oo_values=cfg['oo_distances_nm'];extents=cfg['delta_max_by_oo_nm'];tol=cfg['spectator_gradient_tolerance_kcal_mol_nm']
    if type(count) is not int or count<5 or count%2!=1 or len(oo_values)!=len(extents):raise ValueError('Use matching OO/extent arrays and an odd grid >=5.')
    if not oo_values or any(not np.isfinite(r) or not np.isfinite(e) or r<=0 or not 0<e<r for r,e in zip(oo_values,extents)):
        raise ValueError('OO distances and scan extents must be finite and positive, with extent < OO distance.')
    if not np.isfinite(tol) or tol<=0 or type(cfg['max_iterations']) is not int or cfg['max_iterations']<1:
        raise ValueError('Use positive finite optimizer tolerance and a positive iteration count.')
    bound=cfg['spectator_coordinate_bound_nm']
    if not np.isfinite(bound) or not 0<bound<=.15:raise ValueError('Use spectator bounds in (0,0.15] nm for this cluster restriction.')
    curves=[];scan_rows=[];summaries=[];checkpoints=[]
    for oo,extent in zip(oo_values,extents):
        local=[];geometries=[]
        for delta in np.linspace(-extent,extent,count):
            xyz=geometry(oo,float(delta))
            def energy_gradient(variables):
                positions=xyz.copy();positions[list(SPECTATORS)]=np.asarray(variables).reshape(4,3)
                energy,forces=model.evaluate(positions,amplitude)
                return energy,(-10*forces[list(SPECTATORS)]).reshape(-1)
            anchors=xyz[[0,0,4,4]]
            bounds=list(zip((anchors-bound).reshape(-1),(anchors+bound).reshape(-1)))
            result=minimize(energy_gradient,xyz[list(SPECTATORS)].reshape(-1),jac=True,method='L-BFGS-B',bounds=bounds,
                options={'gtol':tol,'ftol':1e-12,'maxiter':cfg['max_iterations'],'maxls':50})
            gradient=float(np.max(np.abs(result.jac)));ok=bool(result.success and gradient<=tol)
            xyz[list(SPECTATORS)]=result.x.reshape(4,3);geometries.append(xyz)
            local.append({'oo_nm':oo,'delta_nm':float(delta),'potential_kcal_mol':float(result.fun),
                'optimizer_success':ok,'spectator_gradient_max_kcal_mol_nm':gradient,
                'spectator_bounds_active':bool(np.max(np.abs(xyz[list(SPECTATORS)]-anchors))>=bound-1e-6)})
        base=min(r['potential_kcal_mol'] for r in local)
        for row in local:row['relative_potential_kcal_mol']=row['potential_kcal_mol']-base
        kind,curvature=classify_center([r['delta_nm'] for r in local],[r['potential_kcal_mol'] for r in local],[r['optimizer_success'] for r in local])
        minima=int(np.argmin([r['potential_kcal_mol'] for r in local]));center=count//2
        summaries.append({'oo_nm':oo,'center_neighborhood':kind,'center_curvature_kcal_mol_nm2':curvature,
            'center_above_slice_minimum_kcal_mol':local[center]['relative_potential_kcal_mol'],
            'minimum_delta_nm':local[minima]['delta_nm'],'minimum_at_grid_edge':minima in (0,count-1),
            'max_exchange_asymmetry_kcal_mol':max(abs(a['potential_kcal_mol']-b['potential_kcal_mol']) for a,b in zip(local,reversed(local))),
            'any_spectator_bounds_active':any(r['spectator_bounds_active'] for r in local),
            'all_points_converged':all(r['optimizer_success'] for r in local)})
        for i in sorted({center,minima}):checkpoints.append({'oo_nm':oo,'delta_nm':local[i]['delta_nm'],'positions_nm':geometries[i].tolist()})
        curves.append((f'Voth restriction: R_OO={oo:.3f} nm',local));scan_rows.extend(local)
    with (destination/'potential_scan.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(scan_rows[0]));writer.writeheader();writer.writerows(scan_rows)
    (destination/'potential_scan_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    (destination/'scan_settings.json').write_text(json.dumps(cfg,indent=2)+'\n')
    write_svg(curves,destination/'proton_sharing.svg')
    svg=destination/'proton_sharing.svg';text=svg.read_text().replace('H5O2+ constrained potential diagnostic — UNCALIBRATED','Voth-reference-matched H5O2+ restriction — not a bulk-water PMF').replace('No physical reference fit; curves are not forced to have a central minimum.','Native-model energy calibration; no experimental spectral or bulk-water validation.');svg.write_text(text)
    return summaries,checkpoints
