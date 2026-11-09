#!/usr/bin/env python3
"""Probe the H5O2+ potential versus proton sharing and fixed O-O distance.

This evaluates the CURRENT illustrative force model. It does not invent a
physical barrier, change parameters, run FEP, or reproduce an experimental IR
spectrum. R/P are diabatic bonding descriptions, not assumed physical basins.
"""
from __future__ import annotations
import argparse
import csv
import html
import json
import math
from pathlib import Path
import sys
import webbrowser

import numpy as np
import openmm
from openmm import app, unit
from scipy.optimize import minimize
from water_evb_trial import ROOT, P, build, model_fingerprint

SPECTATORS = (1, 3, 5, 6)


def geometry(oo_nm, delta_nm):
    """O atoms and bridging H are fixed on x; spectators start exchange-symmetric.

    delta = r(O1,H2) - r(O2,H2), so x(H2)=delta/2 and rOO=oo_nm.
    Spectator monomers start with the existing illustrative water bond/angle,
    related by the exact endpoint exchange plus a rigid spatial rotation.
    """
    if not (math.isfinite(oo_nm) and oo_nm > 0 and math.isfinite(delta_nm)
            and abs(delta_nm) < oo_nm):
        raise ValueError('Require finite 0 <= |delta| < positive O-O distance.')
    r = float(P['bond_length_nm'])
    angle = next(float(row[3]) for row in P['states']['reactant']['angles'] if int(row[1]) == 4)
    a, b = r*math.cos(angle/2), r*math.sin(angle/2)
    return np.array([[-oo_nm/2,0,0], [-oo_nm/2-a,b,0], [delta_nm/2,0,0],
        [-oo_nm/2-a,-b,0], [oo_nm/2,0,0], [oo_nm/2+a,0,b], [oo_nm/2+a,0,-b]])


def lower_energy_and_weights(vr, vp, coupling):
    split = math.hypot(vr-vp, 2*coupling)
    wr = .5 if split == 0 else .5*(1+(vp-vr)/split)
    return .5*(vr+vp-split), wr, 1-wr


def classify_center(deltas, energies, converged):
    center = len(deltas)//2
    if len(deltas) < 3 or abs(deltas[center]) > 1e-12:
        raise ValueError('Need an odd symmetric grid containing delta=0.')
    step = deltas[center+1]-deltas[center]
    curvature = (energies[center-1]-2*energies[center]+energies[center+1])/step**2
    if not all(converged[center-1:center+2]):
        kind = 'unresolved_optimizer_failure'
    elif curvature > 1e-3:
        kind = 'locally_convex_near_center'
    elif curvature < -1e-3:
        kind = 'locally_concave_near_center'
    else:
        kind = 'locally_flat_near_center'
    return kind, curvature


def write_svg(curves, path):
    left, top, width, height = 90, 75, 800, 410
    limit = max(abs(row['delta_nm']) for _, rows in curves for row in rows)
    maximum = max(1., max(row['relative_potential_kcal_mol'] for _, rows in curves for row in rows)*1.08)
    def xy(x,y):return left+(x+limit)/(2*limit)*width, top+height-y/maximum*height
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="630" viewBox="0 0 1000 630">',
         '<rect width="100%" height="100%" fill="white"/>',
         '<g font-family="sans-serif" font-size="14">',
         '<text x="500" y="28" text-anchor="middle">H5O2+ constrained potential diagnostic — UNCALIBRATED</text>']
    for i in range(5):
        x=-limit+2*limit*i/4; px,_=xy(x,0)
        svg.extend([f'<path d="M {px} {top} v {height}" stroke="#eee"/>',
            f'<text x="{px}" y="510" text-anchor="middle">{x:.3f}</text>'])
    for i in range(6):
        y=maximum*i/5;_,py=xy(0,y)
        svg.extend([f'<path d="M {left} {py} h {width}" stroke="#eee"/>',
            f'<text x="80" y="{py+4}" text-anchor="end">{y:.2f}</text>'])
    zx,_=xy(0,0)
    svg.append(f'<path id="proton-sharing-zero" d="M {zx} {top} v {height}" stroke="#555" stroke-dasharray="6 5"/>')
    for i,(label,rows) in enumerate(curves):
        color=['#1769aa','#e66b00','#16833a','#943fac'][i%4]
        segment=[]
        for row in rows+[None]:
            if row is None or not row['optimizer_success']:
                if segment:svg.append(f'<polyline points="{" ".join(segment)}" fill="none" stroke="{color}" stroke-width="2"/>')
                segment=[];continue
            x,y=xy(row['delta_nm'],row['relative_potential_kcal_mol'])
            segment.append(f'{x:.3f},{y:.3f}')
        svg.append(f'<text x="110" y="{98+i*20}" fill="{color}">{html.escape(label)}</text>')
    svg.extend(['<text x="500" y="552" text-anchor="middle">delta = r(O1,H2) − r(O2,H2) (nm)</text>',
        '<text x="22" y="300" text-anchor="middle" transform="rotate(-90 22 300)">Potential energy above each slice minimum (kcal/mol)</text>',
        '<text x="500" y="588" text-anchor="middle">Fixed O atoms and axial proton; spectator relaxation as recorded. Not free energy or an IR spectrum.</text>',
        '<text x="500" y="612" text-anchor="middle">No physical reference fit; curves are not forced to have a central minimum.</text>','</g></svg>'])
    path.write_text('\n'.join(svg)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--open',action='store_true',help='Open the saved potential-scan SVG.')
    parser.add_argument('--config',type=Path,default=ROOT/'configs/proton_sharing_scan.json')
    parser.add_argument('--output-dir',type=Path,help='New destination; defaults to a numbered outputs/proton_sharing_scan folder.')
    args=parser.parse_args()
    cfg=json.loads(args.config.read_text())
    oo_values=cfg['oo_distances_nm'];couplings=cfg['couplings_kcal_mol']
    count=cfg['delta_points'];extent=cfg['delta_max_nm']
    if (type(count) is not int or count < 5 or count%2 != 1 or not math.isfinite(extent) or extent <= 0
        or not oo_values or any(not math.isfinite(r) or r <= extent for r in oo_values)
        or not couplings or any(not math.isfinite(h) or h < 0 for h in couplings)):
        raise ValueError('Use an odd grid >=5, positive finite extent below each O-O distance, and finite nonnegative couplings.')
    if cfg.get('diabatic_offset_kcal_mol') != 0.:
        raise ValueError('The symmetric proton-sharing diagnostic requires offset zero.')
    if type(cfg['spectator_relaxation']) is not bool or type(cfg['max_iterations']) is not int or cfg['max_iterations'] < 1:
        raise ValueError('Specify boolean spectator_relaxation and positive integer max_iterations.')
    if not math.isfinite(cfg['gradient_tolerance_kj_mol_nm']) or cfg['gradient_tolerance_kj_mol_nm'] <= 0:
        raise ValueError('Use a finite positive gradient tolerance.')
    model=build()
    integrator=openmm.VerletIntegrator(.0005)
    sim=app.Simulation(model.states['reactant'].topology,model.evb_scaffold,integrator,openmm.Platform.getPlatformByName('Reference'))
    deltas=np.linspace(-extent,extent,count)
    destination=args.output_dir.resolve() if args.output_dir else ROOT/'outputs/proton_sharing_scan'
    if args.output_dir:
        destination.mkdir(parents=True,exist_ok=False)
    else:
        parent=destination.parent;name=destination.name;index=1
        while True:
            try:destination.mkdir(parents=True,exist_ok=False);break
            except FileExistsError:index+=1;destination=parent/f'{name}_{index:02d}'
    all_rows=[];summaries=[];curves=[]
    for oo in oo_values:
        for h in couplings:
            rows=[]
            for delta in deltas:
                positions=geometry(float(oo),float(delta))
                def evaluate(variables):
                    xyz=positions.copy();xyz[list(SPECTATORS)]=np.asarray(variables).reshape(4,3)
                    sim.context.setPositions(xyz*unit.nanometer)
                    energies=[];forces=[]
                    for lam in (1.,0.):
                        model.set_state_lambdas(sim,lam)
                        state=sim.context.getState(getEnergy=True,getForces=True)
                        energies.append(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
                        forces.append(state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole/unit.nanometer))
                    value,wr,wp=lower_energy_and_weights(*energies,float(h)*4.184)
                    gradient=-(wr*forces[0]+wp*forces[1])[list(SPECTATORS)].reshape(-1)
                    if not math.isfinite(value) or not np.isfinite(gradient).all():raise RuntimeError('Nonfinite energy/gradient in constrained scan.')
                    return value,gradient
                if cfg['spectator_relaxation']:
                    result=minimize(evaluate,positions[list(SPECTATORS)].reshape(-1),method='L-BFGS-B',jac=True,
                        options={'maxiter':cfg['max_iterations'],'gtol':cfg['gradient_tolerance_kj_mol_nm'],'ftol':1e-12,'maxls':40})
                    energy=float(result.fun);residual=float(np.max(np.abs(result.jac)));success=bool(result.success) and residual <= cfg['gradient_tolerance_kj_mol_nm'];message=str(result.message)
                else:
                    energy,gradient=evaluate(positions[list(SPECTATORS)].reshape(-1));residual=float(np.max(np.abs(gradient)));success=True;message='Frozen spectator coordinates; no minimization.'
                rows.append({'oo_distance_nm':float(oo),'coupling_kcal_mol':float(h),'delta_nm':float(delta),
                    'potential_kcal_mol':energy/4.184,'spectator_gradient_max_kj_mol_nm':residual,'optimizer_success':success,'optimizer_message':message})
            baseline=min(r['potential_kcal_mol'] for r in rows)
            for row in rows:row['relative_potential_kcal_mol']=row['potential_kcal_mol']-baseline
            energies=[r['potential_kcal_mol'] for r in rows]
            shape,curvature=classify_center(deltas,energies,[r['optimizer_success'] for r in rows])
            symmetry=max(abs(a-b) for a,b in zip(energies,reversed(energies)))
            summaries.append({'oo_distance_nm':float(oo),'coupling_kcal_mol':float(h),
                'center_neighborhood':shape,'center_curvature_kcal_mol_nm2':curvature,
                'center_above_slice_minimum_kcal_mol':rows[count//2]['relative_potential_kcal_mol'],
                'minimum_delta_nm':rows[int(np.argmin(energies))]['delta_nm'],
                'slice_minimum_at_grid_edge':int(np.argmin(energies)) in (0,count-1),
                'max_exchange_asymmetry_kcal_mol':symmetry,'all_points_converged':all(r['optimizer_success'] for r in rows)})
            curves.append((f'R_OO={oo:.3f} nm; H12={h:.3g} kcal/mol',rows));all_rows.extend(rows)
            print(json.dumps(summaries[-1]),flush=True)
    with (destination/'potential_scan.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(all_rows[0]));writer.writeheader();writer.writerows(all_rows)
    manifest={'schema':'water_proton_sharing_diagnostic_v1','model_fingerprint':model_fingerprint(),'settings':cfg,
        'physical_calibration':False,'literature_agreement_established':False,
        'reference':{'citation':'Asmis et al., Science 299, 1375–1377 (2003), DOI 10.1126/science.1081634',
            'full_text_verified':False,'quantitative_reference_data_available':False},
        'method':'Axial proton and O positions fixed; spectator coordinates independently optimized at each grid point if requested. Classical EVB potential energy, not a free-energy profile or quantum nuclear calculation.',
        'summaries':summaries,'warning':'No physical reference fit. A central minimum is not imposed. Failed optimizations and asymmetry must be inspected; local curvature alone does not establish a stationary minimum or transition state.'}
    (destination/'summary.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    write_svg(curves,destination/'proton_sharing.svg')
    print(f'Saved {destination}/proton_sharing.svg and summary.json. This diagnostic does not validate the force field.')
    if args.open:
        try:opened=webbrowser.open((destination/'proton_sharing.svg').resolve().as_uri())
        except webbrowser.Error:opened=False
        if not opened:print(f'Open {destination}/proton_sharing.svg manually.')
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,RuntimeError,FileNotFoundError,FileExistsError) as exc:
        print(f'Error: {exc}',file=sys.stderr);sys.exit(1)
