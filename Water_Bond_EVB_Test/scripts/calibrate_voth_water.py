#!/usr/bin/env python3
"""Calibrate/validate a two-water OpenMM restriction against native Voth EVB3.2.

This fits a geometry-dependent coupling AMPLITUDE to reference ENERGIES, not an
assumed barrier, and checks held-out energies and forces. Bulk proton transport,
experimental cluster spectroscopy, and the legacy toy FEP model are separate.
"""
from pathlib import Path
import argparse,csv,hashlib,json,math,sys,webbrowser
import numpy as np
from scipy.optimize import least_squares
from check_proton_sharing import geometry
from voth_water_model import ROOT, PARAMS, PARAMETER_FILE, Evaluator, build_system
from voth_water_analysis import scan
import openmm
from voth_native_reference import ensure_native, evaluate_native, RAPTOR_COMMIT, LAMMPS_COMMIT, PATCH, verify_source


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--open',action='store_true')
    parser.add_argument('--fit-config',type=Path,default=ROOT/'configs/voth_fit.json',help='Native-reference multi-start settings; no barrier target.')
    parser.add_argument('--initial-amplitudes',type=float,nargs='+',help='Override positive amplitude magnitudes used as optimizer starts.')
    parser.add_argument('--initial-origins',type=float,nargs='+',help='Override shared energy-zero starting guesses, in kcal/mol.')
    parser.add_argument('--tools-dir',type=Path,default=ROOT/'outputs/voth_reference_tools')
    parser.add_argument('--binary',type=Path,help='Existing compatible patched LAMMPS/RAPTOR executable; also supply --source.')
    parser.add_argument('--source',type=Path,help='Pinned RAPTOR source for an existing executable.')
    parser.add_argument('--output-dir',type=Path,help='New directory; default creates numbered outputs/voth_calibration folders.')
    parser.add_argument('--jobs',type=int,default=2)
    args=parser.parse_args()
    if (args.binary is None)!=(args.source is None):parser.error('Supply --binary and --source together.')
    if args.jobs<1:parser.error('--jobs must be positive.')
    if args.binary:
        binary=args.binary.resolve();source=args.source.resolve()
        import subprocess
        actual=subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()
        if actual!=RAPTOR_COMMIT:raise RuntimeError('Existing RAPTOR source is not at the pinned reference commit.')
        verify_source(source)
        build={'raptor_commit':actual,'lammps_commit':LAMMPS_COMMIT,'compatibility_patch':PATCH,
            'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'external_binary':True,
            'note':'Executable supplied explicitly; its build provenance must be reviewed separately.'}
    else:binary,source,build=ensure_native(args.tools_dir,args.jobs)
    destination=args.output_dir.resolve() if args.output_dir else ROOT/'outputs/voth_calibration'
    if args.output_dir:destination.mkdir(parents=True,exist_ok=False)
    else:
        parent=destination.parent;name=destination.name;index=1
        while True:
            try:destination.mkdir(parents=True,exist_ok=False);break
            except FileExistsError:index+=1;destination=parent/f'{name}_{index:02d}'
    samples=[]
    for oo in (.24,.26,.28):
        for delta in (-.04,-.02,0,.02,.04):samples.append(('training',oo,delta,geometry(oo,delta)))
    for oo in (.245,.265,.285):
        for delta in (-.035,-.015,.005,.025):
            xyz=geometry(oo,delta);xyz[2,1]=.008;xyz[1,2]+=.004;xyz[6,1]-=.003
            samples.append(('held_out',oo,delta,xyz))
    data=[]
    for index,(split,oo,delta,xyz) in enumerate(samples):
        folder=destination/'native_frames'/f'frame_{index:03d}'
        energy,forces=evaluate_native(binary,source,folder,xyz)
        data.append({'split':split,'oo_nm':oo,'nominal_axial_delta_nm':delta,'positions_nm':xyz.tolist(),
            'native_energy_kcal_mol':energy,'native_forces_kcal_mol_angstrom':forces.tolist()})
    model=Evaluator()
    training=[r for r in data if r['split']=='training']
    def residual(parameters):
        amplitude,origin=parameters
        return np.array([model.evaluate(row['positions_nm'],-amplitude)[0]+origin-row['native_energy_kcal_mol'] for row in training])
    # Fit amplitude magnitude; the native basis convention uses a negative sign.
    # This shared origin is an arbitrary energy zero, NOT a diabatic state offset.
    fit_cfg=json.loads(args.fit_config.read_text())
    if fit_cfg.get('model_id')!=PARAMS['model_id'] or any(key.startswith('target_dg') for key in fit_cfg):
        raise ValueError('Use configs/voth_fit.json; this fit uses native energies, not target barriers.')
    if not fit_cfg.get('initial_amplitudes_kcal_mol') or not fit_cfg.get('initial_energy_origins_kcal_mol'):
        raise ValueError('Native fit config needs initial_amplitudes_kcal_mol and initial_energy_origins_kcal_mol; use configs/voth_fit.json.')
    starts=args.initial_amplitudes or fit_cfg['initial_amplitudes_kcal_mol']
    origins=args.initial_origins or fit_cfg['initial_energy_origins_kcal_mol']
    if not starts or not origins or any(not math.isfinite(x) or not 1e-6<x<100 for x in starts) or any(not math.isfinite(x) or not -100<x<100 for x in origins):
        raise ValueError('Use finite amplitude starts between 0 and 100 and common origins between -100 and 100 kcal/mol.')
    candidates=[];solutions=[]
    for start in starts:
        for start_origin in origins:
            candidate=least_squares(residual,[start,start_origin],bounds=([1e-6,-100.],[100.,100.]),xtol=1e-12,ftol=1e-12,gtol=1e-12)
            solutions.append(candidate)
            candidates.append({'initial_amplitude_magnitude_kcal_mol':start,'initial_shared_origin_kcal_mol':start_origin,
                'fitted_amplitude_kcal_mol':-float(candidate.x[0]),'shared_origin_kcal_mol':float(candidate.x[1]),
                'training_cost_kcal2_mol2':float(candidate.cost),'optimizer_success':bool(candidate.success)})
    successful=[i for i,result in enumerate(solutions) if result.success and np.isfinite(result.x).all()]
    if not successful:raise RuntimeError('No native-reference optimizer start converged.')
    selected=min(successful,key=lambda i:solutions[i].cost)
    fit=solutions[selected];amplitude,origin=map(float,fit.x)
    metrics={};rows=[]
    for split in ('training','held_out'):
        ediff=[];fdiff=[]
        for row in [r for r in data if r['split']==split]:
            e,f=model.evaluate(row['positions_nm'],-amplitude)
            de=e+origin-row['native_energy_kcal_mol'];df=f-np.array(row['native_forces_kcal_mol_angstrom'])
            ediff.append(de);fdiff.extend(df.reshape(-1).tolist())
            rows.append({'split':split,'oo_nm':row['oo_nm'],'nominal_axial_delta_nm':row['nominal_axial_delta_nm'],
                'native_energy_kcal_mol':row['native_energy_kcal_mol'],'openmm_energy_kcal_mol':e+origin,
                'energy_error_kcal_mol':de,'max_force_error_kcal_mol_angstrom':float(np.max(np.abs(df)))})
        metrics[split]={'n_geometries':len(ediff),'energy_rmse_kcal_mol':float(np.sqrt(np.mean(np.square(ediff)))),
            'energy_max_abs_kcal_mol':float(np.max(np.abs(ediff))),
            'force_rmse_kcal_mol_angstrom':float(np.sqrt(np.mean(np.square(fdiff)))),
            'force_max_abs_kcal_mol_angstrom':float(np.max(np.abs(fdiff)))}
    passed=bool(fit.success and metrics['held_out']['energy_max_abs_kcal_mol']<1e-4 and metrics['held_out']['force_max_abs_kcal_mol_angstrom']<1e-3)
    report={'schema':'voth_two_water_reference_calibration_v1','reference_agreement_passed':passed,
        'workflow_status':'reference_fit_checked_scan_pending','model_id':PARAMS['model_id'],'scope':PARAMS['scope'],'native_build':build,
        'parameters_sha256':hashlib.sha256(PARAMETER_FILE.read_bytes()).hexdigest(),
        'model_driver_sha256':hashlib.sha256((ROOT/'scripts/voth_water_model.py').read_bytes()).hexdigest(),
        'fitted_amplitude_kcal_mol':-amplitude,'native_amplitude_kcal_mol':PARAMS['coupling']['native_amplitude_kcal_mol'],
        'shared_energy_origin_kcal_mol':origin,'diabatic_state_offset_kcal_mol':0.,
        'fit_success':bool(fit.success),'metrics':metrics,'multistart_candidates':candidates,'selected_candidate_index':selected,
        'selection_rule':'Lowest training cost among successful optimizations; held-out energies/forces never used for fit selection.',
        'fit_target':'Native RAPTOR absolute potential energies at 15 geometries; no physical barrier target. Twelve distinct bent/perturbed geometries held out; forces never fitted.',
        'physical_bulk_validation':False,'experimental_cluster_calibration':False,
        'caveat':'Two-state, seven-atom nonperiodic restriction with no environment: exchange-charge/environment interaction is zero. Native gas comparison uses an explicitly recorded compatibility patch and upstream warns gas mode is not fully tested. Agreement is implementation/reference calibration, not experiment, bulk transport or a universal water barrier.'}
    (destination/'reference_data.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    (destination/'calibration.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    with (destination/'validation.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    if not passed:raise RuntimeError(f'Native reference agreement failed; inspect {destination}/calibration.json. No calibrated scan was generated.')
    summaries,checkpoints=scan(model,-amplitude,destination)
    checkpoint_results=[]
    for i,point in enumerate(checkpoints):
        e,f=evaluate_native(binary,source,destination/'native_relaxed_checkpoints'/f'point_{i:02d}',point['positions_nm'])
        predicted,forces=model.evaluate(point['positions_nm'],-amplitude)
        checkpoint_results.append({'oo_nm':point['oo_nm'],'delta_nm':point['delta_nm'],
            'energy_error_kcal_mol':predicted+origin-e,
            'max_force_error_kcal_mol_angstrom':float(np.max(np.abs(forces-f)))})
    relaxed_agreement=all(abs(r['energy_error_kcal_mol'])<1e-4 and r['max_force_error_kcal_mol_angstrom']<1e-3 for r in checkpoint_results)
    report['relaxed_checkpoint_validation']=checkpoint_results
    report['reference_agreement_passed']=bool(report['reference_agreement_passed'] and relaxed_agreement)
    report['workflow_status']='complete' if relaxed_agreement else 'relaxed_reference_validation_failed'
    (destination/'calibration.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if not relaxed_agreement:raise RuntimeError('Relaxed scan checkpoints do not match native reference; inspect calibration.json.')
    (destination/'voth_cluster_system.xml').write_text(openmm.XmlSerializer.serialize(build_system(-amplitude)))
    calibrated_parameters=json.loads(PARAMETER_FILE.read_text())
    calibrated_parameters['coupling']['native_amplitude_kcal_mol']=-amplitude
    calibrated_parameters['calibration_status']='native_reference_matched_not_experimental'
    (destination/'calibrated_parameters.json').write_text(json.dumps(calibrated_parameters,indent=2)+'\n')
    print(json.dumps(report,indent=2));print(json.dumps(summaries,indent=2))
    print(f'Saved {destination}; native reference agreement passed. No universal barrier was fitted.')
    if args.open:
        try:opened=webbrowser.open(svg.resolve().as_uri())
        except webbrowser.Error:opened=False
        if not opened:print(f'Open {svg} manually.')
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,RuntimeError,FileNotFoundError,FileExistsError) as exc:
        print(f'Error: {exc}',file=sys.stderr);sys.exit(1)
