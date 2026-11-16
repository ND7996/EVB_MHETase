"""Check what the supplied files actually establish about reference calibration."""
import json
from kemp_inputs import ROOT,CASES,case_paths,read,sections


def audit():
    cases=[]
    for case in CASES:
        fep=sections(read(case_paths(case)[0]))
        pairs=fep.get('off_diagonals',[])
        cases.append({'case':case,'off_diagonal_rows':len(pairs),
            'off_diagonal_numeric_payload':[list(map(float,row)) for row in pairs],
            'state_offset_section_present':any(key in fep for key in ('el_offsets','diabatic_offsets','state_offsets')),
            'interpretation':'Mapping input zero entries do not identify the calibrated QFEP coupling.'})
    analysis_files=[str(path.relative_to(ROOT)) for path in (ROOT/'inputs').rglob('*') if path.is_file() and any(key in path.name.lower() for key in ('qfep','calibrat','reference_reaction'))]
    reviewed_si=json.loads((ROOT/'docs/reference50_si_review.json').read_text())
    from source_profile import read_qfep
    author_parameters=read_qfep()
    comparison=json.loads((ROOT/'inputs/protocol_reference/manifest.json').read_text())
    reviewed_main=json.loads((ROOT/'docs/reference50_main_review.json').read_text())
    return {'author_analysis_parameters_recovered':True,'archived_qfep_parameters':author_parameters,'reactive_parameter_comparisons':comparison['reactive_model_comparisons'],'reviewed_protocol_main_article':reviewed_main,'reviewed_protocol_supporting_information':reviewed_si,'schema':'kemp_reference_calibration_audit_v1','engine':'OpenMM through EVBOpenMM; no Q6 production is run by this project.',
        'cases':cases,'candidate_analysis_or_calibration_files':analysis_files,
        'reference_calibration_recovered':False,
        'historical_reference_definition_located':True,
        'literature_parameter_history':json.loads((ROOT/'docs/kemp_literature_audit.json').read_text())['parameter_history'],
        'current_model_reference_validation_note':'Historical KE07 solution-reference target/parameters are now located. This does not recover or validate the updated-model solution reference or changed OpenMM boundary.',
        'paper_methods_reference':{'number':50,'doi':'10.1021/jacs.4c09428','title':'Enzyme enhancement through computational stability design targeting NMR-determined catalytic hotspots','authors':'Gutierrez-Rus et al.','year':2025},
        'confirmed':'The Nature2025 Methods say the EVB simulations follow the protocol described in reference50. The supplied supplementary Table3 reports enzyme barriers, not a reference calibration.',
        'next_action':'Use the updated archived QFEP model for the native reconstruction attempt. Audit its solution-reference calibration against the historical Hong2018 tables; do not mix old225/−324 parameters with newer100.4/−110 force-field terms.' ,
        'missing':['Original binary energy outputs and native QFEP results for numerical parity; the QFEP analysis input and its shift/coupling are now recovered.',
                   'Updated-model reference-system inputs/trajectories and reaction free-energy evidence. Historical Hong2018 aqueous-reference definition and21.2 activation target are located, with the source substrate-naming discrepancy documented.',
                   'Reference-system structures/topology/FEP and calibration data if available.'],
        'changed_model_note':'Native Q6 SCAAS/LRF parameters are a comparison reference, not automatically transferable to the changed finite-droplet/direct-Coulomb OpenMM model.',
        'current_fit_status':'The13.2 kcal/mol target-matched illustration is not reference calibration or independent validation.'}

if __name__=='__main__':print(json.dumps(audit(),indent=2))
