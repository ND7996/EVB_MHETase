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
    reviewed_main=json.loads((ROOT/'docs/reference50_main_review.json').read_text())
    return {'reviewed_protocol_main_article':reviewed_main,'reviewed_protocol_supporting_information':reviewed_si,'schema':'kemp_reference_calibration_audit_v1','engine':'OpenMM through EVBOpenMM; no Q6 production is run by this project.',
        'cases':cases,'candidate_analysis_or_calibration_files':analysis_files,
        'reference_calibration_recovered':False,
        'paper_methods_reference':{'number':50,'doi':'10.1021/jacs.4c09428','title':'Enzyme enhancement through computational stability design targeting NMR-determined catalytic hotspots','authors':'Gutierrez-Rus et al.','year':2025},
        'confirmed':'The Nature2025 Methods say the EVB simulations follow the protocol described in reference50. The supplied supplementary Table3 reports enzyme barriers, not a reference calibration.',
        'next_required_source':'Main article and SI reviewed. Inspect EVB/analysis data at Zenodo12666978 and the reference18 calibration method (Risso et al.,Chemical Science2020,11,6134-6148).' ,
        'missing':['Original QFEP analysis input/output including state shift, off-diagonal functional form, all coupling parameters and reconstruction settings.',
                   'Reference reaction definition: substrate/base identities and protonation, solvent, temperature, reference activation and reaction free energies with sources.',
                   'Reference-system structures/topology/FEP and calibration data if available.'],
        'changed_model_note':'Native Q6 SCAAS/LRF parameters are a comparison reference, not automatically transferable to the changed finite-droplet/direct-Coulomb OpenMM model.',
        'current_fit_status':'The13.2 kcal/mol target-matched illustration is not reference calibration or independent validation.'}

if __name__=='__main__':print(json.dumps(audit(),indent=2))
