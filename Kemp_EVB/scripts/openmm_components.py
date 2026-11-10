"""Replay published Q6 reactive Morse terms in OpenMM, not a full enzyme model."""
from pathlib import Path
import csv
import json
import math
import openmm as mm
from openmm import unit as u
from kemp_inputs import audit_case


def evaluate_morse(d_kcal,a_per_angstrom,r0_angstrom,distances_angstrom):
    system=mm.System();system.addParticle(12.01);system.addParticle(1.008)
    f=mm.CustomBondForce('D*(exp(-2*a*(r-r0))-2*exp(-a*(r-r0)))')
    for key in ('D','a','r0'):f.addPerBondParameter(key)
    f.addBond(0,1,[d_kcal*4.184,a_per_angstrom*10,r0_angstrom/10]);system.addForce(f)
    integrator=mm.VerletIntegrator(.00025);context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
    rows=[]
    for r in distances_angstrom:
        context.setPositions([[0,0,0],[r/10,0,0]]*u.nanometer)
        state=context.getState(getEnergy=True,getForces=True)
        energy=state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)/4.184
        force=state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)[1,0]/41.84
        exponential=math.exp(-a_per_angstrom*(r-r0_angstrom))
        reference=d_kcal*(exponential**2-2*exponential)
        reference_force=-2*d_kcal*a_per_angstrom*(exponential-exponential**2)
        if abs(energy-reference)>1e-7 or abs(force-reference_force)>1e-6:raise RuntimeError('OpenMM/Q6-form analytic mismatch.')
        rows.append({'distance_angstrom':float(r),'openmm_energy_kcal_mol':float(energy),
                     'q6_form_reference_energy_kcal_mol':float(reference),'force_kcal_mol_angstrom':float(force)})
    del context,integrator
    return rows


def run(case,output):
    output.mkdir(parents=True,exist_ok=False);data=audit_case(case);allrows=[]
    for term in data['morse_terms']:
        r0=term['r0_angstrom'];distances=[r0-.2+i*.04 for i in range(61)]
        for row in evaluate_morse(term['De_kcal_mol'],term['alpha_per_angstrom'],r0,distances):allrows.append({'bond_type':term['type'],**row})
    with (output/'morse_components.csv').open('w',newline='') as h:
        writer=csv.DictWriter(h,fieldnames=list(allrows[0]));writer.writeheader();writer.writerows(allrows)
    summary={'status':'openmm_component_replay_passed','case':case,'morse_terms':data['morse_terms'],'samples':len(allrows),
             'openmm_version':mm.__version__,'scope':'Only each published reactive Morse component is replayed. No enzyme environment, bonded network, nonbonded terms, coupling, MD or PMF.',
             'q6_energy_convention':'D*(exp(-2*a*dr)-2*exp(-a*dr)); minimum -D, not zero.',
             'reference':'Q6 commit f04f99ed0722be0611f22dd963263bcc5bc78290 src/bondene.f90 subroutine qbond; compare against its algebra, not an executed Q6 Context.'}
    (output/'component_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    # Original SVG drawn from evaluated components; no publisher artwork.
    colors=['#1769aa','#df7926','#34884d'];paths=[];labels=[]
    for color,term in zip(colors,data['morse_terms']):
        rows=[r for r in allrows if r['bond_type']==term['type']];r0=term['r0_angstrom'];d=term['De_kcal_mol']
        points=' '.join(f'{70+(r["distance_angstrom"]-r0+.2)/2.4*650:.2f},{330-(r["openmm_energy_kcal_mol"]+150)/150*230:.2f}' for r in rows)
        paths.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{points}"/>')
        labels.append(f'<text x="80" y="{75+22*len(labels)}" fill="{color}">Type {term["type"]}: De={d:g} kcal/mol, r0={r0:g} A</text>')
    svg='<svg xmlns="http://www.w3.org/2000/svg" width="850" height="450"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" font-size="15"><text x="55" y="30">OpenMM replay of published Morse components; not an enzyme profile</text><path d="M70 120 V330 H735" stroke="#333" fill="none"/>'+''.join(paths+labels)+'<text x="180" y="385">Bond extension from equilibrium: -0.2 to +2.2 A</text><text x="80" y="420">Y: component potential (kcal/mol), -150 at bottom to 0 at top; minima are -De.</text></g></svg>'
    (output/'morse_components.svg').write_text(svg)
    print(json.dumps(summary,indent=2))
