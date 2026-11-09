"""Independent OpenMM implementation of the seven-atom EVB3.2 restriction.

Equations/coefficients are taken from the versioned Voth-group RAPTOR native
reference recorded in the parameter JSON. This is not a port of dynamic bulk
MS-EVB: there are only two waters and no environment. Compare against native
RAPTOR energies AND forces before using any output. No empirical barrier target.
"""
from pathlib import Path
import json
import math
import re
import openmm
from openmm import unit
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
PARAMETER_FILE=ROOT/'inputs/voth_msevb32_cluster_parameters.json'
PARAMS=json.loads(PARAMETER_FILE.read_text())
ATOM_NAMES=('O1','H1','H2','H3','O2','H4','H5')


def _switch(r,rs,rc):
    return f'select(step({r}-{rc}),0,select(step({r}-{rs}),1-(({r}-{rs})^2*(3*{rc}-{rs}-2*{r}))/({rc}-{rs})^3,1))'


def diagonal_force(product=False):
    p=PARAMS
    hyd=[4,2,5,6] if product else [0,1,2,3]
    wat=[0,1,3] if product else [4,5,6]
    terms=[]
    def distance(i,j):return f'(10*distance(p{i+1},p{j+1}))'
    for oxygen,hs,values,kind in [(hyd[0],hyd[1:],p['hydronium'],'hyd'),(wat[0],wat[1:],p['water'],'wat')]:
        for h in hs:
            r=distance(oxygen,h)
            if kind=='hyd':terms.append(f"{values['morse_de']}*(1-exp(-{values['morse_a']}*({r}-{values['morse_r0']})))^2")
            else:terms.append(f"{values['bond_k']}*({r}-{values['bond_r0']})^2")
        for a in range(len(hs)):
            for b in range(a+1,len(hs)):
                theta=f'angle(p{hs[a]+1},p{oxygen+1},p{hs[b]+1})'
                terms.append(f"{values['angle_k']}*({theta}-{math.radians(values['angle_degrees'])})^2")
    for i in hyd:
        for j in wat:
            r=distance(i,j)
            vi=p['hydronium'];vj=p['water']
            qi=vi['oxygen_charge'] if i==hyd[0] else vi['hydrogen_charge']
            qj=vj['oxygen_charge'] if j==wat[0] else vj['hydrogen_charge']
            ei=vi['oxygen_epsilon'] if i==hyd[0] else vi['hydrogen_epsilon']
            ej=vj['oxygen_epsilon'] if j==wat[0] else vj['hydrogen_epsilon']
            si=vi['oxygen_sigma'] if i==hyd[0] else vi['hydrogen_sigma']
            sj=vj['oxygen_sigma'] if j==wat[0] else vj['hydrogen_sigma']
            eps=math.sqrt(ei*ej);sig=(si+sj)/2
            if i==hyd[0] and j!=wat[0]:
                eps=p['water_hydrogen_hydronium_oxygen_pair']['epsilon'];sig=p['water_hydrogen_hydronium_oxygen_pair']['sigma']
            terms.append(f"{p['coulomb_constant_kcal_angstrom_mol_e2']*qi*qj}/{r}")
            if eps and sig:terms.append(f'4*{eps}*(({sig}/{r})^12-({sig}/{r})^6)')
    rep=p['repulsion'];roo=distance(hyd[0],wat[0])
    for h in hyd[1:]:
        rd=distance(hyd[0],h);ra=distance(wat[0],h)
        q2=f'(({rd}^2+{ra}^2)/2-{roo}^2/4)'
        terms.append(f"{rep['B']}*exp(-{rep['b']}*({roo}-{rep['d_oo']}))*exp(-{rep['b_prime']}*{q2})*{_switch(roo,rep['oo_switch_start'],rep['oo_switch_end'])}")
        terms.append(f"{rep['C']}*exp(-{rep['c']}*({ra}-{rep['d_oh']}))*{_switch(ra,rep['oh_switch_start'],rep['oh_switch_end'])}")
    force=openmm.CustomCompoundBondForce(7,'4.184*('+'+'.join(terms)+')')
    force.addBond(list(range(7)),[])
    return force


def coupling_force(amplitude_kcal_mol=None):
    p=PARAMS['coupling']
    amplitude=p['native_amplitude_kcal_mol'] if amplitude_kcal_mol is None else amplitude_kcal_mol
    expression=("4.184*A*(1+P*exp(-k*(R-D)^2))*(0.5*(1-tanh(beta*(R-R0)))+Pp*exp(-alpha*(R-r0)))*exp(-gamma*q2);"
        "q2=(rd^2+ra^2)/2-R^2/4;R=10*distance(p1,p3);rd=10*distance(p1,p2);ra=10*distance(p3,p2)")
    force=openmm.CustomCompoundBondForce(3,expression)
    for key,value in [('A',amplitude),('P',p['P']),('k',p['k']),('D',p['D_oo']),('beta',p['beta']),('R0',p['R0_oo']),('Pp',p['P_prime']),('alpha',p['alpha']),('r0',p['r0_oo']),('gamma',p['gamma'])]:
        force.addGlobalParameter('voth_'+key,float(value))
        # Prefix parameter symbols without altering function/coordinate names.
        expression=re.sub(r'\b'+re.escape(key)+r'\b','voth_'+key,expression)
    force.setEnergyFunction(expression)
    force.addBond([0,2,4],[])
    return force


def build_system(amplitude_kcal_mol=None):
    system=openmm.System()
    for name in ATOM_NAMES:system.addParticle((15.9994 if name.startswith('O') else 1.008)*unit.dalton)
    cv=openmm.CustomCVForce('(VR+VP-sqrt((VR-VP)^2+4*H^2))/2')
    cv.addCollectiveVariable('VR',diagonal_force())
    cv.addCollectiveVariable('VP',diagonal_force(product=True))
    cv.addCollectiveVariable('H',coupling_force(amplitude_kcal_mol))
    system.addForce(cv)
    return system


class Evaluator:
    def __init__(self, amplitude_kcal_mol=None):
        self.system=build_system(amplitude_kcal_mol)
        self.integrator=openmm.VerletIntegrator(.00025)
        self.context=openmm.Context(self.system,self.integrator,openmm.Platform.getPlatformByName('Reference'))
    def evaluate(self,positions_nm,amplitude_kcal_mol=None):
        if amplitude_kcal_mol is not None:
            # CustomCV globals are synchronized with its inner Context by OpenMM.
            self.context.setParameter('voth_A',float(amplitude_kcal_mol))
        xyz=np.asarray(positions_nm,dtype=float)
        if xyz.shape!=(7,3) or not np.isfinite(xyz).all():
            raise ValueError('This model requires seven finite positions in nm.')
        if max(np.linalg.norm(a-b) for a in xyz for b in xyz)>=.9:
            raise ValueError('The isolated reference restriction requires all pair separations below 0.9 nm.')
        self.context.setPositions(xyz*unit.nanometer)
        state=self.context.getState(getEnergy=True,getForces=True)
        energy=state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)/4.184
        forces=state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole/unit.nanometer)/41.84
        return float(energy),np.asarray(forces)
