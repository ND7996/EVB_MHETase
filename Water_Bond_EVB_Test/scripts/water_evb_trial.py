#!/usr/bin/env python3
"""Explicitly selected generic EVBOpenMM water smoke-test modes."""
from __future__ import annotations
import argparse, csv, json, os, sys
from pathlib import Path
import openmm
from openmm import unit
from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "inputs"
P = json.loads((INP / "water_test_parameters.json").read_text())
NAMES = P["atom_order"]
ELEMENTS = ("O","H","H","O","H","H")

def _atom_mapping():
    """Map the same six atom identities in original and relaxed endpoints."""
    return {("reactant", "A", 1, a): ("product", "A", 1, a) for a in NAMES}

def build():
    source = os.environ.get("EVBOPENMM_SRC")
    if not source or not (Path(source)/"src"/"evbopenmm").is_dir():
        raise RuntimeError("Set EVBOPENMM_SRC to the EVBOpenMM source checkout; see README.md.")
    systems = {}
    for name in ("reactant","product"):
        data = P["states"][name]
        bonds = P["reactant_bonds_zero_based"] if name == "reactant" else P["product_bonds_zero_based"]
        s = openmm.System()
        for m in P["masses_da"]: s.addParticle(float(m)*unit.dalton)
        bf = openmm.HarmonicBondForce()
        for i,j in bonds:
            bf.addBond(i,j,P["bond_length_nm"]*unit.nanometer,
                P["bond_k_kj_mol_nm2"]*unit.kilojoules_per_mole/unit.nanometer**2)
        s.addForce(bf)
        af = openmm.HarmonicAngleForce()
        for i,j,k,theta in data["angles"]:
            af.addAngle(i,j,k,theta*unit.radian,
                P["angle_k_kj_mol_rad2"]*unit.kilojoules_per_mole/unit.radian**2)
        s.addForce(af)
        nb = openmm.NonbondedForce()
        nb.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
        for element,q in zip(ELEMENTS,data["charges_e"]):
            sig = P["oxygen_sigma_nm"] if element=="O" else P["hydrogen_sigma_nm"]
            eps = P["oxygen_epsilon_kj_mol"] if element=="O" else P["hydrogen_epsilon_kj_mol"]
            nb.addParticle(q*unit.elementary_charge,sig*unit.nanometer,eps*unit.kilojoules_per_mole)
        adj = {i:set() for i in range(6)}
        for i,j in bonds: adj[i].add(j); adj[j].add(i)
        ex = set()
        for i in range(6):
            for j in adj[i]:
                ex.add(tuple(sorted((i,j))))
                for k in adj[j]:
                    if k != i: ex.add(tuple(sorted((i,k))))
        for i,j in sorted(ex):
            nb.addException(i,j,0.0*unit.elementary_charge**2,1.0*unit.nanometer,0.0*unit.kilojoules_per_mole)
        s.addForce(nb)
        systems[name]=s
    mapping = _atom_mapping()
    m = P["morse_test_only"]
    morse = MorseBondParameter(r0_nm=m["r0_nm"],de_kj_mol=m["de_kj_mol"],alpha_per_nm=m["alpha_per_nm"])
    soft = {k:tuple(v) for k,v in P["softpair_test_only"].items()}
    evb = EVBSystem(reactant=INP/"reactant.pdb",product=INP/"product.pdb",
        atom_mapping=mapping,prebuilt_state_systems=systems,auto_build_forces=False,
        reactive_morse_parameters=morse,softpair_parameters_by_atom_type=soft,verbose=True)
    evb.build_reactive_forces(reactive_morse_parameters=morse,
        soft_pair_parameters_by_atom_type=soft,state_dependent_exclusion_patches=True,
        mm_cutoff_distance=2.0,qm_cutoff_distance=9.9)
    return evb

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode",required=True,choices=("prepare","fep-smoke","adiabatic-smoke"))
    ap.add_argument("--output",type=Path)
    ap.add_argument("--confirm-test-only-parameters",action="store_true")
    a=ap.parse_args()
    out=a.output or ROOT/"outputs"/a.mode
    out.mkdir(parents=True,exist_ok=True)
    if a.mode=="adiabatic-smoke" and not a.confirm_test_only_parameters:
        ap.error("adiabatic-smoke requires --confirm-test-only-parameters")
    e=build()
    reactive=e.get_forming_breaking_bond_pairs()
    if len(reactive)!=2: raise RuntimeError(f"Expected 2 reactive pairs, detected {len(reactive)}")
    if a.mode=="prepare":
        reports=e.validate_diabat_topology(raise_on_error=True)
        for name,s in e.build_state_systems().items():
            (out/f"{name}_system.xml").write_text(openmm.XmlSerializer.serialize(s))
        summary={"atoms":{n:e.states[n].n_atoms for n in e.state_names},
            "reactive_pairs":[repr(x) for x in reactive],"audit_states":list(reports),
            "test_parameters_only":True}
        (out/"prepare_summary.json").write_text(json.dumps(summary,indent=2))
        print(json.dumps(summary,indent=2))
    elif a.mode=="fep-smoke":
        records=e.collect_mapping_fep_samples(lambda_schedule=(1.0,0.5,0.0),
            equilibration_steps=10,production_steps=30,sample_interval=10,
            temperature=300.0,timestep=0.25,friction=1.0,random_seed=2026)
        with (out/"raw_fep_smoke.csv").open("w",newline="") as f:
            w=csv.writer(f); w.writerow(["window","lambda_R","lambda_P","step","V_eff_kJ","dV_kJ","V_R_kJ","V_P_kJ"])
            for r in records:
                for x in r.samples: w.writerow([r.index,*r.lambda_values,x.md_step,
                    x.effective_energy_kj_mol,x.reaction_coordinate_kj_mol,*x.state_energies_kj_mol])
        print(f"Saved raw smoke samples to {out/'raw_fep_smoke.csv'}; not thermodynamic results.")
    else:
        c=P["adiabatic_coupling_test_only"]
        result=e.run_adiabatic_md(coupling_amplitude_kj_mol=c["H12_kj_mol"],
            coupling_width_per_kj2_mol2=c["mu_per_kj2_mol2"],diabatic_offset_kj_mol=c["alpha_kj_mol"],
            temperature_kelvin=300.0,friction_per_ps=1.0,timestep_fs=0.25,
            equilibration_steps=10,production_steps=50,report_interval_steps=10,
            minimise_first=True,random_seed=2026,output_directory=out)
        print(result["summary"])
        print("Placeholder coupling only: do not interpret chemically.")
    return 0

if __name__=="__main__": sys.exit(main())
