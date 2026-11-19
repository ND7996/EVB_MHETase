"""Build a GENUINE full-OPLS periodic enzyme bundle from the TS-analog-derived NAC pose (tsa_complex,
C2-C6=2.36A), matching bundle_periodic_opls_enz's construction exactly except for the pose. Tracks the
forming C2-C6 distance through build -> solvate -> serialize so we can see if parameterization/build
already relaxes the near-attack geometry. Run LOCALLY (needs OpenFF)."""
import sys, json
from pathlib import Path
import numpy as np
from openmm import app, unit

HERE = Path("/home/martin/repos/EVBOpenMM/tools/chorismate_mutase")
sys.path.insert(0, "/home/martin/repos/EVBOpenMM/src")
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / "enzyme"))
from evbopenmm.prep import EVBPreparation
import chorismate_config as cfg
from build_enzyme_bundle import enzyme_state_inputs, enzyme_atom_mapping, enzyme_morse_map

INPUTS = HERE / "enzyme" / "tsa_complex"                     # NAC pose (C2-C6 2.36A)
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "enzyme" / "bundle_periodic_opls_enz_nac"
OUT.mkdir(parents=True, exist_ok=True)
cache = OUT / "openff_cache"; cache.mkdir(exist_ok=True)

def cc(evb_or_top_pos):
    top, pos = evb_or_top_pos
    sub = {a.name: a.index for a in top.atoms() if a.residue.name == "SUB"}
    p = np.array([[v.x, v.y, v.z] for v in pos.value_in_unit(unit.nanometer)]) * 10.0  # -> Angstrom
    return round(float(np.linalg.norm(p[sub["C2"]] - p[sub["C6"]])), 2)

print(f"[nac-build] state_inputs = {enzyme_state_inputs(INPUTS)}", flush=True)
prep = EVBPreparation(
    state_inputs=enzyme_state_inputs(INPUTS),
    atom_mapping=enzyme_atom_mapping(INPUTS),
    ligand_charges=dict(cfg.LIGAND_CHARGES),
    ligand_sdf_files=cfg.ligand_sdf_files_opls(),
    ligand_ffld_files=cfg.ligand_ffld_files(),
    force_field="opls-aam",
    reactive_morse_parameters=enzyme_morse_map(),
    softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
    parameterization_output=cache,
    auto_build_forces=False,
    create_system_options={"constraints": app.HBonds},
)
evb = prep.build_system()
mod = evb._modellers[evb._evb_system_source_state]
print(f"[nac-build] built: states={evb.state_names}  C2-C6 after build = {cc((mod.topology, mod.positions))} A", flush=True)

solv = evb.solvate_periodic_box_states(padding=1.2 * unit.nanometer, neutralize=True,
                                       nonbonded_cutoff=1.0, rebuild_forces=False)
mod = evb._modellers[evb._evb_system_source_state]
print(f"[nac-build] C2-C6 after solvate = {cc((mod.topology, mod.positions))} A", flush=True)

prep.atom_mapping = cfg.complete_atom_mapping(evb, enzyme_atom_mapping(INPUTS))
prep.serialize(evb, output_directory=OUT, write_bundle_json=True)
box = evb._states[evb._evb_system_source_state].topology.getPeriodicBoxVectors()
box_nm = [[box[i][j].value_in_unit(unit.nanometer) for j in range(3)] for i in range(3)]
(OUT / "pme_metadata.json").write_text(json.dumps({
    "electrostatics_mode": solv.get("electrostatics_mode", "per_state"),
    "nonbonded_cutoff_nm": 1.0, "padding_nm": 1.2, "box_vectors_nm": box_nm,
    "net_charge_e": float(solv.get("net_charge_e", 0.0)),
    "ewald_error_tolerance": 5e-4, "reference_state": "reactant"}, indent=2))

# final serialized pose
p = app.PDBxFile(str(OUT / "states" / "reactant" / "prepared.cif"))
print(f"[nac-build] C2-C6 in serialized bundle = {cc((p.topology, p.positions))} A", flush=True)
print(f"[nac-build] DONE -> {OUT}", flush=True)
