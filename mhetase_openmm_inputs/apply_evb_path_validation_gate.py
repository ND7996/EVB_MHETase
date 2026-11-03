"""Add the mapped P3 path-checkpoint contract to the MHETase EVB records.

This edits input metadata and a fail-closed record loader only. It does not
build a System, evaluate forces/energies, or run molecular calculations.
"""
import json
from pathlib import Path

ROOT = Path(r"D:\MHETase")
PKG = ROOT / "mhetase_openmm_inputs"
AUDIT = PKG / "p3_R_I_P_reactive_geometry_audit.json"
record_paths = [
    PKG / "evb_parameter_fit_record.template.json",
    PKG / "evb_parameter_fit_record.json",
    PKG / "p3_evb_parameter_fit_record.template.json",
    PKG / "p3_evb_parameter_fit_record.json",
]
audit = json.loads(AUDIT.read_text(encoding="utf-8"))

def ref(label, state):
    return audit["atom_mapping"][label][state]

path_gate = {
    "status": "reference_geometry_only_path_validation_pending",
    "reference_geometry_audit": AUDIT.name,
    "reference_geometry_sha256": __import__("hashlib").sha256(AUDIT.read_bytes()).hexdigest(),
    "atom_map": audit["inputs"]["atom_map"],
    "atom_map_sha256": audit["inputs"]["atom_map_sha256"],
    "structure_sources": audit["inputs"]["structures"],
    "geometry_is_energy_or_path_validation": False,
    "atom_mapped_proton_route": {
        "R_water_H2": ref("water_H2", "R"),
        "I_His_HE2": ref("water_H2", "I"),
        "P_Ser_HG": ref("water_H2", "P"),
    },
    "reference_observables_angstrom": {
        "water_O_to_mobile_H": {
            "atom_references": {
                s: [ref("water_O", s), ref("water_H2", s)] for s in ("R", "I", "P")
            },
            "values": {s: audit["distances_angstrom"][s]["water_O_to_relay_H2"] for s in ("R", "I", "P")},
        },
        "His_NE2_to_mobile_H": {
            "atom_references": {
                "R": [ref("His_NE2", "R"), ref("water_H2", "R")],
                "I": [ref("His_NE2", "I"), ref("water_H2", "I")],
                "P": [ref("His_NE2", "P"), ref("water_H2", "P")],
            },
            "values": {s: audit["distances_angstrom"][s]["His_NE2_to_relay_H2"] for s in ("R", "I", "P")},
        },
        "Ser_O_to_mobile_H": {
            "atom_references": {
                s: [ref("O1", s), ref("water_H2", s)] for s in ("R", "I", "P")
            },
            "values": {s: audit["distances_angstrom"][s]["leaving_O1_to_relay_H2"] for s in ("R", "I", "P")},
        },
        "C1_to_attacking_oxygen": {
            "atom_references": {
                s: [ref("C1", s), ref("water_O", s)] for s in ("R", "I", "P")
            },
            "values": {s: audit["distances_angstrom"][s]["C1_to_attacking_water_O"] for s in ("R", "I", "P")},
        },
        "C1_to_leaving_oxygen": {
            "atom_references": {
                s: [ref("C1", s), ref("O1", s)] for s in ("R", "I", "P")
            },
            "values": {s: audit["distances_angstrom"][s]["C1_to_leaving_O1"] for s in ("R", "I", "P")},
        },
        "C1_to_persistent_O2": {
            "atom_references": {
                s: [ref("C1", s), ref("O2", s)] for s in ("R", "I", "P")
            },
            "values": {s: audit["distances_angstrom"][s]["C1_to_persistent_carbonyl_O2"] for s in ("R", "I", "P")},
        },
    },
    "required_two_state_path_checks": [
        "Whether the mobile proton leaves water, occupies His NE2 transiently, and reaches Ser O in the mapped order.",
        "Whether water O-C1 formation and C1-Ser O cleavage track the reference path together.",
        "Whether the C1-O2 valence/charge response reaches the reference tetrahedral/oxyanion region.",
        "Whether the path contains a metastable intermediate basin; decide state-count from energetic/path evidence, not the PDB label.",
    ],
    "acceptance_criteria": None,
    "path_energy_or_trajectory_files": [],
    "two_state_model_decision": "not_assessed_pending_method_matched_path_evidence",
    "reviewed_by": None,
    "review_notes": None,
}
for path in record_paths:
    data = json.loads(path.read_text(encoding="utf-8"))
    data.setdefault("validation", {})["mechanism_path_validation"] = path_gate
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

builder = PKG / "build_mhetase_evb.py"
source = builder.read_text(encoding="utf-8")
needle = '    reference_ids = set(validation["reference_data_ids"])\n'
insert = '''    reference_ids = set(validation["reference_data_ids"])
    if validation.get("status") == "reviewed_validated":
        path_check = validation.get("mechanism_path_validation", {})
        required_observables = {
            "water_O_to_mobile_H",
            "His_NE2_to_mobile_H",
            "Ser_O_to_mobile_H",
            "C1_to_attacking_oxygen",
            "C1_to_leaving_oxygen",
            "C1_to_persistent_O2",
        }
        if path_check.get("status") != "reviewed_pass_two_state":
            raise ValueError(
                "A reviewed EVB record must pass the mapped His-relay/C1-O2 path check "
                "before it can be marked reviewed_validated."
            )
        if not path_check.get("path_energy_or_trajectory_files") or not path_check.get("reviewed_by"):
            raise ValueError("Path validation must cite method-matched path/energy evidence and reviewer(s).")
        if not path_check.get("acceptance_criteria") or not required_observables.issubset(
            set(path_check.get("verified_observables", []))
        ):
            raise ValueError("Path validation must document criteria and all six required observables.")
        if path_check.get("two_state_model_decision") != "two_state_supported":
            raise ValueError("The reviewed path evidence must explicitly support the two-state model.")
'''
if 'required_observables = {' not in source:
    if needle not in source:
        raise RuntimeError("Could not locate the parameter-record validation insertion point")
    builder.write_text(source.replace(needle, insert), encoding="utf-8")

p3_builder = PKG / "build_p3_mhetase_evb.py"
p3_source = p3_builder.read_text(encoding="utf-8")
p3_needle = "        ref_ids = set(validation['reference_data_ids'])\n"
p3_insert = '''        path_check = validation.get('mechanism_path_validation', {})
        required_observables = {
            'water_O_to_mobile_H',
            'His_NE2_to_mobile_H',
            'Ser_O_to_mobile_H',
            'C1_to_attacking_oxygen',
            'C1_to_leaving_oxygen',
            'C1_to_persistent_O2',
        }
        if path_check.get('status') != 'reviewed_pass_two_state':
            raise ValueError('Final P3 validation requires a reviewed pass on the mapped His-relay/C1-O2 path gate.')
        path_refs = path_check.get('reference_data_ids')
        path_files = path_check.get('path_energy_or_trajectory_files')
        if not isinstance(path_refs, list) or not path_refs:
            raise ValueError('P3 path validation must cite method-matched reference data IDs.')
        if not isinstance(path_files, list) or not path_files or not path_check.get('reviewed_by'):
            raise ValueError('P3 path validation must cite path/energy files and reviewer(s).')
        if not path_check.get('acceptance_criteria') or not required_observables.issubset(
            set(path_check.get('verified_observables', []))
        ):
            raise ValueError('P3 path validation must document criteria and all six required observables.')
        if path_check.get('two_state_model_decision') != 'two_state_supported':
            raise ValueError('P3 path evidence must explicitly support the concerted two-state model.')
        if not set(path_refs).issubset(set(validation.get('reference_data_ids', []))):
            raise ValueError('P3 path reference IDs must be included in validation.reference_data_ids.')
        for evidence in path_files:
            evidence_path = Path(evidence)
            if not evidence_path.is_absolute():
                evidence_path = args.parameters.parent / evidence_path
            if not evidence_path.is_file():
                raise FileNotFoundError(f'Missing P3 path-validation evidence file: {evidence_path}')
        ref_ids = set(record.get('validation', {}).get('reference_data_ids', []))
'''
if 'P3 path validation must cite method-matched reference data IDs.' not in p3_source:
    if p3_needle not in p3_source:
        raise RuntimeError('Could not locate the P3 parameter-record validation insertion point')
    p3_builder.write_text(p3_source.replace(p3_needle, p3_insert), encoding='utf-8')
print(json.dumps({
    "updated_records": [str(p) for p in record_paths],
    "updated_loaders": [str(builder), str(p3_builder)],
}, indent=2))
