"""Summarize P3 disulfide charge/term conflicts and the active R graph audit.

Consumes prior static audits only. Does not patch parameters or build a System.
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(r"D:\MHETase")
WORK = ROOT / "mhetase_openmm_inputs"
ALIGN = WORK / "p3_ffld_alignment_audit.json"
CYX = WORK / "p3_cyx_patch_audit.json"
CYX_REFERENCE = WORK / "p3_cyx_reference_system.json"
TOPOLOGY = WORK / "p3_mae_ffld_topology_comparison.json"
GEOMETRY = WORK / "p3_disulfide_geometry_audit.json"
OUT = WORK / "p3_disulfide_charge_reconciliation.json"
MD = WORK / "p3_disulfide_charge_reconciliation.md"


def main() -> None:
    align = json.loads(ALIGN.read_text(encoding="utf-8"))
    cyx = json.loads(CYX.read_text(encoding="utf-8"))
    cyx_reference = json.loads(CYX_REFERENCE.read_text(encoding="utf-8"))
    topology = json.loads(TOPOLOGY.read_text(encoding="utf-8"))
    geometry = json.loads(GEOMETRY.read_text(encoding="utf-8"))

    residue_deltas: dict[str, float] = defaultdict(float)
    for item in cyx["cyx_reference_vs_ffld"]["nonidentical_atom_parameters"]:
        residue_deltas[item["residue"]] += item["delta_charge_e"]

    ffld_residue_charge: dict[str, float] = defaultdict(float)
    for atom in cyx["p3_cys_parameter_rows"]:
        residue = f"CYS{atom['resid']}"
        if residue in residue_deltas:
            ffld_residue_charge[residue] += atom["ffld"]["charge"]
    cyx_residue_charge: dict[str, float] = defaultdict(float)
    for atom in cyx_reference["atoms"]:
        residue = f"CYS{atom['source_atom_reference'][1]}"
        if residue in residue_deltas:
            cyx_residue_charge[residue] += atom["charge_e"]
    cyx_atom_charge = {
        (f"CYS{atom['source_atom_reference'][1]}", atom["source_atom_reference"][2]): atom["charge_e"]
        for atom in cyx_reference["atoms"]
    }
    backbone_names = {"N", "H", "CA", "HA", "C", "O"}
    sidechain_charge_comparison = []
    for residue in sorted(residue_deltas, key=lambda name: int(name[3:])):
        rows = [atom for atom in cyx["p3_cys_parameter_rows"] if f"CYS{atom['resid']}" == residue]
        ffld_backbone = sum(atom["ffld"]["charge"] for atom in rows if atom["name"] in backbone_names)
        ffld_sidechain = sum(atom["ffld"]["charge"] for atom in rows if atom["name"] not in backbone_names)
        cyx_backbone = sum(cyx_atom_charge[(residue, atom["name"])] for atom in rows if atom["name"] in backbone_names)
        cyx_sidechain = sum(cyx_atom_charge[(residue, atom["name"])] for atom in rows if atom["name"] not in backbone_names)
        sidechain_charge_comparison.append({
            "residue": residue,
            "FFLD_backbone_charge_sum_e": ffld_backbone,
            "OPLS_CYX_backbone_charge_sum_e": cyx_backbone,
            "FFLD_sidechain_charge_sum_e": ffld_sidechain,
            "OPLS_CYX_sidechain_charge_sum_e": cyx_sidechain,
            "FFLD_RS_minus_comments": [atom["ffld"]["comment"] for atom in rows
                                       if atom["name"] in {"CB", "HB2", "HB3", "SG"}],
        })
    residue_charge_comparison = [
        {
            "residue": resid,
            "linked_disulfide_residue": True,
            "FFLD_residue_partial_charge_sum_e": ffld_residue_charge[resid],
            "OPLS_CYX_reference_partial_charge_sum_e": cyx_residue_charge[resid],
            "candidate_delta_e": cyx_residue_charge[resid] - ffld_residue_charge[resid],
            "interpretation": "local residue charge comparison only; candidate source is not approved for P3",
        }
        for resid in sorted(residue_deltas, key=lambda name: int(name[3:]))
    ]

    pairs = []
    for item in align["pdb_disulfide_parameter_records"]:
        atom_a, atom_b = item["atom_i"], item["atom_j"]
        residue_a, residue_b = atom_a.split(":")[0], atom_b.split(":")[0]
        charge_a = item["ffld_i"]["partial_charge_e"]
        charge_b = item["ffld_j"]["partial_charge_e"]
        delta_a, delta_b = residue_deltas[residue_a], residue_deltas[residue_b]
        pairs.append({
            "atoms": [atom_a, atom_b],
            "FFLD_SG_charges_e": [charge_a, charge_b],
            "FFLD_SG_pair_charge_e": charge_a + charge_b,
            "candidate_CYX_charge_delta_by_residue_e": {residue_a: delta_a, residue_b: delta_b},
            "candidate_pair_charge_delta_e": delta_a + delta_b,
            "interpretation": "FFLD labels both linked SG atoms as RS-. The CYX source shifts each linked CYS residue by +1 e. This is candidate evidence only; full source, protonation, and charge review is required.",
        })

    comparison = cyx["cyx_reference_vs_ffld"]["bonded_term_comparison_within_disulfide_residues"]
    term_counts = {
        family: {key: value for key, value in records.items() if key.endswith("count")}
        for family, records in comparison.items()
    }
    total_delta = cyx["cyx_reference_vs_ffld"]["total_charge_delta_e_over_five_disulfide_pairs"]
    raw_charge = align["ffld_counts"]["summed_partial_charge_e"]
    reported_charge = align["ffld_counts"]["reported_total_charge_e"]

    assert len(pairs) == 5 and len(residue_deltas) == 10
    assert all(abs(value - 1.0) < 1e-8 for value in residue_deltas.values())
    assert len(residue_charge_comparison) == 10
    assert all(abs(row["FFLD_residue_partial_charge_sum_e"] + 1.0) < 1e-8
               and abs(row["OPLS_CYX_reference_partial_charge_sum_e"]) < 1e-8
               for row in residue_charge_comparison)
    assert all(abs(row["FFLD_backbone_charge_sum_e"] - row["OPLS_CYX_backbone_charge_sum_e"]) < 1e-8
               and abs(row["FFLD_sidechain_charge_sum_e"] + 1.0) < 1e-8
               and abs(row["OPLS_CYX_sidechain_charge_sum_e"]) < 1e-8
               for row in sidechain_charge_comparison)
    assert all(
        abs(item["FFLD_SG_pair_charge_e"] + 1.8) < 1e-8
        and abs(item["candidate_pair_charge_delta_e"] - 2.0) < 1e-8
        for item in pairs
    )
    assert abs(total_delta - 10.0) < 1e-8
    graph = topology["graph_comparison"]
    assert graph["mae_equals_ffld"]
    assert graph["active_R_endpoint_contains_all_FFLD_edges"]
    assert len(graph["active_R_endpoint_edges_absent_from_mae_and_ffld"]) == 5

    out = {
        "schema": "p3_disulfide_charge_reconciliation_v2",
        "status": "CHARGE_ARITHMETIC_RECONCILED__DISULFIDE_PARAMETER_TRANSFER_UNRESOLVED",
        "inputs": {
            "FFLD_PDB_alignment_audit": str(ALIGN),
            "CYX_patch_comparison_audit": str(CYX),
            "CYX_reference_system": str(CYX_REFERENCE),
            "MAE_FFLD_topology_comparison": str(TOPOLOGY),
            "disulfide_geometry_audit": str(GEOMETRY),
        },
        "pairwise_charge_evidence": pairs,
        "linked_cysteine_residue_charge_comparison": residue_charge_comparison,
        "linked_cysteine_backbone_vs_sidechain_charge_comparison": sidechain_charge_comparison,
        "charge_summary": {
            "crosslinked_cysteine_count": 10,
            "disulfide_pair_count": 5,
            "FFLD_linked_SG_charge_each_e": -0.9,
            "FFLD_two_SG_sum_each_pair_e": -1.8,
            "candidate_CYX_charge_delta_each_CYS_e": 1.0,
            "candidate_CYX_delta_each_pair_e": 2.0,
            "candidate_CYX_total_delta_e": total_delta,
            "FFLD_total_partial_charge_e": raw_charge,
            "FFLD_reported_total_charge_e": reported_charge,
            "arithmetic_total_after_candidate_delta_e": raw_charge + total_delta,
            "formal_target_status": "not independently established; recompute from the approved complete protonation/parameter set and ion inventory",
        },
        "bonded_term_differences_within_disulfide_residues": term_counts,
        "topology_context": {
            "MAE_bonds": topology["bond_counts"]["mae"],
            "FFLD_bonds": topology["bond_counts"]["ffld"],
            "initial_structure_PDB_bonds": topology["bond_counts"]["initial_structure_openmm_pdb_topology"],
            "active_R_endpoint_PDB_bonds": topology["bond_counts"]["active_R_endpoint_openmm_pdb_topology"],
            "MAE_equals_FFLD": graph["mae_equals_ffld"],
            "active_R_endpoint_contains_all_FFLD_edges": graph["active_R_endpoint_contains_all_FFLD_edges"],
            "initial_PDB_missing_MAE_FFLD_edges": len(graph["initial_pdb_ffld_edges_missing_from_initial_pdb"]),
            "active_R_endpoint_extra_disulfides": len(graph["active_R_endpoint_edges_absent_from_mae_and_ffld"]),
        },
        "coordinate_geometry_context": {
            "status": geometry["status"],
            "active_R_endpoint_SG_SG_distance_range_angstrom": geometry["active_endpoint_summary"]["R_endpoint_SG_SG_distance_range_angstrom"],
            "active_P_endpoint_SG_SG_distance_range_angstrom": geometry["active_endpoint_summary"]["P_endpoint_SG_SG_distance_range_angstrom"],
            "maximum_R_to_P_disulfide_CB_SG_coordinate_displacement_angstrom": geometry["R_to_P_endpoint_coordinates"]["maximum_displacement_angstrom_for_disulfide_CB_SG_atoms"],
            "maximum_initial_to_endpoint_CB_SG_coordinate_displacement_angstrom": geometry["initial_to_active_R_endpoint_coordinates"]["maximum_displacement_angstrom_for_disulfide_CB_SG_atoms"],
            "scope": "structural support for retaining links only; no force-field validation",
        },
        "required_resolution": [
            "Choose one R/P force-field source and explicit protonation/ion state.",
            "Parameterize all ten cysteines and five disulfide links consistently with that source, including bonded terms, charges, and 1-4/exclusion effects.",
            "Use the active R endpoint PDB, which contains all FFLD edges plus the five disulfides; preserve the MAE/FFLD ligand and peptide-boundary graph.",
            "Recompute complete R-system charge and ion count after approved atom charges and topology are fixed.",
        ],
        "execution_boundary": "Static consolidation of existing audits only. No parameters changed; no OpenMM System/Context, energy or simulation was created.",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# P3 disulfide charge and topology reconciliation",
        "",
        f"Status: `{out['status']}`.",
        "",
        "## Pair-by-pair charge evidence",
        "",
        "The P3 input contains five S-S-linked cysteine pairs. In the FFLD log each linked SG carries -0.9 e and is labelled as an RS- atom, so each pair sums to -1.8 e. The available OPLS-AA/M CYX comparison changes each linked cysteine residue by +1.0 e, or +2.0 e per pair and +10.0 e across all ten residues.",
        "",
        "| P3 disulfide pair | FFLD SG charges (e) | FFLD SG sum (e) | CYX candidate delta (e) |",
        "|---|---:|---:|---:|",
    ]
    for item in pairs:
        lines.append(
            f"| {item['atoms'][0]}-{item['atoms'][1]} | "
            f"{item['FFLD_SG_charges_e'][0]:.1f}, {item['FFLD_SG_charges_e'][1]:.1f} | "
            f"{item['FFLD_SG_pair_charge_e']:.1f} | {item['candidate_pair_charge_delta_e']:+.1f} |"
        )
    lines += [
        "",
        f"The FFLD atom-charge sum is {raw_charge:.4f} e against its reported {reported_charge:.1f} e. Adding the CYX comparison's +10.0 e gives {raw_charge + total_delta:.4f} e arithmetically; this is not an approved system charge. Recompute total charge and ion count from the selected complete parameter set.",
        "",
        "## Full linked-cysteine residue charge check",
        "",
        "The comparison of the complete ten-atom residues sharpens the issue: each FFLD-linked CYS residue sums to −1.000 e, while the EVBOpenMM OPLS-AA/M CYX reference residue sums to 0.000 e. Thus, taking the FFLD cysteine charges unchanged would make the ten disulfide-linked residues contribute −10 e in total; the CYX reference contributes 0 e for those residues. This is evidence of a serious charge-state/source mismatch for the linked residues, not permission to add +1 e arbitrarily. The OPLS CYX bonded terms also differ from FFLD and require a full source-consistent reconciliation.",
        "",
        "| Linked residue | FFLD charge sum (e) | OPLS CYX reference sum (e) | Difference (e) |",
        "|---|---:|---:|---:|",
        *[
            f"| {row['residue']} | {row['FFLD_residue_partial_charge_sum_e']:.3f} | {row['OPLS_CYX_reference_partial_charge_sum_e']:.3f} | {row['candidate_delta_e']:+.3f} |"
            for row in residue_charge_comparison
        ],
        "",
        "## Where the charge difference comes from",
        "",
        "The backbone charge subtotal (N, H, CA, HA, C, O) is identical between these records. The −1 e FFLD subtotal is entirely in the linked cysteine side chain: CB, HB2, HB3 and SG. FFLD's own atom comments identify CB as `C in RS- thiolate` and SG as `S in RS-`; the CYX reference removes the thiol hydrogens and gives the disulfide side-chain group a net charge of 0 e. This confirms the difference is a linked-CYS chemical-state assignment issue, not a peptide-boundary bookkeeping artifact.",
        "",
        "| Linked residue | FFLD backbone (e) | CYX backbone (e) | FFLD side chain (e) | CYX side chain (e) |",
        "|---|---:|---:|---:|---:|",
        *[
            f"| {row['residue']} | {row['FFLD_backbone_charge_sum_e']:.3f} | {row['OPLS_CYX_backbone_charge_sum_e']:.3f} | {row['FFLD_sidechain_charge_sum_e']:.3f} | {row['OPLS_CYX_sidechain_charge_sum_e']:.3f} |"
            for row in sidechain_charge_comparison
        ],
        "",
        "## What the topology audit resolves",
        "",
        "The supplied `initial.mae` and FFLD have identical 8,199-edge graphs. The active filtered R endpoint PDB has 8,204 edges and contains every FFLD edge plus the five disulfide links. The original `initial_structure.pdb` parsed by OpenMM has 8,178 edges; it misses 25 within-SMT edges and the CYS182-SMT183 peptide boundary. The active R endpoint therefore resolves the prior 26-edge connectivity concern.",
        "",
        f"A separate coordinate audit measures the five SG-SG distances at {geometry['active_endpoint_summary']['R_endpoint_SG_SG_distance_range_angstrom'][0]:.3f}-{geometry['active_endpoint_summary']['R_endpoint_SG_SG_distance_range_angstrom'][1]:.3f} Å in R and {geometry['active_endpoint_summary']['P_endpoint_SG_SG_distance_range_angstrom'][0]:.3f}-{geometry['active_endpoint_summary']['P_endpoint_SG_SG_distance_range_angstrom'][1]:.3f} Å in P. The original, R and P coordinates at the disulfide CB/SG sites are identical. This supports retaining the structural links, but it does not validate their parameter values.",
        "",
        "## Why disulfide parameters remain unresolved",
        "",
        f"Within the ten disulfide residues, the CYX comparison has {term_counts['bonds'].get('matching_key_but_different_values_count', 0)} bond terms with differing values and {term_counts['bonds'].get('only_in_cyx_source_count', 0)} CYX-only S-S bonds; {term_counts['angles'].get('only_in_cyx_source_count', 0)} CYX-only angles; and {term_counts['torsions'].get('only_in_cyx_source_count', 0)} CYX-only torsion signatures plus {term_counts['torsions'].get('matching_key_but_different_values_count', 0)} differing matched torsion signatures.",
        "",
        "The CYX records are traceable candidates from EVBOpenMM OPLS-AA/M, but they have not been reconciled numerically with P3 FFLD 4.1.0/OPLSAA. The candidate charge shift is +10 e over the five pairs; bonded terms and exclusions also differ. Do not splice the source terms or charge deltas into P3 without reconciling the complete local parameter set.",
        "",
        "## Next R-state gate",
        "",
        "1. Select one R/P force-field source and protonation/ion state.",
        "2. Resolve all ten cysteines and five disulfides under that source, including charges, bonded terms, and 1-4/exclusion effects.",
        "3. Preserve the active R endpoint PDB topology, which contains the MAE/FFLD graph plus the five disulfides.",
        "4. Recompute the full-system charge and ion count from approved parameters.",
        "5. Only then serialize and statically audit a production R OpenMM System.",
        "",
        "The machine-readable pair records and topology context are in `p3_disulfide_charge_reconciliation.json`. No force-field values were changed and no molecular calculation was run.",
        "",
    ]
    MD.write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps({"status": out["status"], "topology_context": out["topology_context"], "pairs": len(pairs), "candidate_total_delta_e": total_delta, "report": str(MD), "json": str(OUT)}, indent=2))


if __name__ == "__main__":
    main()
