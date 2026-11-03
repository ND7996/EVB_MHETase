"""Build a static reference System for P3's five disulfides from EVBOpenMM OPLS."""
from __future__ import annotations

import json
from pathlib import Path

import openmm
from openmm import app, unit


ROOT = Path(r"D:\MHETase")
PDB = ROOT / "P3_MHETase" / "initial_structure.pdb"
FF_ROOT = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam")
OUT = Path(__file__).resolve().parent
NAME_MAP = {"H": "HN", "HB2": "HB1", "HB3": "HB2"}


def atom_key(atom):
    return (atom.residue.chain.id, atom.residue.id, atom.name)


def main() -> None:
    source = app.PDBFile(str(PDB))
    atoms = list(source.topology.atoms())
    residue_by_key = {(r.chain.id, r.id): r for r in source.topology.residues()}
    disulfides = []
    for bond in source.topology.bonds():
        a, b = bond
        if a.residue.name == b.residue.name == "CYS" and a.name == b.name == "SG":
            disulfides.append(((a.residue.chain.id, a.residue.id), (b.residue.chain.id, b.residue.id)))
    disulfides = sorted(tuple(sorted(pair)) for pair in disulfides)
    if len(disulfides) != 5:
        raise ValueError(f"Expected five P3 disulfides, found {len(disulfides)}")

    needed = sorted({key for pair in disulfides for key in pair})
    topology = app.Topology()
    chains = {}
    residue_map = {}
    atom_map = {}
    source_to_new = {}
    positions = []
    for chain_id, resid in needed:
        old = residue_by_key[(chain_id, resid)]
        if chain_id not in chains:
            chains[chain_id] = topology.addChain(chain_id or None)
        new_chain = chains[chain_id]
        new_residue = topology.addResidue("CYX", new_chain, resid)
        residue_map[(chain_id, resid)] = new_residue
        for atom in old.atoms():
            renamed = NAME_MAP.get(atom.name, atom.name)
            if renamed in {a.name for a in new_residue.atoms()}:
                raise ValueError(f"Duplicate CYX atom name after mapping: {chain_id}:{resid}:{renamed}")
            new_atom = topology.addAtom(renamed, atom.element, new_residue)
            atom_map[(chain_id, resid, renamed)] = new_atom
            source_to_new[atom.index] = new_atom
            positions.append(source.positions[atom.index])
    for bond in source.topology.bonds():
        if bond[0].index in source_to_new and bond[1].index in source_to_new:
            topology.addBond(source_to_new[bond[0].index], source_to_new[bond[1].index])
    # Check that the selected topology contains exactly the expected crosslinks.
    actual = []
    for bond in topology.bonds():
        a, b = bond
        if a.residue.name == b.residue.name == "CYX" and a.name == b.name == "SG":
            actual.append(tuple(sorted(((a.residue.chain.id, a.residue.id), (b.residue.chain.id, b.residue.id)))))
    if sorted(actual) != disulfides:
        raise ValueError(f"CYX topology disulfides differ: {actual!r} != {disulfides!r}")

    ff = app.ForceField(str(FF_ROOT / "opls-aam.xml"), str(FF_ROOT / "opls-aam-patches.xml"))
    system = ff.createSystem(topology, nonbondedMethod=app.NoCutoff, constraints=None, ignoreExternalBonds=True)
    xml = OUT / "p3_cyx_reference_system.xml"
    xml.write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")

    force_summary = []
    for i in range(system.getNumForces()):
        force = system.getForce(i)
        summary = {"index": i, "class": type(force).__name__, "name": force.getName()}
        for method, key in (("getNumBonds", "bonds"), ("getNumAngles", "angles"), ("getNumTorsions", "torsions"), ("getNumExceptions", "exceptions"), ("getNumParticles", "particles")):
            if hasattr(force, method):
                summary[key] = getattr(force, method)()
        force_summary.append(summary)

    records = []
    nb = next(system.getForce(i) for i in range(system.getNumForces()) if isinstance(system.getForce(i), openmm.NonbondedForce))
    lj_force = next((system.getForce(i) for i in range(system.getNumForces()) if isinstance(system.getForce(i), openmm.CustomNonbondedForce)), None)
    atom_records = list(topology.atoms())
    for atom in atom_records:
        q, sigma, epsilon = nb.getParticleParameters(atom.index)
        lj = lj_force.getParticleParameters(atom.index) if lj_force else (sigma, epsilon)
        records.append({
            "local_index": atom.index,
            "atom_reference": [atom.residue.chain.id, atom.residue.id, atom.name],
            "source_atom_reference": [atom.residue.chain.id, atom.residue.id, next((old for old, new in NAME_MAP.items() if new == atom.name), atom.name)],
            "element": atom.element.symbol,
            "mass_dalton": system.getParticleMass(atom.index).value_in_unit(unit.dalton),
            "charge_e": q.value_in_unit(unit.elementary_charge),
            "sigma_nm": lj[0].value_in_unit(unit.nanometer) if hasattr(lj[0], "value_in_unit") else float(lj[0]),
            "epsilon_kj_mol": lj[1].value_in_unit(unit.kilojoule_per_mole) if hasattr(lj[1], "value_in_unit") else float(lj[1]),
        })
    reference_by_index = {entry["local_index"]: entry["source_atom_reference"] for entry in records}
    bonded_terms = {"bonds": [], "angles": [], "torsions": [], "exceptions": []}
    for i in range(system.getNumForces()):
        force = system.getForce(i)
        if isinstance(force, openmm.HarmonicBondForce):
            for k in range(force.getNumBonds()):
                a, b, r0, kk = force.getBondParameters(k)
                bonded_terms["bonds"].append({
                    "atoms": [reference_by_index[a], reference_by_index[b]],
                    "length_nm": r0.value_in_unit(unit.nanometer),
                    "k_kj_mol_nm2": kk.value_in_unit(unit.kilojoule_per_mole / unit.nanometer**2),
                })
        elif isinstance(force, openmm.HarmonicAngleForce):
            for k in range(force.getNumAngles()):
                a, b, c, theta, kk = force.getAngleParameters(k)
                bonded_terms["angles"].append({
                    "atoms": [reference_by_index[a], reference_by_index[b], reference_by_index[c]],
                    "theta_rad": theta.value_in_unit(unit.radian),
                    "k_kj_mol_rad2": kk.value_in_unit(unit.kilojoule_per_mole / unit.radian**2),
                })
        elif isinstance(force, openmm.PeriodicTorsionForce):
            for k in range(force.getNumTorsions()):
                a, b, c, d, periodicity, phase, kk = force.getTorsionParameters(k)
                bonded_terms["torsions"].append({
                    "atoms": [reference_by_index[a], reference_by_index[b], reference_by_index[c], reference_by_index[d]],
                    "periodicity": periodicity,
                    "phase_rad": phase.value_in_unit(unit.radian),
                    "k_kj_mol": kk.value_in_unit(unit.kilojoule_per_mole),
                })
    for k in range(nb.getNumExceptions()):
        a, b, qprod, sigma, epsilon = nb.getExceptionParameters(k)
        bonded_terms["exceptions"].append({
            "atoms": [reference_by_index[a], reference_by_index[b]],
            "charge_product_e2": qprod.value_in_unit(unit.elementary_charge**2),
            "sigma_nm": sigma.value_in_unit(unit.nanometer),
            "epsilon_kj_mol": epsilon.value_in_unit(unit.kilojoule_per_mole),
        })
    report = {
        "status": "STATIC_OPLS_CYX_REFERENCE_SYSTEM_BUILT",
        "forcefield_source": str(FF_ROOT),
        "input_pdb": str(PDB),
        "disulfide_pairs": disulfides,
        "atom_count": system.getNumParticles(),
        "force_summary": force_summary,
        "atoms": records,
        "bonded_terms_and_exceptions": bonded_terms,
        "limitations": [
            "This is a ten-residue disulfide reference System only, not the full MHETase R endpoint.",
            "It was built from EVBOpenMM's checked-out OPLS CYX template and source parameters.",
            "No Context, energy calculation, minimization, or simulation was created or run.",
        ],
    }
    (OUT / "p3_cyx_reference_system.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("status", "disulfide_pairs", "atom_count", "force_summary", "limitations")}, indent=2))


if __name__ == "__main__":
    main()
