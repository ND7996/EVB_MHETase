"""Read-only OpenMM parse and full endpoint map audit; never creates a Context."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import openmm
from openmm import app, unit

ROOT = Path(r"D:\MHETase")
R_PDB = ROOT / "mhetase_paper_amber_R.pdb"
P_PDB = ROOT / "mhetase_product_geometry_candidate.pdb"
MAP = ROOT / "mhetase_full_atom_mapping.json.gz"
R_XML = ROOT / "mhetase_paper_amber_R_system.xml"
P_XML = ROOT / "mhetase_product_geometry_candidate_system.xml"
EXPECTED_REACTIVE = {
    2597: (("R", "1", 183, "C1"), ("P", "Z", 1, "C1")),
    2598: (("R", "1", 183, "O2"), ("P", "Z", 1, "O2")),
    2599: (("R", "1", 183, "O1"), ("P", "1", 183, "OG")),
    68233: (("R", "1", 20616, "O"), ("P", "Z", 1, "OH")),
    68234: (("R", "1", 20616, "H1"), ("P", "Z", 1, "HH")),
    68235: (("R", "1", 20616, "H2"), ("P", "1", 183, "HG")),
}


def atom_ref(atom, state):
    return (state, str(atom.residue.chain.id), int(atom.residue.id), str(atom.name).strip())


def topology_atoms(path):
    pdb = app.PDBFile(str(path))
    atoms = list(pdb.topology.atoms())
    return pdb, atoms


def main():
    for path in (R_PDB, P_PDB, MAP, R_XML):
        if not path.is_file():
            raise FileNotFoundError(path)

    r_pdb, r_atoms = topology_atoms(R_PDB)
    p_pdb, p_atoms = topology_atoms(P_PDB)
    payload = json.loads(gzip.open(MAP, "rt", encoding="utf-8").read())
    pairs = payload.get("pairs")
    if not isinstance(pairs, list):
        raise ValueError("Mapping payload has no pairs list")
    if len(r_atoms) != 73608 or len(p_atoms) != 73608 or len(pairs) != 73608:
        raise ValueError(f"Expected 73608 atoms/pairs; got R={len(r_atoms)}, P={len(p_atoms)}, map={len(pairs)}")

    r_refs = [atom_ref(a, "R") for a in r_atoms]
    p_refs = [atom_ref(a, "P") for a in p_atoms]
    r_index = {ref: i for i, ref in enumerate(r_refs)}
    p_index = {ref: i for i, ref in enumerate(p_refs)}
    if len(r_index) != len(r_refs) or len(p_index) != len(p_refs):
        raise ValueError("OpenMM parsed duplicate AtomReferences in an endpoint PDB")
    seen_r, seen_p = set(), set()
    normalized_pairs = []
    for i, raw_pair in enumerate(pairs):
        if not isinstance(raw_pair, list) or len(raw_pair) != 2:
            raise ValueError(f"Malformed pair at index {i}: {raw_pair!r}")
        rr, pr = raw_pair
        rr = (str(rr[0]), str(rr[1]), int(rr[2]), str(rr[3]))
        pr = (str(pr[0]), str(pr[1]), int(pr[2]), str(pr[3]))
        if rr not in r_index or pr not in p_index:
            raise ValueError(f"Mapping reference absent from OpenMM PDB parse at pair {i}: {rr!r}/{pr!r}")
        if rr in seen_r or pr in seen_p:
            raise ValueError(f"Duplicate mapped AtomReference at pair {i}")
        seen_r.add(rr)
        seen_p.add(pr)
        normalized_pairs.append((rr, pr))
        ri, pi = r_index[rr], p_index[pr]
        if r_atoms[ri].element.symbol.upper() != p_atoms[pi].element.symbol.upper():
            raise ValueError(f"Mapped element mismatch at pair {i}: {rr!r}/{pr!r}")
    if seen_r != set(r_refs) or seen_p != set(p_refs):
        raise ValueError("Mapping references do not cover every atom in both OpenMM endpoint PDB topologies")

    for serial, expected in EXPECTED_REACTIVE.items():
        observed = normalized_pairs[serial - 1]
        if observed != expected:
            raise ValueError(f"Reactive correspondence mismatch for serial {serial}: {observed!r}")

    r_box = r_pdb.topology.getPeriodicBoxVectors()
    p_box = p_pdb.topology.getPeriodicBoxVectors()
    if r_box is None or p_box is None:
        raise ValueError("One or both PDB topologies lack periodic box vectors")
    r_box_nm = r_box.value_in_unit(unit.nanometer)
    p_box_nm = p_box.value_in_unit(unit.nanometer)
    max_box_delta = max(abs(r_box_nm[i][j] - p_box_nm[i][j]) for i in range(3) for j in range(3))
    if max_box_delta > 1e-5:
        raise ValueError(f"R/P periodic box vectors differ by {max_box_delta} nm")

    r_system = openmm.XmlSerializer.deserialize(R_XML.read_text(encoding="utf-8"))
    if not isinstance(r_system, openmm.System):
        raise TypeError("R XML did not deserialize to an OpenMM System")
    if r_system.getNumParticles() != len(r_atoms):
        raise ValueError(f"R XML has {r_system.getNumParticles()} particles but R PDB has {len(r_atoms)} atoms")
    system_box = [v.value_in_unit(unit.nanometer) for v in r_system.getDefaultPeriodicBoxVectors()]
    r_system_box_delta = max(abs(r_box_nm[i][j] - system_box[i][j]) for i in range(3) for j in range(3))
    p_system_box_delta = max(abs(p_box_nm[i][j] - system_box[i][j]) for i in range(3) for j in range(3))
    box_precision_tolerance_nm = 5e-4
    if max(r_system_box_delta, p_system_box_delta) > box_precision_tolerance_nm:
        raise ValueError(f"R/P PDB CRYST1 headers disagree with R XML box beyond PDB rounding tolerance: R={r_system_box_delta} nm, P={p_system_box_delta} nm")
    nonbonded = [f for f in r_system.getForces() if isinstance(f, openmm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise ValueError(f"Expected one NonbondedForce in R System; found {len(nonbonded)}")
    total_charge = sum(nonbonded[0].getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                       for i in range(nonbonded[0].getNumParticles()))

    print(f"PASS: OpenMM {openmm.__version__} parsed {len(r_atoms)} R and {len(p_atoms)} P atoms")
    print(f"PASS: all {len(pairs)} map records match OpenMM chain/residue/name references; map is bijective and elements agree")
    print("PASS: all six declared reactive-center atom correspondences match the full-system mapping")
    print(f"PASS: R System XML deserializes to {r_system.getNumParticles()} particles; static net charge={total_charge:.6f} e")
    print(f"PASS: R/P box-vector maximum difference={max_box_delta:.3g} nm")
    print(f"PASS: R/P CRYST1 boxes agree with R XML within PDB rounding tolerance ({box_precision_tolerance_nm:g} nm); deltas R={r_system_box_delta:.3g}, P={p_system_box_delta:.3g} nm")
    print(f"P System XML present: {P_XML.is_file()}")
    print("LIMIT: no P System was checked; charge is reported from particle records only and is not an independent force-field validation.")
    print("LIMIT: no OpenMM Context, energy, minimization, MD, FEP, QM or EVB was created or run.")


if __name__ == "__main__":
    main()
