"""Build an audited R -> deposited relay-snapshot -> P atom-reference map.

This is a static atom-identity audit, not a force-field topology or EVB state.
It maps the water-derived hydrogen through P3 His486:HE2 in the intermediate
snapshot and onward to Ser183:HG in the proposed product endpoint.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

from openmm.app import PDBFile

ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"
R_SOURCE = P3 / "initial_structure.pdb"
I_SOURCE = P3 / "intermedia_structure.pdb"
R_ENDPOINT = ROOT / "mhetase_P3_reactant_endpoint.pdb"
P_ENDPOINT = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
RP_MAP = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
OUT_MAP = ROOT / "mhetase_openmm_inputs" / "p3_reactant_relay_product_atom_map.json.gz"
OUT_REPORT = ROOT / "mhetase_openmm_inputs" / "p3_relay_atom_map_audit.json"


def ref(atom, state):
    return (state, str(atom.residue.chain.id).strip(), int(atom.residue.id), atom.name.strip())


def by_ref(atoms, state):
    out = {}
    for atom in atoms:
        key = ref(atom, state)
        if key in out:
            raise ValueError(f"Duplicate atom reference: {key}")
        out[key] = atom
    return out


def main():
    for path in (R_SOURCE, I_SOURCE, R_ENDPOINT, P_ENDPOINT, RP_MAP):
        if not path.is_file():
            raise FileNotFoundError(path)
    r_src = PDBFile(str(R_SOURCE))
    i_src = PDBFile(str(I_SOURCE))
    r_ep = PDBFile(str(R_ENDPOINT))
    p_ep = PDBFile(str(P_ENDPOINT))
    ra, ia = list(r_src.topology.atoms()), list(i_src.topology.atoms())
    rea, pea = list(r_ep.topology.atoms()), list(p_ep.topology.atoms())
    if any(len(x) != 8091 for x in (ra, ia, rea, pea)):
        raise ValueError(f"Expected 8,091 atoms in each P3 state; found {[len(x) for x in (ra, ia, rea, pea)]}")

    # The prior exact source-to-filtered-R audit establishes ordered identity.
    for k, (a, b) in enumerate(zip(ra, rea)):
        ae = a.element.symbol if a.element else None
        be = b.element.symbol if b.element else None
        if a.name != b.name or ae != be:
            raise ValueError(f"P3 source/R endpoint order mismatch at index {k}: {a} vs {b}")

    imap = by_ref(ia, "I")
    i_refs_for_r = []
    special = {
        (616, "O"): (183, "OH"),
        (616, "H1"): (183, "HH"),
        (616, "H2"): (486, "HE2"),
    }
    for atom in ra:
        resid, name = int(atom.residue.id), atom.name.strip()
        if resid == 616:
            target_resid, target_name = special[(resid, name)]
        else:
            target_resid, target_name = resid, name
        target = ("I", str(atom.residue.chain.id).strip(), target_resid, target_name)
        if target not in imap:
            raise ValueError(f"No intermediate-snapshot counterpart for {ref(atom, 'R')}: {target}")
        ael = atom.element.symbol if atom.element else None
        bel = imap[target].element.symbol if imap[target].element else None
        if ael != bel:
            raise ValueError(f"Element mismatch along R->I map: {ref(atom, 'R')} ({ael}) -> {target} ({bel})")
        i_refs_for_r.append(target)
    if len(set(i_refs_for_r)) != 8091:
        raise ValueError("R->I map is not one-to-one")

    raw = json.loads(gzip.open(RP_MAP, "rt", encoding="utf-8").read()).get("pairs", [])
    if len(raw) != 8091:
        raise ValueError(f"Expected 8,091 R->P endpoint pairs; found {len(raw)}")
    endpoint_pairs = [(tuple(x[0]), tuple(x[1])) for x in raw]
    r_refs = [ref(a, "R") for a in rea]
    p_refs = [ref(a, "P") for a in pea]
    p_index_by_ref = {x: i for i, x in enumerate(p_refs)}
    map_rp = dict(endpoint_pairs)
    if len(map_rp) != 8091 or len(set(map_rp.values())) != 8091:
        raise ValueError("R->P mapping is not a bijection")
    if set(map_rp) != set(r_refs) or set(map_rp.values()) != set(p_refs):
        raise ValueError("Existing R->P map does not exactly cover the parsed endpoint PDBs")

    rows = []
    for idx, atom in enumerate(ra):
        rr = r_refs[idx]
        ir = i_refs_for_r[idx]
        pr = map_rp[rr]
        p_atom = pea[p_index_by_ref[pr]]
        elements = [
            atom.element.symbol if atom.element else None,
            imap[ir].element.symbol if imap[ir].element else None,
            p_atom.element.symbol if p_atom.element else None,
        ]
        if len(set(elements)) != 1:
            raise ValueError(f"R/I/P element mismatch at row {idx}: {elements}")
        rows.append({"R": list(rr), "I": list(ir), "P": list(pr), "element": elements[0]})

    key_index = {tuple(x["R"]): x for x in rows}
    relay = {
        "acyl_carbon_C1": key_index[("R", "1", 183, "C1")],
        "ser_ester_oxygen_O1": key_index[("R", "1", 183, "O1")],
        "carbonyl_oxygen_O2": key_index[("R", "1", 183, "O2")],
        "attacking_water_oxygen": key_index[("R", "1", 562, "O")],
        "water_proton_H1": key_index[("R", "1", 562, "H1")],
        "water_proton_H2_relay": key_index[("R", "1", 562, "H2")],
        "histidine_original_HD1": key_index[("R", "1", 486, "HD1")],
    }
    OUT_MAP.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT_MAP, "wt", encoding="utf-8") as fh:
        json.dump({"schema": "mhetase_p3_R_I_P_atom_map_v1", "rows": rows}, fh)
    report = {
        "status": "PASS_STATIC_R_I_P_ATOM_IDENTITY_MAP",
        "atom_count_per_state": {"R": len(ra), "I_snapshot": len(ia), "P": len(pea)},
        "map_bijective": True,
        "element_identity": "all 8,091 mapped R/I/P atoms match",
        "explicit_relay_and_reactive_map": relay,
        "interpretation": [
            "This tracks the deposited P3 path snapshot: water H2 is represented at His486:HE2 in I and maps to Ser183:HG in P.",
            "The I structure is a partially transformed coordinate snapshot, not a validated stable intermediate or a force-field-ready third diabat.",
            "The present two-endpoint EVB bond map has four R/P connectivity changes and does not include the transient NE2-H2 bond. A two-state model must demonstrate relay fidelity against path-level references; endpoint mapping alone cannot establish it."
        ],
        "outputs": {"map": str(OUT_MAP), "report": str(OUT_REPORT)},
    }
    OUT_REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
