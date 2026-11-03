from __future__ import annotations

import hashlib
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(r"D:\MHETase")
OUT = ROOT / "mhetase_openmm_inputs"
FFLD = ROOT / "P3_MHETase" / "SMT_param.log"
JSON_OUT = OUT / "p3_ffld_tpa_acid_group_source_audit.json"
MD_OUT = OUT / "p3_ffld_tpa_acid_group_source_audit.md"
ROW = re.compile(
    r"^\s*(\S+)\s+(\d+)\s+(\S+)\s+(\S+)\s+"
    r"([-+]?\d+(?:\.\d+)?)\s+([-+]?\d+(?:\.\d+)?)\s+"
    r"([-+]?\d+(?:\.\d+)?)\s+(high|medium|low)\s+(.*)$"
)


def main() -> None:
    raw = FFLD.read_bytes()
    text = raw.decode("utf-8", errors="replace")
    rows = []
    for line_number, line in enumerate(text.splitlines(), 1):
        match = ROW.match(line)
        if not match:
            continue
        atom_name, type_id, vdw_symbol, atom_type, q, sigma, epsilon, confidence, comment = match.groups()
        rows.append({
            "line": line_number,
            "atom_name": atom_name,
            "type_id": int(type_id),
            "vdw_symbol": vdw_symbol,
            "atom_type": atom_type,
            "charge_e": float(q),
            "sigma_angstrom": float(sigma),
            "epsilon_kcal_mol": float(epsilon),
            "confidence": confidence,
            "comment": comment.strip(),
        })

    carboxylate = [r for r in rows if "carboxylate" in r["comment"].lower()]
    acid_markers = ("cooh", "carboxylic acid", "c(=o)o", "c(=o)[oh]", "c-oh acid")
    acid_like = [r for r in rows if any(marker in r["comment"].lower() for marker in acid_markers)]
    unique_carboxylate_signatures = sorted({
        (r["type_id"], r["vdw_symbol"], r["atom_type"], r["charge_e"],
         r["sigma_angstrom"], r["epsilon_kcal_mol"], r["comment"])
        for r in carboxylate
    })

    audit = {
        "schema": "p3_ffld_assigned_tpa_acid_analogue_audit_v1",
        "status": "R_LOG_HAS_CARBOXYLATE_ASSIGNMENTS__NO_ASSIGNED_NEUTRAL_COOH_ANALOGUE",
        "scope": "Static classification of assigned atom records in the P3 reactant FFLD log; not a search of the complete proprietary FFLD parameter library.",
        "input": str(FFLD),
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "assignment_rows_parsed": len(rows),
        "assigned_carboxylate_atom_rows": len(carboxylate),
        "assigned_neutral_carboxylic_acid_atom_rows_by_comment": len(acid_like),
        "carboxylate_parameter_signatures": [
            {"type_id": t, "vdw_symbol": v, "atom_type": at, "charge_e": q,
             "sigma_angstrom": s, "epsilon_kcal_mol": e, "comment": c}
            for t, v, at, q, s, e, c in unique_carboxylate_signatures
        ],
        "product_target_group": {
            "C8_O3_O4": "carboxylate; R log has a same-source analogue candidate, subject to full product topology/charge review",
            "C1_O2_OH_HH": "protonated carboxylic acid; no corresponding assigned neutral-COOH atom comments occur in this R log",
        },
        "interpretation": [
            "The current assigned R log supports candidate type/LJ records for carboxylate atoms, including the TPA C8 end; it does not supply product TPA RESP/partial charges.",
            "The current assigned R log contains no assigned neutral-COOH analogue for the new C1 acid group. This does not prove the full FFLD library lacks such types; it means this project file cannot provide an exact assigned same-source product group by direct transfer.",
            "Do not infer product C1/O2/OH/HH parameters by copying the R acyl-ester or water values. A correctly mapped product parameterization under one declared force-field route remains necessary.",
        ],
        "execution_boundary": "Text parsing only. No parameter assignment, QM, energy, OpenMM System, or simulation was performed.",
    }
    JSON_OUT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    md = f'''# P3 FFLD source audit for the missing TPA acid group

**Status:** `{audit['status']}`  
**Scope:** static parsing of assigned atom records in the existing reactant log; this is not a search of the full proprietary FFLD parameter library.

## Finding

The file contains {len(rows):,} parsed assigned atom records. Of these, {len(carboxylate)} are explicitly labelled as carboxylate atoms. They reduce to these unique source signatures:

| FFLD type | VDW symbol | Atom type | Charge (e) | Sigma (Å) | Epsilon (kcal/mol) | Assignment comment |
|---:|---|---|---:|---:|---:|---|
'''
    for t, v, at, q, s, e, c in unique_carboxylate_signatures:
        md += f"| {t} | {v} | {at} | {q:.4f} | {s:.4f} | {e:.4f} | {c} |\n"
    md += f'''
No assigned atom comments matching a neutral COOH/carboxylic-acid motif were found in this R-state log ({len(acid_like)} matching rows). The product has two different carboxyl groups: C8–O3/O4 is the carboxylate and has same-source R-side candidates; C1–O2/OH–HH is the new protonated acid and has no direct assigned analogue in this file. The R log therefore cannot by itself provide the product C1 group’s complete atom typing, partial charges, bonded terms, or exclusions.

This is a bounded negative result: the full FFLD parameter library may contain additional types, but the project’s current assigned `SMT_param.log` does not demonstrate them. The product acid still needs a correctly mapped parameterization from a declared route. Do not copy reactant ester or TIP3P water parameters onto C1/O2/OH/HH.

Input SHA-256: `{audit['input_sha256']}`. Machine-readable details: `p3_ffld_tpa_acid_group_source_audit.json`.

No parameter assignment, QM, OpenMM System construction, energy calculation, or simulation was performed.
'''
    MD_OUT.write_text(md, encoding="utf-8")
    print(JSON_OUT)
    print(MD_OUT)
    print(f"parsed={len(rows)} carboxylate_rows={len(carboxylate)} neutral_acid_rows={len(acid_like)}")


if __name__ == "__main__":
    main()
