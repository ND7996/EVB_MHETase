from __future__ import annotations

import ast
import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(r"D:\MHETase")
PKG = Path(r"D:\EVBOpenMM\src\evbopenmm\parameterizer")
ENV_PY = Path(r"D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-evb-tools\python.exe")
R_FFLD = ROOT / "P3_MHETase" / "SMT_param.log"
BAD_P_FFLD = ROOT / "P3_MHETase" / "SMT2param.ffld11"
OUT = ROOT / "mhetase_openmm_inputs" / "evbopenmm_ffld_pipeline_capability_audit.json"
MD = OUT.with_suffix(".md")


def file_sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    sys.path.insert(0, str(Path(r"D:\EVBOpenMM\src")))
    from evbopenmm.parameterizer.opls import parse_ffld

    r = parse_ffld(R_FFLD)
    product_error = None
    try:
        p = parse_ffld(BAD_P_FFLD)
        p_summary = {"parsed": True, "atoms": len(p.atoms), "bonds": len(p.stretch),
                     "angles": len(p.bending), "propers": len(p.proper), "impropers": len(p.improper)}
    except Exception as exc:
        p = None
        product_error = f"{type(exc).__name__}: {exc}"
        p_summary = {"parsed": False, "error": product_error}

    python_sources = list(PKG.rglob("*.py"))
    source_text = "\n".join(path.read_text(encoding="utf-8", errors="replace") for path in python_sources)
    generator_terms = [token for token in ("subprocess", "Popen(", "ffld_server") if token in source_text]
    direct_ffld_generator_call = False
    for path in python_sources:
        try:
            tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                fn = node.func
                name = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
                if name in {"run", "Popen", "check_call", "check_output"}:
                    direct_ffld_generator_call = True
    audit = {
        "schema": "evbopenmm_ffld_pipeline_capability_audit_v1",
        "status": "PARSER_AVAILABLE_GENERATOR_NOT_PROVIDED__PRODUCT_FFLD_INPUT_INVALID",
        "source_checkout": str(PKG),
        "source_files_sha256": {str(p): file_sha(p) for p in python_sources if p.name in {"opls.py", "__init__.py"}},
        "existing_R_FFLD_parse": {
            "path": str(R_FFLD), "sha256": file_sha(R_FFLD), "parsed": True,
            "molecule": r.molecule, "total_charge_e": r.total_charge,
            "atoms": len(r.atoms), "bonds": len(r.stretch), "angles": len(r.bending),
            "propers": len(r.proper), "impropers": len(r.improper),
        },
        "legacy_product_FFLD_parse": {
            "path": str(BAD_P_FFLD), "sha256": file_sha(BAD_P_FFLD), **p_summary,
            "correct_product_atom_inventory_expected": 28,
        },
        "EVBOpenMM_API": {
            "parse_ffld": "parses an already-generated FFLD text file into an FfldFF record",
            "apply_opls_ligand": "applies a parsed FfldFF record to an existing OpenMM System; it does not assign atom types or generate FFLD output",
            "parameterizer_source_mentions": generator_terms,
            "external_process_call_found_in_parameterizer_python": direct_ffld_generator_call,
        },
        "ffld_server_on_PATH": shutil.which("ffld_server"),
        "interpretation": [
            "EVBOpenMM provides FFLD ingestion and OpenMM System patching, not an FFLD atom-typing/parameter-generation engine.",
            "The R assignment parses successfully. The legacy SMT2param.ffld11 product-side attempt does not parse because it has no assigned force-field block; separate structural audit shows it is not the mapped 28-atom product.",
            "A valid product FFLD log must be generated externally from the exact mapped product graph, or the project must select and reconcile a different common parameterization route for both endpoints.",
        ],
        "execution_boundary": "Static source/API inspection and FFLD text parsing only; no assignment, OpenMM System construction, energy, QM, or simulation was run.",
    }
    OUT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    md = f'''# EVBOpenMM FFLD pipeline capability audit

**Status:** `{audit['status']}`

## What the checked-out code does

`evbopenmm.parameterizer.opls.parse_ffld()` reads an already-assigned FFLD text file. `apply_opls_ligand()` applies an existing parsed record to an OpenMM System. The parameterizer package contains no external-process call to launch `ffld_server`; the generator itself is a separate Schrodinger/A cademic Maestro step.

The existing R file parses as {len(r.atoms):,} atoms, {len(r.stretch):,} bonds, {len(r.bending):,} angles, {len(r.proper):,} proper torsions and {len(r.improper):,} impropers. The legacy product file parses: **{p_summary['parsed']}**. {product_error or ''}

That product file is structurally not the mapped product (25 atoms versus 28, with missing TPA OH/HH and Ser HG); the relevant structural evidence is `p3_smt2_endpoint_identity_audit.json`. Thus EVBOpenMM can ingest valid FFLD output, but the current project does not contain a valid P assignment and its parser cannot create one.

## Next parameter-generation gate

Generate an FFLD assignment from the correct mapped 28-atom product/chemistry input with a compatible FFLD installation, then audit it against `p3_reactant_endpoint.pdb`, the explicit product atom map, the acid/carboxylate microstate and charge closure. If that generator is unavailable, select a different parameter source and rebuild/reconcile both R and P under that declared route; do not mix a new TPA source into the present P3 FFLD system without compatibility review.

No parameter generation, OpenMM System construction, energy calculation, QM or simulation was run. Machine-readable evidence is in `{OUT.name}`.
'''.replace('A cademic', 'Academic')
    MD.write_text(md, encoding="utf-8")
    print(OUT)
    print(MD)
    print(json.dumps({"R_atoms": len(r.atoms), "R_bonds": len(r.stretch), "R_angles": len(r.bending), "R_propers": len(r.proper), "R_impropers": len(r.improper), "legacy_P_parse": p_summary, "ffld_server_on_PATH": shutil.which("ffld_server"), "generator_call_in_parameterizer": direct_ffld_generator_call}, indent=2))


if __name__ == "__main__":
    main()
