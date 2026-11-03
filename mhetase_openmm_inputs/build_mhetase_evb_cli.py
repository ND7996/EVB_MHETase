"""Command-line build-only entry point for the audited MHETase EVB scaffold."""
from __future__ import annotations

import argparse
from pathlib import Path

from build_mhetase_evb import build_mhetase_evb_from_parameter_record

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parent


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build and serialize the MHETase EVB OpenMM force System; no Context or dynamics are created."
    )
    parser.add_argument("--r-pdb", type=Path, default=ROOT / "mhetase_paper_amber_R.pdb")
    parser.add_argument("--p-pdb", type=Path, default=ROOT / "mhetase_product_geometry_candidate.pdb")
    parser.add_argument("--r-system", type=Path, default=ROOT / "mhetase_paper_amber_R_system.xml")
    parser.add_argument("--p-system", type=Path, default=ROOT / "mhetase_product_geometry_candidate_system.xml")
    parser.add_argument("--parameters", type=Path, default=PACKAGE / "evb_parameter_fit_record.json")
    parser.add_argument("--mapping", type=Path, default=ROOT / "mhetase_full_atom_mapping.json.gz")
    parser.add_argument("--qm-region", type=Path, default=PACKAGE / "qm_region_candidate.json")
    parser.add_argument("--output-system", type=Path, default=ROOT / "mhetase_evb_scaffold.xml")
    args = parser.parse_args()

    evb = build_mhetase_evb_from_parameter_record(
        parameter_record_path=args.parameters,
        r_pdb=args.r_pdb,
        p_pdb=args.p_pdb,
        r_system_xml=args.r_system,
        p_system_xml=args.p_system,
        output_system_xml=args.output_system,
        mapping_path=args.mapping,
        qm_region_path=args.qm_region,
    )
    scaffold = evb.evb_scaffold
    if scaffold is None:
        raise RuntimeError("The EVB builder returned without an OpenMM System.")
    print(f"Built EVB scaffold: {scaffold.getNumParticles()} particles, {scaffold.getNumForces()} forces")
    print(f"Serialized XML: {args.output_system}")
    print("No OpenMM Context, energy evaluation, minimization, FEP, or dynamics was run.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
