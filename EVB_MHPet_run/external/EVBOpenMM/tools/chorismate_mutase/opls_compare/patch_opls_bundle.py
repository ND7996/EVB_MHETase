"""Patch an existing EVB parameter bundle (OPLS-AA/M *charges* on a GAFF skeleton) into a
FULL OPLS-AA/M ligand: overwrite the ligand LJ (sigma/epsilon), bonded terms, and 1-4 scaling
with ffld_server values, leaving protein/solvent and ligand<->environment cross terms untouched
(Tier A).  Per-state: reactant <- chorismate_ffld.txt, product <- prephenate_ffld.txt.

The parse + patch logic now lives in the library (evbopenmm.parameterizer.opls); this script is
the project-specific driver (per-state bundle I/O + validation).  The library uses swap-by-type
to replace bonded forces -- an earlier local `is`-based swap silently failed on some OpenMM
builds and left the original GAFF forces in place (double-counted); rebuilding with this driver
produces clean, single OPLS bonded forces.
"""
import argparse
import shutil
from pathlib import Path

import openmm
import openmm.app as app

from evbopenmm.parameterizer.opls import (
    apply_opls_ligand,
    ligand_start_from_topology,
    ligand_system_energy,
    parse_ffld,
)


def patch_state(sys_xml, cif, ffld, keep_charges=True):
    """Patch one state's serialized System in place; return (system, report)."""
    system = openmm.XmlSerializer.deserialize(Path(sys_xml).read_text())
    top = app.PDBxFile(str(cif)).topology
    base = ligand_start_from_topology(top, "SUB")
    report = apply_opls_ligand(system, ffld, base, set_charges=not keep_charges)
    if report.n_atoms != len(ffld.atoms):
        raise AssertionError(f"ligand n={report.n_atoms} != ffld n={len(ffld.atoms)}")
    return system, report


def validate(system, cif):
    """Build a throwaway context; return (energy_kj_mol, ligand_net_charge)."""
    top = app.PDBxFile(str(cif))
    base = ligand_start_from_topology(top.topology, "SUB")
    n = sum(1 for a in top.topology.atoms() if a.residue.name == "SUB")
    return ligand_system_energy(system, top.getPositions(), base, n)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--in-bundle", type=Path, required=True)
    p.add_argument("--out-bundle", type=Path, required=True)
    p.add_argument("--reactant-ffld", type=Path, required=True)
    p.add_argument("--product-ffld", type=Path, required=True)
    p.add_argument("--set-charges-from-ffld", action="store_true",
                   help="also re-assert OPLS charges from ffld (default: keep bundle's, already OPLS)")
    a = p.parse_args()
    if a.out_bundle.exists():
        shutil.rmtree(a.out_bundle)
    shutil.copytree(a.in_bundle, a.out_bundle)
    ffs = {"reactant": parse_ffld(a.reactant_ffld), "product": parse_ffld(a.product_ffld)}
    for state, ff in ffs.items():
        sx = a.out_bundle / "states" / state / "state_system.xml"
        cif = a.out_bundle / "states" / state / "prepared.cif"
        system, rep = patch_state(sx, cif, ff, keep_charges=not a.set_charges_from_ffld)
        e, qlig = validate(system, cif)
        sx.write_text(openmm.XmlSerializer.serialize(system))
        print(f"[{state}] base={rep.ligand_start} n={rep.n_atoms}  "
              f"bonds_repl={rep.bonds_replaced} angles_repl={rep.angles_replaced} "
              f"propers={rep.propers} impropers={rep.impropers} "
              f"1-4={rep.n_14} excl={rep.n_exclusions}")
        if rep.bonds_missing or rep.angles_missing:
            print(f"   WARN missing bonds={rep.bonds_missing} angles={rep.angles_missing}")
        print(f"   validate: E={e:.1f} kJ/mol  ligand_net_charge={qlig:+.4f}")
    print(f"DONE -> {a.out_bundle}")


if __name__ == "__main__":
    main()
