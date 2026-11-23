"""Shared configuration for the chorismate->prephenate EVB cluster pipeline.

One source of truth for the chemistry inputs (per-state SDFs + RESP charges +
the two Morse bonds + soft-pair) and the cluster-side periodic-force rebuild, so
the local bundle-prep step and the cluster-side replica runner can only differ
by where they run -- never by the physics.

Kept import-light at module top: the calibration grid and paths are pure data
(``generate_chorismate_mn5_jobs.py`` imports them without OpenMM). The Morse map
and force-surface helpers import OpenMM lazily inside the functions that need it.
"""

from __future__ import annotations

from pathlib import Path

INPUTS = Path(__file__).resolve().parent / "evb_inputs"

# Reactive-atom soft-pair (Q6 Ci/ai convention) on the C/O elements: replaces the
# hard LJ for the made/broken pairs so a bond broken in a state does not blow up
# at its still-bonded-distance geometry. Validated in the local smoke + the fine-
# lambda stability probe (1.0->0.9 survived at 0.5 fs).
SOFTPAIR_PARAMETERS = {"C": (91.0, 2.5), "O": (85.0, 2.5)}

# Reference EVB coupling (Kazemi-style OPLS/droplet, JCTC 2024): alpha=-94.7,
# H12=86.8 kcal/mol. Our RESP/PME setup may need a refit, so the first cluster
# pass is a 3x3 grid bracketing the reference. alpha (gas shift) sets dG_0; H12
# sets the barrier dG_dagger. Targets: dG_dagger=24.5, dG_0=-13.2 kcal/mol.
ALPHA_GRID_KCAL_MOL = (-100.0, -94.7, -89.0)
H12_GRID_KCAL_MOL = (80.0, 86.8, 93.0)
SEEDS = (1, 2)


def calibration_jobs() -> list[tuple[float, float, int]]:
    """Enumerate (alpha, H12, seed) for the first calibration sweep."""
    jobs: list[tuple[float, float, int]] = []
    for alpha in ALPHA_GRID_KCAL_MOL:
        for hij in H12_GRID_KCAL_MOL:
            for seed in SEEDS:
                jobs.append((alpha, hij, seed))
    return jobs


def load_resp_charges() -> tuple[list[float], list[float]]:
    """Per-state RESP charges (each sums to -2.0), consistent atom order."""
    import numpy as np

    chg = np.load(INPUTS / "resp_charges.npz", allow_pickle=True)
    q1 = [float(x) for x in chg["state1_chorismate"]]
    q2 = [float(x) for x in chg["state2_prephenate"]]
    return q1, q2


def state_inputs() -> dict[str, str]:
    return {
        "reactant": str(INPUTS / "reactant.pdb"),
        "product": str(INPUTS / "product.pdb"),
    }


def ligand_sdf_files() -> dict[str, object]:
    """Per-state SDFs carrying that state's connectivity + preset RESP charges."""
    q1, q2 = load_resp_charges()
    return {
        "SUB": {
            "reactant": {"path": str(INPUTS / "chorismate.sdf"), "charges": q1},
            "product": {"path": str(INPUTS / "prephenate.sdf"), "charges": q2},
        }
    }


LIGAND_CHARGES = {"SUB": -2.0}

# ---- OPLS-AA/M full force field (force_field="opls-aam") -----------------------------------
# Genuine full-OPLS build: OPLS protein (opls-aam) + OPLS ligand LJ/bonded (ffld override) +
# OPLS ligand charges (below, preset into the SDF, keeping the charge set an orthogonal axis so
# RESP-vs-OPLS stays a single-variable swap). The ffld files live in the project dir (not INPUTS);
# oplsaam_charges.npz carries the same ffld charges in ffld/SDF order.
_PROJECT = Path(__file__).resolve().parent


def load_opls_charges() -> tuple[list[float], list[float]]:
    """Per-state OPLS-AA/M ligand charges (each sums to -2.0), ffld/SDF atom order."""
    import numpy as np

    d = np.load(_PROJECT / "oplsaam_charges.npz", allow_pickle=True)
    return [float(x) for x in d["qR"]], [float(x) for x in d["qP"]]


def ligand_sdf_files_opls() -> dict[str, object]:
    """Per-state SDFs (connectivity) with preset OPLS charges, for the full-OPLS build."""
    q1, q2 = load_opls_charges()
    return {
        "SUB": {
            "reactant": {"path": str(INPUTS / "chorismate.sdf"), "charges": q1},
            "product": {"path": str(INPUTS / "prephenate.sdf"), "charges": q2},
        }
    }


def ligand_ffld_files() -> dict[str, object]:
    """Per-state OPLS-AA/M ffld_server files (LJ + bonded override) for the full-OPLS build."""
    return {
        "SUB": {
            "reactant": str(_PROJECT / "chorismate_ffld.txt"),
            "product": str(_PROJECT / "prephenate_ffld.txt"),
        }
    }


def solute_atom_mapping() -> dict:
    """Cross-state identity mapping over the single SUB residue (all atoms).

    Built by zipping reactant.pdb and product.pdb atom order (same order by
    construction). Solvent waters are added later by ``complete_atom_mapping``.
    """
    from openmm import app

    def refs(state: str, pdb: str) -> list:
        return [
            (state, a.residue.chain.id, int(a.residue.id), a.name)
            for a in app.PDBFile(str(INPUTS / pdb)).topology.atoms()
        ]

    return dict(zip(refs("reactant", "reactant.pdb"), refs("product", "product.pdb")))


def morse_map() -> dict:
    """The two reactive Morse bonds (QM-fitted), keyed by product-state refs.

    O7-C5 ether (breaking) and C1-C9 (forming). PDB atom names map O7-C5=(C4,O3)
    and C1-C9=(C2,C6) on the SUB residue; the library canonicalizes these keys.
    """
    from evbopenmm.models import MorseBondParameter

    P = lambda n: ("product", "A", 1, n)
    return {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),
    }


def complete_atom_mapping(evb_system, base_mapping: dict) -> dict:
    """Extend ``base_mapping`` with identity entries for every solvent atom.

    After ``solvate_periodic_box_states`` the topology gains waters/ions, but
    ``from_prepared_bundle`` (-> ``EVBSystem.__init__``) requires every topology
    atom in the mapping. Solvation propagates identical solvent to each state, so
    same-name identity entries line up.
    """
    state_names = evb_system.state_names
    if len(state_names) != 2:
        raise NotImplementedError("Atom-mapping completion assumes a 2-state EVB system.")
    state_a, state_b = state_names
    complete = dict(base_mapping)
    topo_a = evb_system._modellers[state_a].topology
    for atom in topo_a.atoms():
        residue = atom.residue
        ref_a = (state_a, residue.chain.id, int(residue.id), atom.name)
        if ref_a in complete:
            continue
        complete[ref_a] = (state_b, residue.chain.id, int(residue.id), atom.name)
    return complete


def finish_periodic_forces(evb, pme_meta: dict) -> None:
    """Set periodic mode, stamp the box, and build the PME force surface.

    The periodic bundle is built with ``auto_build_forces=False`` so the loader
    does not add CutoffNonPeriodic forces; here we replicate the canonical build
    order in periodic mode (vdw -> bonded -> Morse -> soft-pair -> 1-3 patch).
    Mirrors tools/sn2/run_sn2_replica.py::_finish_periodic_forces.
    """
    import openmm
    from openmm import unit

    cutoff_nm = float(pme_meta["nonbonded_cutoff_nm"])
    box = pme_meta["box_vectors_nm"]
    vectors = [openmm.Vec3(*row) for row in box] * unit.nanometer
    evb._boundary_mode = "periodic"
    evb._electrostatics_mode = pme_meta.get("electrostatics_mode", "per_state")
    evb._ewald_error_tolerance = float(pme_meta.get("ewald_error_tolerance", 5e-4))
    evb._evb_system_scaffold.setDefaultPeriodicBoxVectors(*vectors)

    evb.add_vdw_forces(mm_cutoff_distance=cutoff_nm, qm_cutoff_distance=cutoff_nm)
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    evb.replace_reactive_bonds_with_morse(morse_map())
    evb.add_reactive_softpair_vdw_forces(
        soft_pair_parameters_by_atom_type=SOFTPAIR_PARAMETERS,
    )
    # The Claisen changes 1-2/1-3 topology between diabats; restore per state.
    evb.add_state_dependent_onethree_exclusion_patches()


def finish_droplet_forces(evb, scaas_meta: dict, morse_map_override=None) -> None:
    """SCAAS spherical-droplet analogue of finish_periodic_forces.

    ``morse_map_override`` lets a non-aqueous system (e.g. the enzyme, where SUB sits on
    chain L not A) supply its own reactive Morse map; defaults to the aqueous ``morse_map()``.

    Built with ``auto_build_forces=False`` and ``solvate_scaas_sphere_states``
    (which sets ``_boundary_mode='scaas_sphere'`` and clears box vectors), so the
    cluster loader rebuilds the SAME force order in NON-periodic mode: because
    ``_boundary_mode != 'periodic'`` the nonbonded forces come out CutoffNonPeriodic
    with Coulomb in-line (no PME) -- the well-posed electrostatics for the net -2
    solute. SCAAS boundary restraints are added separately via ``enable_scaas`` at
    run time (not here). ``cutoff_nm`` should cover the droplet (>= diameter) so no
    intra-droplet pair is truncated.
    """
    evb._boundary_mode = "scaas_sphere"
    cutoff_nm = float(scaas_meta["nonbonded_cutoff_nm"])
    evb.add_vdw_forces(mm_cutoff_distance=cutoff_nm, qm_cutoff_distance=cutoff_nm)
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    evb.replace_reactive_bonds_with_morse(morse_map_override or morse_map())
    evb.add_reactive_softpair_vdw_forces(
        soft_pair_parameters_by_atom_type=SOFTPAIR_PARAMETERS,
    )
    evb.add_state_dependent_onethree_exclusion_patches()


def reactive_pair_indices(evb) -> list[tuple[int, int]]:
    """Scaffold index pairs of the forming/breaking reactive bonds."""
    import openmm

    pairs: set[tuple[int, int]] = set()
    for rf in getattr(evb, "_state_specific_reactive_vdw_forces", {}).values():
        if isinstance(rf, openmm.CustomBondForce):
            for bi in range(rf.getNumBonds()):
                a, b, _p = rf.getBondParameters(bi)
                pairs.add((min(a, b), max(a, b)))
    return sorted(pairs)


def add_reactive_distance_restraint(evb, *, k_kcal_mol_per_a2: float = 100.0,
                                    margin_a: float = 1.0, rmax_nm: float | None = None,
                                    k_kj_nm2: float | None = None) -> int:
    """One-sided wall ``0.5*k*step(r-rmax)*(r-rmax)^2`` capping each reactive pair.

    **Per-pair ``rmax = max(d_reactant, d_product) + margin``** (from the QM gas
    reference geometries), so BOTH diabatic endpoints lie inside the flat bottom
    and are never distorted, while runaway dissociation beyond that is firmly
    stopped. A uniform soft cap (the old ``rmax=2.6 A, k=10``) could not do this:
    2.6 A is below the breaking C-O product distance (~3.0) AND far below the
    forming C-C reactant distance (~5.0), and k=10 was too weak -- so the
    chorismate dianion's breaking C-O bond dissociated at the reactant endpoint
    (intramolecular dicarboxylate repulsion + solvation overwhelm the anharmonic
    Morse, whose restoring force vanishes past ~2 A), the fragment drifted into
    solvent, and a stray water collision blew the box up (~44% of replicas).

    ``k_kcal_mol_per_a2`` defaults to 100 (the old 10 let it leak). Legacy
    ``rmax_nm``/``k_kj_nm2`` are honoured if given (uniform cap, back-compat).
    """
    import numpy as np
    import openmm
    from openmm import app, unit

    pairs = reactive_pair_indices(evb)
    if not pairs:
        return 0

    if k_kj_nm2 is not None:
        k = float(k_kj_nm2)
    else:
        k = float(k_kcal_mol_per_a2) * 4.184 * 100.0

    force = openmm.CustomBondForce("0.5*k_react*step(r-rmax)*(r-rmax)^2")
    force.addGlobalParameter("k_react", k)
    force.addPerBondParameter("rmax")
    force.setUsesPeriodicBoundaryConditions(evb._boundary_mode == "periodic")

    if rmax_nm is not None:  # legacy uniform cap
        for a, b in pairs:
            force.addBond(a, b, [float(rmax_nm)])
    else:  # per-pair cap from the reactant/product reference geometries
        rp = app.PDBFile(str(INPUTS / "reactant.pdb")).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        pp = app.PDBFile(str(INPUTS / "product.pdb")).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        margin_nm = float(margin_a) / 10.0
        for a, b in pairs:
            d_r = float(np.linalg.norm(rp[a] - rp[b]))
            d_p = float(np.linalg.norm(pp[a] - pp[b]))
            force.addBond(a, b, [max(d_r, d_p) + margin_nm])
    evb._evb_system_scaffold.addForce(force)
    return len(pairs)
