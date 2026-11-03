"""Rebuild the deposited R OpenMM System in memory and compare it to the saved XML.

This is a static parameter/source audit. It creates no Context and evaluates no energy.
"""
from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path

import openmm
from openmm import app, unit

ROOT = Path(r"D:\MHETase")
TOP = ROOT / "pedro_paper_MD_inputs" / "MD" / "wtstep2.top"
CRD = ROOT / "mhetase_openmm_inputs" / "external_reference" / "SMD" / "wtstep2_8764.rst"
R_PDB = ROOT / "mhetase_paper_amber_R.pdb"
P_PDB = ROOT / "mhetase_product_geometry_candidate.pdb"
R_XML = ROOT / "mhetase_paper_amber_R_system.xml"
OUT = ROOT / "mhetase_openmm_inputs" / "paper_R_system_source_reproduction_audit.json"


def scalar(value, target_unit):
    return float(value.value_in_unit(target_unit))


def canon(seq):
    seq = tuple(int(x) for x in seq)
    rev = tuple(reversed(seq))
    return min(seq, rev)


def records_bonds(force):
    rows = []
    for i in range(force.getNumBonds()):
        a, b, r, k = force.getBondParameters(i)
        rows.append((tuple(sorted((int(a), int(b)))), scalar(r, unit.nanometer), scalar(k, unit.kilojoule_per_mole / unit.nanometer**2)))
    return sorted(rows)


def records_angles(force):
    rows = []
    for i in range(force.getNumAngles()):
        a, b, c, theta, k = force.getAngleParameters(i)
        rows.append((canon((a, b, c)), scalar(theta, unit.radian), scalar(k, unit.kilojoule_per_mole / unit.radian**2)))
    return sorted(rows)


def records_torsions(force):
    rows = []
    for i in range(force.getNumTorsions()):
        a, b, c, d, periodicity, phase, k = force.getTorsionParameters(i)
        rows.append((canon((a, b, c, d)), int(periodicity), scalar(phase, unit.radian), scalar(k, unit.kilojoule_per_mole)))
    return sorted(rows)


def records_cmap(force):
    maps = []
    for i in range(force.getNumMaps()):
        size, energies = force.getMapParameters(i)
        vals = tuple(float(e.value_in_unit(unit.kilojoule_per_mole)) if hasattr(e, "value_in_unit") else float(e) for e in energies)
        maps.append((int(size), vals))
    torsions = []
    for i in range(force.getNumTorsions()):
        map_index, a, b, c, d, e, f, g, h = force.getTorsionParameters(i)
        torsions.append((int(map_index), canon((a, b, c, d)), canon((e, f, g, h))))
    return maps, sorted(torsions)


def compare_rows(label, a, b, tol=1e-10):
    if len(a) != len(b):
        return {"label": label, "pass": False, "saved_count": len(a), "rebuilt_count": len(b), "max_abs_delta": None}
    max_delta = 0.0
    bad = 0
    for x, y in zip(a, b):
        if x[0] != y[0]:
            bad += 1
            continue
        for u, v in zip(x[1:], y[1:]):
            if isinstance(u, int) or isinstance(v, int):
                if u != v:
                    bad += 1
            else:
                delta = abs(float(u) - float(v))
                max_delta = max(max_delta, delta)
                if delta > tol:
                    bad += 1
    return {"label": label, "pass": bad == 0, "saved_count": len(a), "rebuilt_count": len(b), "max_abs_delta": max_delta, "mismatched_records_or_values": bad}


def main():
    for path in (TOP, CRD, R_PDB, P_PDB, R_XML):
        if not path.is_file():
            raise FileNotFoundError(path)

    prmtop = app.AmberPrmtopFile(str(TOP))
    inpcrd = app.AmberInpcrdFile(str(CRD))
    pdb = app.PDBFile(str(R_PDB))
    pdb_product = app.PDBFile(str(P_PDB))
    if prmtop.topology.getNumAtoms() != 73608 or inpcrd.positions is None or len(inpcrd.positions) != 73608:
        raise ValueError("Deposited topology/restart do not contain the expected 73,608 atoms")
    if len(list(pdb.topology.atoms())) != 73608 or len(list(pdb_product.topology.atoms())) != 73608:
        raise ValueError("R PDB does not contain 73,608 atoms")

    rebuilt = prmtop.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=None,
        rigidWater=False,
        removeCMMotion=True,
        ewaldErrorTolerance=0.0005,
    )
# The MD topology box is from an earlier NPT frame; use the deposited SMD restart box.
    rebuilt.setDefaultPeriodicBoxVectors(*inpcrd.boxVectors)
    saved = openmm.XmlSerializer.deserialize(R_XML.read_text(encoding="utf-8"))
    if not isinstance(saved, openmm.System):
        raise TypeError("Saved R XML is not an OpenMM System")

    if saved.getNumParticles() != rebuilt.getNumParticles():
        raise ValueError("Saved and rebuilt R particle counts differ")
    if saved.getNumConstraints() != rebuilt.getNumConstraints():
        raise ValueError("Saved and rebuilt R constraint counts differ")
    for i in range(saved.getNumParticles()):
        ma = scalar(saved.getParticleMass(i), unit.dalton)
        mb = scalar(rebuilt.getParticleMass(i), unit.dalton)
        if abs(ma - mb) > 1e-12:
            raise ValueError(f"Particle mass mismatch at {i}: {ma} vs {mb}")

    saved_forces = {type(f): f for f in saved.getForces()}
    rebuilt_forces = {type(f): f for f in rebuilt.getForces()}
    results = []
    for cls, label, fn in (
        (openmm.HarmonicBondForce, "bonds", records_bonds),
        (openmm.HarmonicAngleForce, "angles", records_angles),
        (openmm.PeriodicTorsionForce, "proper/improper torsions", records_torsions),
    ):
        if cls not in saved_forces or cls not in rebuilt_forces:
            raise ValueError(f"Missing force class {cls.__name__}")
        results.append(compare_rows(label, fn(saved_forces[cls]), fn(rebuilt_forces[cls])))

    if openmm.CMAPTorsionForce not in saved_forces or openmm.CMAPTorsionForce not in rebuilt_forces:
        raise ValueError("Missing CMAP force")
    smaps, storsions = records_cmap(saved_forces[openmm.CMAPTorsionForce])
    rmaps, rtorsions = records_cmap(rebuilt_forces[openmm.CMAPTorsionForce])
    cmap_pass = len(smaps) == len(rmaps) and storsions == rtorsions
    cmap_max = 0.0
    if cmap_pass:
        for (ss, se), (rs, re) in zip(smaps, rmaps):
            if ss != rs or len(se) != len(re):
                cmap_pass = False
                break
            if se:
                cmap_max = max(cmap_max, max(abs(x-y) for x, y in zip(se, re)))
        cmap_pass = cmap_pass and cmap_max <= 1e-10
    results.append({"label": "CMAP maps/torsions", "pass": cmap_pass, "saved_maps": len(smaps), "rebuilt_maps": len(rmaps), "saved_torsions": len(storsions), "rebuilt_torsions": len(rtorsions), "max_abs_energy_delta_kj_mol": cmap_max})

    snb = saved_forces[openmm.NonbondedForce]
    rnb = rebuilt_forces[openmm.NonbondedForce]
    particle_max = 0.0
    for i in range(snb.getNumParticles()):
        sp = snb.getParticleParameters(i)
        rp = rnb.getParticleParameters(i)
        for x, y, u in zip(sp, rp, (unit.elementary_charge, unit.nanometer, unit.kilojoule_per_mole)):
            particle_max = max(particle_max, abs(scalar(x, u)-scalar(y, u)))
    exception_max = 0.0
    sex = {}
    rex = {}
    for f, dest in ((snb, sex), (rnb, rex)):
        for i in range(f.getNumExceptions()):
            a, b, q, sig, eps = f.getExceptionParameters(i)
            dest[tuple(sorted((int(a), int(b))))] = (scalar(q, unit.elementary_charge**2), scalar(sig, unit.nanometer), scalar(eps, unit.kilojoule_per_mole))
    if set(sex) != set(rex):
        raise ValueError("Saved and rebuilt nonbonded exception pair sets differ")
    for key in sex:
        exception_max = max(exception_max, *(abs(x-y) for x, y in zip(sex[key], rex[key])))
    nb_settings = {
        "saved_method": snb.getNonbondedMethod(), "rebuilt_method": rnb.getNonbondedMethod(),
        "saved_cutoff_nm": scalar(snb.getCutoffDistance(), unit.nanometer), "rebuilt_cutoff_nm": scalar(rnb.getCutoffDistance(), unit.nanometer),
        "saved_ewald_tolerance": snb.getEwaldErrorTolerance(), "rebuilt_ewald_tolerance": rnb.getEwaldErrorTolerance(),
        "saved_exception_count": snb.getNumExceptions(), "rebuilt_exception_count": rnb.getNumExceptions(),
        "particle_parameter_max_abs_delta": particle_max, "exception_parameter_max_abs_delta": exception_max,
    }
    nb_pass = (nb_settings["saved_method"] == nb_settings["rebuilt_method"] and
               nb_settings["saved_cutoff_nm"] == nb_settings["rebuilt_cutoff_nm"] and
               nb_settings["saved_ewald_tolerance"] == nb_settings["rebuilt_ewald_tolerance"] and
               nb_settings["saved_exception_count"] == nb_settings["rebuilt_exception_count"] and
               particle_max <= 1e-10 and exception_max <= 1e-10)
    results.append({"label": "Nonbonded particles/exceptions/settings", "pass": nb_pass, **nb_settings})

    sb = saved.getDefaultPeriodicBoxVectors()
    rb = rebuilt.getDefaultPeriodicBoxVectors()
    box_max = max(abs(scalar(sb[i][j], unit.nanometer)-scalar(rb[i][j], unit.nanometer)) for i in range(3) for j in range(3))
    results.append({"label": "saved System vs SMD restart box", "pass": box_max <= 1e-10, "max_abs_delta_nm": box_max})
    r_pdb_box = pdb.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    p_pdb_box = pdb_product.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    smd_box = inpcrd.boxVectors
    pdb_system_box_max = max(abs(r_pdb_box[i][j] - scalar(smd_box[i][j], unit.nanometer)) for i in range(3) for j in range(3))
    p_pdb_system_box_max = max(abs(p_pdb_box[i][j] - scalar(smd_box[i][j], unit.nanometer)) for i in range(3) for j in range(3))
    results.append({"label": "R/P PDB CRYST1 box vs SMD restart", "pass": max(pdb_system_box_max, p_pdb_system_box_max) <= 5e-4, "R_max_delta_nm": pdb_system_box_max, "P_max_delta_nm": p_pdb_system_box_max, "tolerance_nm": 5e-4, "tolerance_reason": "CRYST1 rounds cell lengths to 0.001 angstrom and angles to 0.01 degree; the OpenMM System XML retains exact vectors."})


    coords_crd = inpcrd.positions.value_in_unit(unit.angstrom)
    coords_pdb = pdb.positions.value_in_unit(unit.angstrom)
    if len(coords_crd) != len(coords_pdb):
        raise ValueError("R coordinate/restart and PDB atom counts differ")
    deltas = [math.sqrt(sum((coords_crd[i][k]-coords_pdb[i][k])**2 for k in range(3))) for i in range(len(coords_crd))]
    rms = math.sqrt(sum(d*d for d in deltas) / len(deltas))
    max_displacement = max(deltas)

    force_types = [type(f).__name__ for f in saved.getForces()]
    summary = {
        "schema": "paper_amber_R_source_reproduction_audit_v1",
        "status": "PASS" if all(r["pass"] for r in results) else "FAIL",
        "openmm_version": openmm.__version__,
        "source_topology": str(TOP),
        "source_coordinates": str(CRD),
        "saved_system_xml": str(R_XML),
        "particle_count": saved.getNumParticles(),
        "force_types": force_types,
        "saved_force_counts": {"bonds": saved_forces[openmm.HarmonicBondForce].getNumBonds(), "angles": saved_forces[openmm.HarmonicAngleForce].getNumAngles(), "torsions": saved_forces[openmm.PeriodicTorsionForce].getNumTorsions(), "cmap_torsions": saved_forces[openmm.CMAPTorsionForce].getNumTorsions(), "nonbonded_exceptions": snb.getNumExceptions()},
        "topology_coordinate_comparison": {"atom_count": len(deltas), "rms_displacement_angstrom": rms, "max_displacement_angstrom": max_displacement},
        "SMD_restart_box_nm": [[scalar(v, unit.nanometer) for v in vec] for vec in inpcrd.boxVectors],
        "MD_prmtop_default_box_nm": [[float(v) for v in vec] for vec in prmtop.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)],
        "box_max_abs_delta_nm": box_max,
        "R_PDB_vs_SMD_restart_box_max_delta_nm": {"R": pdb_system_box_max, "P": p_pdb_system_box_max},
        "force_comparisons": results,
        "limitations": ["The deposited topology has no LEaP input/log, so this proves reconstruction from that topology, not its exact original force-field file names/version.", "This is a static OpenMM System comparison only; no Context, energy, minimization, QM, MD, FEP or EVB was run."],
    }
    OUT.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if summary["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
