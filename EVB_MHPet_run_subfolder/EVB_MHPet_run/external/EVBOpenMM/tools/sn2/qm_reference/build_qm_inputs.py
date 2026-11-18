"""Build an ORCA QM reference for the identity SN2  Cl- + CH3Cl -> ClCH3 + Cl-.

Purpose: an apples-to-apples QM benchmark for the EVB barriers (gas 13.25,
aqueous 20.0 kcal/mol), computed at a consistent level in gas and implicit
solvent, with properly characterised stationary points.

Stationary points (charge -1 overall for the reacting complex; CH3Cl neutral):
  - ch3cl    : CH3Cl monomer            (minimum, q=0)
  - clminus  : Cl- ion                  (single atom, q=-1)
  - complex  : [Cl...CH3Cl]- ion-dipole (minimum, q=-1)
  - ts       : [Cl...CH3...Cl]- D3h-like (1st-order saddle, q=-1)
Reference energies assembled downstream:
  E(separated) = E(ch3cl) + E(clminus);  barriers from complex and from separated.

Level of theory:
  geometry + freq (+IRC for TS) : wB97X-D3 / def2-TZVP   (RIJCOSX, def2/J, TightSCF)
  reference single point         : DLPNO-CCSD(T) / def2-TZVPP (def2-TZVPP/C, TightPNO)

IMPORTANT: each stage is a SEPARATE, self-contained ORCA input run as its own
process (chained via run.sh), NOT an ORCA `$new_job` stack -- `$new_job`
inherits the prior job's functional/dispersion, so a DLPNO job stacked after a
wB97X-D3 job runs "coupled cluster on a DFT determinant" with D3 active and
ORCA aborts. Geometry passes between stages through an `.xyz` file on disk.

Environments: gas, SMD(water), CPCM(water)  -- geometries re-optimised in each.

Run:
    python tools/sn2/qm_reference/build_qm_inputs.py --output-dir tools/sn2/qm_reference/runs
then generate the Slurm array with make_slurm.py and submit on MN5 (gp).
"""
from __future__ import annotations

import argparse
from pathlib import Path

# ----------------------------------------------------------------------------
# Geometries (Angstrom). CH3Cl + complex coords taken from the project SN2 PDB
# (inputs/pdb/CH3Cl_Cl-.pdb); TS is a symmetric D3h-like guess for OptTS.
# ----------------------------------------------------------------------------
CH3CL = [
    ("C", -0.580, -1.272, 0.000),
    ("H", -0.224, -2.281, 0.000),
    ("H", -0.224, -0.768, 0.874),
    ("H", -1.650, -1.272, 0.000),
    ("Cl", 0.006, -0.443, -1.437),
]
# ion-dipole complex: CH3Cl + backside Cl- (~4.08 A from C), straight from PDB
COMPLEX = CH3CL + [("Cl", -1.961, -3.388, 3.206)]

# D3h-like TS guess: C at origin, two axial Cl at +/-2.30 A, planar CH3 (z=0)
TS = [
    ("C", 0.000, 0.000, 0.000),
    ("Cl", 0.000, 0.000, 2.300),
    ("Cl", 0.000, 0.000, -2.300),
    ("H", 1.070, 0.000, 0.000),
    ("H", -0.535, 0.927, 0.000),
    ("H", -0.535, -0.927, 0.000),
]
CLMINUS = [("Cl", 0.000, 0.000, 0.000)]

SPECIES = {
    "ch3cl": dict(geom=CH3CL, charge=0, mult=1, kind="min"),
    "clminus": dict(geom=CLMINUS, charge=-1, mult=1, kind="atom"),
    "complex": dict(geom=COMPLEX, charge=-1, mult=1, kind="min"),
    "ts": dict(geom=TS, charge=-1, mult=1, kind="ts"),
    # Ground-state-first path: a relaxed scan of the forming C-Cl(nucleophile)
    # bond (atoms 0-5) from the optimised complex inward through the symmetric
    # TS. Gives the full reaction profile AND a high-quality TS guess to fall
    # back on if the direct OptTS (from the hand-built D3h guess) misbehaves.
    "scan": dict(geom=COMPLEX, charge=-1, mult=1, kind="scan"),
}

DFT = "wB97X-D3 def2-TZVP def2/J RIJCOSX TightSCF DefGrid3"
DLPNO = "DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C def2/J RIJCOSX TightSCF TightPNO"


def _xyz_inline(geom, charge, mult) -> str:
    lines = [f"* xyz {charge} {mult}"]
    for el, x, y, z in geom:
        lines.append(f"  {el:2s}  {x: .6f}  {y: .6f}  {z: .6f}")
    lines.append("*")
    return "\n".join(lines)


def _solvent_lines(env: str) -> tuple[str, str]:
    """Return (extra simple keyword, %cpcm block) for the environment."""
    if env == "cpcm":
        return "CPCM(water)", ""
    if env == "smd":
        return "", '%cpcm\n  smd true\n  SMDsolvent "water"\nend'
    return "", ""


def _input(simple: str, env: str, *, base: str, nprocs: int, maxcore: int,
           geom_spec, extra_blocks: str = "") -> str:
    solv_kw, solv_block = _solvent_lines(env)
    kw = simple + (f" {solv_kw}" if solv_kw else "")
    parts = [f"! {kw}", f'%base "{base}"', f"%pal nprocs {nprocs} end",
             f"%maxcore {maxcore}"]
    if solv_block:
        parts.append(solv_block)
    if extra_blocks:
        parts.append(extra_blocks)
    parts.append(geom_spec)
    return "\n".join(parts) + "\n"


def build_stage_files(name: str, spec: dict, env: str, *, nprocs: int, maxcore: int):
    """Return {filename: contents} plus the ordered ORCA invocation list for run.sh."""
    geom, charge, mult, kind = spec["geom"], spec["charge"], spec["mult"], spec["kind"]
    files: dict[str, str] = {}
    calls: list[str] = []
    inline = _xyz_inline(geom, charge, mult)
    xyzref = lambda f: f"* xyzfile {charge} {mult} {f} *"  # noqa: E731
    # SMD has no analytic Hessian in ORCA -> use numerical frequencies, a
    # numerical Hessian for the OptTS start, and a numerical IRC init Hessian.
    # (gas and CPCM support the analytic Hessian, which is much cheaper.)
    smd = env == "smd"
    freq_kw = "NumFreq" if smd else "Freq"
    irc_inithess = "calc_numfreq" if smd else "calc_anfreq"

    if kind == "atom":
        files["dft.inp"] = _input(DFT + " SP", env, base="dft", nprocs=nprocs,
                                   maxcore=maxcore, geom_spec=inline)
        files["dlpno.inp"] = _input(DLPNO + " SP", env, base="dlpno", nprocs=nprocs,
                                    maxcore=maxcore, geom_spec=inline)
        calls = ["dft.inp", "dlpno.inp"]
        return files, calls

    if kind == "scan":
        # Relaxed reaction-coordinate scan: compress C-Cl(nucleophile)=B(0,5)
        # from the loose complex (3.2 A) through the symmetric TS (~2.3 A) to
        # the bonded product side (1.78 A). Each point is a constrained opt, so
        # the first point also optimises the ground state. Writes
        # scan.relaxscanact.dat (E vs distance) = the DFT reaction profile.
        scan_blk = "%geom\n  Scan\n    B 0 5 = 3.20, 1.78, 22\n  end\nend"
        files["scan.inp"] = _input(DFT + " Opt", env, base="scan", nprocs=nprocs,
                                   maxcore=maxcore, geom_spec=inline,
                                   extra_blocks=scan_blk)
        calls = ["scan.inp"]
        return files, calls

    if kind == "ts":
        numhess = "\n  NumHess true" if smd else ""
        geom_blk = f"%geom\n  Calc_Hess true{numhess}\n  Recalc_Hess 5\nend"
        files["optts.inp"] = _input(DFT + f" OptTS {freq_kw}", env, base="optts",
                                    nprocs=nprocs, maxcore=maxcore,
                                    geom_spec=inline, extra_blocks=geom_blk)
        irc_blk = f"%irc\n  InitHess {irc_inithess}\n  MaxIter 60\nend"
        files["irc.inp"] = _input(DFT + " IRC", env, base="irc", nprocs=nprocs,
                                  maxcore=maxcore, geom_spec=xyzref("optts.xyz"),
                                  extra_blocks=irc_blk)
        files["dlpno.inp"] = _input(DLPNO + " SP", env, base="dlpno", nprocs=nprocs,
                                    maxcore=maxcore, geom_spec=xyzref("optts.xyz"))
        # DLPNO before IRC so the benchmark single point is never blocked by an
        # IRC that fails to converge (the IRC is only a connectivity check).
        calls = ["optts.inp", "dlpno.inp", "irc.inp"]
        return files, calls

    # minima
    files["opt.inp"] = _input(DFT + f" Opt {freq_kw}", env, base="opt", nprocs=nprocs,
                              maxcore=maxcore, geom_spec=inline)
    files["dlpno.inp"] = _input(DLPNO + " SP", env, base="dlpno", nprocs=nprocs,
                               maxcore=maxcore, geom_spec=xyzref("opt.xyz"))
    calls = ["opt.inp", "dlpno.inp"]
    return files, calls


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--nprocs", type=int, default=8)
    p.add_argument("--maxcore-mb", type=int, default=1800,
                   help="ORCA per-core memory. MN5 GPP auto-allocates 2GB/core, so keep "
                        "maxcore*nprocs under that (1800*8=14.4GB < 16GB).")
    p.add_argument("--environments", nargs="+", default=["gas", "smd", "cpcm"])
    args = p.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    run_dirs: list[str] = []
    for env in args.environments:
        for name, spec in SPECIES.items():
            run = args.output_dir / f"{env}_{name}"
            run.mkdir(parents=True, exist_ok=True)
            files, calls = build_stage_files(name, spec, env, nprocs=args.nprocs,
                                             maxcore=args.maxcore_mb)
            for fname, content in files.items():
                (run / fname).write_text(content)
            # run.sh chains the self-contained stages; && so a failed stage stops the rest
            sh = ["#!/bin/bash", "set -e", ""]
            # IRC is a non-essential connectivity check -> make it non-fatal so a
            # failed IRC never blocks the (already-completed) opt/DLPNO stages.
            sh += [f'${{ORCA_BIN}} {c} > {c.replace(".inp", ".out")}'
                   + (" || true" if c == "irc.inp" else "") for c in calls]
            (run / "run.sh").write_text("\n".join(sh) + "\n")
            run_dirs.append(run.name)
            print(f"[qm_ref] {run.name}: {', '.join(calls)}")
    (args.output_dir / "run_dirs.txt").write_text("\n".join(run_dirs) + "\n")
    print(f"[qm_ref] {len(run_dirs)} run dirs -> {args.output_dir / 'run_dirs.txt'}")


if __name__ == "__main__":
    main()
