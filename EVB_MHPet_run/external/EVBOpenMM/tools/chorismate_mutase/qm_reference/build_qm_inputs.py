"""Build the ORCA QM reference for chorismate -> prephenate (Claisen [3,3]).

Apples-to-apples QM benchmark for the EVB calibration: gas + implicit-solvent
energetics at a consistent level, properly characterised stationary points, and
QM dissociation curves for the two reactive bonds (Morse fit downstream).

Reacting species: chorismate / prephenate DIANION (net charge -2, singlet).
Claisen [3,3]: break O7-C5 ether (0-based atoms 6-5), form C1-C9 (atoms 3-8).

Stage A (this build): reactant + product Opt+Freq in gas/CPCM/SMD (-> ΔG°), and
  a GAS relaxed scan of the forming C1-C9 bond (-> approximate barrier + TS guess
  + the C1-C9 dissociation curve). DLPNO-CCSD(T) benchmark SP on opt minima.
Stage B (after A, built from the scan max): OptTS+Freq+IRC in each environment.

Level of theory (matches the SN2 reference for consistency):
  geometry/freq/scan : wB97X-D3 / def2-TZVP  (RIJCOSX, def2/J, TightSCF)
  benchmark SP       : DLPNO-CCSD(T) / def2-TZVPP (def2-TZVPP/C, TightPNO)

Each stage is a SELF-CONTAINED ORCA input (no $new_job: it inherits functional/
dispersion and corrupts a stacked DLPNO job). Geometry passes via .xyz on disk.

Run:  python build_qm_inputs.py --output-dir runs_stageA
"""
from __future__ import annotations
import argparse, shutil
from pathlib import Path

CHARGE, MULT = -2, 1
C1, C5, O7, C9 = 3, 5, 6, 8          # 0-based, verified against the dianion xyz
DFT = "wB97X-D3 ma-def2-TZVP RIJCOSX def2/J TightSCF"
DLPNO = "DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C RIJCOSX TightSCF TightPNO"
HERE = Path(__file__).resolve().parent
STRUCT = HERE / "structures"

def solvent_block(env):
    if env == "gas":  return "", ""
    if env == "cpcm": return " CPCM(water)", ""
    if env == "smd":  return "", '%cpcm\n  smd true\n  SMDsolvent "water"\nend\n'
    raise ValueError(env)

def xyz_body(path):
    L = path.read_text().splitlines()
    n = int(L[0].split()[0])
    return "\n".join(L[2:2 + n])

def inp(simple, env, *, base, nprocs, maxcore, geom_xyz=None, xyzfile=None, extra=""):
    s_kw, s_blk = solvent_block(env)
    head = f"! {simple}{s_kw}\n%base \"{base}\"\n%pal nprocs {nprocs} end\n%maxcore {maxcore}\n"
    if xyzfile is not None:                      # runtime geometry handoff (from a prior stage)
        coords = f"* xyzfile {CHARGE} {MULT} {xyzfile}\n"
    else:                                        # inline a build-time structure
        coords = f"* xyz {CHARGE} {MULT}\n{xyz_body(geom_xyz)}\n*\n"
    return head + s_blk + extra + coords

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", default=str(HERE / "runs_stageA"))
    ap.add_argument("--nprocs", type=int, default=16)
    ap.add_argument("--maxcore", type=int, default=3500)
    a = ap.parse_args()
    out = Path(a.output_dir); out.mkdir(parents=True, exist_ok=True)
    kw = dict(nprocs=a.nprocs, maxcore=a.maxcore)

    react = STRUCT / "chorismate_reactive_dianion.xyz"
    prod  = STRUCT / "prephenate_dianion.xyz"
    jobs = {}
    for env in ("gas", "cpcm", "smd"):
        fk = "NumFreq" if env == "smd" else "Freq"   # SMD has no analytic Hessian
        # reactant / product minima: Opt+Freq then DLPNO SP (separate inputs)
        for tag, geom in (("react", react), ("prod", prod)):
            d = out / f"{tag}_{env}"; d.mkdir(parents=True, exist_ok=True)
            (d / "opt.inp").write_text(inp(f"{DFT} Opt {fk}", env, base="opt", geom_xyz=geom, **kw))
            jobs[f"{tag}_{env}"] = ["opt.inp"]
    # gas relaxed scan of the forming C1-C9 bond (4.95 -> 1.55 A): barrier + TS guess + Morse curve
    d = out / "scan_gas"; d.mkdir(parents=True, exist_ok=True)
    scan_blk = f"%geom Scan B {C1} {C9} = 4.95, 1.55, 18 end end\n"
    (d / "scan.inp").write_text(inp(f"{DFT} Opt", "gas", base="scan", geom_xyz=react, extra=scan_blk, **kw))
    jobs["scan_gas"] = ["scan.inp"]

    # per-job run.sh (separate ORCA processes, geometry via .xyz)
    for job, calls in jobs.items():
        sh = ["#!/bin/bash", "set -e", 'ORCA_BIN="${ORCA_BIN:?set ORCA_BIN}"']
        sh += [f"${{ORCA_BIN}} {c} > {c[:-4]}.out" for c in calls]
        (out / job / "run.sh").write_text("\n".join(sh) + "\n")
    print(f"built {len(jobs)} jobs in {out}:")
    for j, c in jobs.items(): print(f"  {j}: {c}")
    print("\nNext: make_slurm.py for the MN5 (gp) array, then submit. Stage B (OptTS) "
          "is built from scan_gas after it finishes.")

if __name__ == "__main__":
    main()
