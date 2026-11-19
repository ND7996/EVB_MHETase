"""Stage B of the chorismate->prephenate QM reference: characterise the TS, built
from the Stage-A gas relaxed scan (run on MN5, pulled back into runs_stageA/scan_gas).

Steps:
  1. read the C1-C9 relaxed scan -> pick the maximum-energy frame as the TS guess;
  2. emit OptTS+Freq(+IRC in gas) in gas/CPCM/SMD from that guess;
  3. emit a gas relaxed scan of the BREAKING O7-C5 ether bond -> its Morse curve
     (the C1-C9 forming-bond Morse comes from the Stage-A scan).

Run after Stage A returns:  python build_stageB.py --scan-dir runs_stageA/scan_gas
then make_slurm.py --runs-dir runs_stageB and submit on MN5.
"""
from __future__ import annotations
import argparse
from pathlib import Path

CHARGE, MULT = -2, 1
C1, C5, O7, C9 = 3, 5, 6, 8
DFT = "wB97X-D3 ma-def2-TZVP RIJCOSX def2/J TightSCF"
HERE = Path(__file__).resolve().parent

def solvent_block(env):
    return {"gas": ("", ""), "cpcm": (" CPCM(water)", ""),
            "smd": ("", '%cpcm\n  smd true\n  SMDsolvent "water"\nend\n')}[env]

def parse_scan(scan_dir: Path):
    """Return (els, xyz_of_max_E_frame). Uses ORCA relaxed-scan trajectory + energies."""
    # energies: scan.relaxscanact.dat (col: coordinate, energy) or parse scan.out
    dat = scan_dir / "scan.relaxscanact.dat"
    energies = []
    if dat.exists():
        for ln in dat.read_text().splitlines():
            p = ln.split()
            if len(p) >= 2:
                try: energies.append(float(p[1]))
                except ValueError: pass
    # frames: multi-structure trajectory
    traj = None
    for cand in ("scan.allxyz", "scan_trj.xyz", "scan.xyz"):
        if (scan_dir / cand).exists():
            traj = scan_dir / cand; break
    if traj is None:
        raise SystemExit(f"no scan trajectory in {scan_dir}")
    txt = traj.read_text()
    if traj.suffix == ".allxyz":
        blocks = [b for b in txt.split(">") if b.strip()]
        frames = []
        for b in blocks:
            L = [x for x in b.strip().splitlines() if x.strip()]
            n = int(L[0].split()[0]); body = L[2:2+n]
            frames.append(body)
    else:
        L = txt.splitlines(); frames = []; i = 0
        while i < len(L):
            if not L[i].strip(): i += 1; continue
            n = int(L[i].split()[0]); frames.append(L[i+2:i+2+n]); i += 2 + n
    if not energies:                       # fall back: assume monotonic frame index
        raise SystemExit("no scan energies parsed (need scan.relaxscanact.dat)")
    import numpy as np
    imax = max(range(len(energies)), key=lambda k: energies[k])
    # the concerted bond-break snaps between imax and imax+1; interpolate 50/50
    # for a TS guess with BOTH bonds partially engaged (better OptTS start than
    # the pre-snap max-E frame, where the breaking bond is still intact).
    j = min(imax + 1, len(frames) - 1)
    def arr(fr): return np.array([[float(v) for v in ln.split()[1:4]] for ln in fr])
    els = [ln.split()[0] for ln in frames[imax]]
    mid = 0.5 * (arr(frames[imax]) + arr(frames[j]))
    body = [f"{e:2s} {r[0]:14.8f} {r[1]:14.8f} {r[2]:14.8f}" for e, r in zip(els, mid)]
    print(f"scan: {len(frames)} frames; max E at frame {imax} "
          f"(~{(energies[imax]-energies[0])*627.509:.1f} kcal/mol); TS guess = midpoint of "
          f"frames {imax}/{j} (concerted)")
    return body

def inp(simple, env, *, base, nprocs, maxcore, body=None, xyzfile=None, extra=""):
    s_kw, s_blk = solvent_block(env)
    head = f"! {simple}{s_kw}\n%base \"{base}\"\n%pal nprocs {nprocs} end\n%maxcore {maxcore}\n"
    coords = f"* xyzfile {CHARGE} {MULT} {xyzfile}\n" if xyzfile else f"* xyz {CHARGE} {MULT}\n" + "\n".join(body) + "\n*\n"
    return head + s_blk + extra + coords

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-dir", type=Path, default=HERE / "runs_stageA/scan_gas")
    ap.add_argument("--output-dir", type=Path, default=HERE / "runs_stageB")
    ap.add_argument("--nprocs", type=int, default=16); ap.add_argument("--maxcore", type=int, default=3500)
    a = ap.parse_args()
    ts_body = parse_scan(a.scan_dir)
    out = a.output_dir; out.mkdir(parents=True, exist_ok=True)
    (out / "ts_guess.xyz").write_text(f"{len(ts_body)}\n\n" + "\n".join(ts_body) + "\n")
    kw = dict(nprocs=a.nprocs, maxcore=a.maxcore)
    jobs = {}
    for env in ("gas", "cpcm", "smd"):
        numh = env == "smd"
        fk = "NumFreq" if numh else "Freq"
        hess = "%geom Calc_Hess true" + (" NumHess true" if numh else "") + " end\n"
        d = out / f"ts_{env}"; d.mkdir(parents=True, exist_ok=True)
        (d / "ts_guess.xyz").write_text((out / "ts_guess.xyz").read_text())
        (d / "optts.inp").write_text(inp(f"{DFT} OptTS {fk}", env, base="optts",
                                         xyzfile="ts_guess.xyz", extra=hess, **kw))
        calls = ["optts.inp"]
        if env == "gas":                        # IRC connectivity check (gas, analytic), non-fatal
            (d / "irc.inp").write_text(inp(f"{DFT} IRC", env, base="irc", xyzfile="optts.xyz", **kw))
            calls.append("irc.inp")
        jobs[f"ts_{env}"] = calls
    # breaking-bond O7-C5 relaxed scan (gas) -> Morse curve for the ether bond
    d = out / "scan_O7C5_gas"; d.mkdir(parents=True, exist_ok=True)
    (d / "react.xyz").write_text((HERE / "structures/chorismate_reactive_dianion.xyz").read_text())
    sb = f"%geom Scan B {O7} {C5} = 1.45, 3.20, 16 end end\n"
    (d / "scan.inp").write_text(inp(f"{DFT} Opt", "gas", base="scan", xyzfile="react.xyz", extra=sb, **kw))
    jobs["scan_O7C5_gas"] = ["scan.inp"]
    for job, calls in jobs.items():
        sh = ["#!/bin/bash", "set -e", 'ORCA_BIN="${ORCA_BIN:?set ORCA_BIN}"']
        sh += [f"${{ORCA_BIN}} {c} > {c[:-4]}.out" + (" || true" if c == "irc.inp" else "") for c in calls]
        (out / job / "run.sh").write_text("\n".join(sh) + "\n")
    (out / "run_dirs.txt").write_text("\n".join(jobs) + "\n")
    print(f"built {len(jobs)} Stage-B jobs in {out}: {list(jobs)}")

if __name__ == "__main__":
    main()
