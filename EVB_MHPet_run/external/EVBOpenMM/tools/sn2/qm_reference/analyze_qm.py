"""Parse the SN2 ORCA QM reference and assemble the barrier table vs EVB.

Operates on a local copy of the ``runs/`` tree (rsync the MN5 outputs back
first). For each ``<env>_<species>`` run dir it reads the separate ORCA stage
outputs:
  opt.out / optts.out : DFT (wB97X-D3) electronic energy + Gibbs free energy
                        + harmonic frequencies (imaginary-mode count)
  dlpno.out           : DLPNO-CCSD(T) electronic energy (the reference SP)
  irc.out             : TS IRC (connectivity check -- normal termination)
  scan.relaxscanact.dat : relaxed reaction-coordinate profile (ground-state path)

Barriers are reported per environment (gas / smd / cpcm) from BOTH the
ion-dipole complex and the separated reactants, at three levels:
  - DFT electronic            (E_TS - E_react)
  - DLPNO-CCSD(T) electronic  (the benchmark electronic barrier)
  - Gibbs                     (DLPNO electronic + DFT thermal/ZPE correction)
and compared to EVB (gas 13.25, aqueous 20.0 kcal/mol) and experiment
(gas central 13.9, aqueous 26.6 from separated reactants).

Usage:
    python tools/sn2/qm_reference/analyze_qm.py --runs-dir tools/sn2/qm_reference/runs
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

HA2KCAL = 627.5094740631

ENVS = ["gas", "smd", "cpcm"]
EVB = {"gas": 13.25, "aqueous": 20.0}
EXP = {"gas_central": 13.9, "aqueous_separated": 26.6}


def _floats(pattern: str, text: str) -> list[float]:
    return [float(m) for m in re.findall(pattern, text)]


def parse_out(path: Path) -> dict:
    """Pull energies / Gibbs / imaginary-mode count from one ORCA .out file."""
    if not path.is_file():
        return {"present": False}
    t = path.read_text(errors="ignore")
    out: dict = {"present": True,
                 "terminated_normally": "ORCA TERMINATED NORMALLY" in t}
    sp = _floats(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
    if sp:
        out["e_scf_ha"] = sp[-1]            # last = optimised / final
    cc = _floats(r"E\(CCSD\(T\)\)\s+\.\.\.\s+(-?\d+\.\d+)", t)
    if cc:
        out["e_ccsdt_ha"] = cc[-1]
    g = _floats(r"Final Gibbs free energy\s+\.\.\.\s+(-?\d+\.\d+)", t)
    if g:
        out["g_ha"] = g[-1]
    # thermal+ZPE correction G - E_el (ORCA prints "G-E(el)")
    gcorr = _floats(r"G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+)", t)
    if gcorr:
        out["g_minus_eel_ha"] = gcorr[-1]
    # Count imaginary modes in the LAST "VIBRATIONAL FREQUENCIES" block only.
    # OptTS recomputes the Hessian (Calc_Hess + Recalc_Hess + final Freq), so the
    # same single TS mode is printed in several blocks -- counting all blocks
    # double-counts. The final block is the definitive frequency analysis.
    blocks = re.split(r"VIBRATIONAL FREQUENCIES", t)
    last = blocks[-1] if len(blocks) > 1 else t
    out["n_imag"] = len(re.findall(r"\*\*\*imaginary mode\*\*\*", last))
    imag = _floats(r"(-?\d+\.\d+)\s*cm\*\*-1\s*\*\*\*imaginary mode\*\*\*", last)
    if imag:
        out["imag_freqs_cm"] = imag
    return out


def species_energies(run: Path, kind: str) -> dict:
    """Return assembled energies for one species run dir."""
    geom_out = {"min": "opt.out", "atom": "dft.out", "ts": "optts.out"}.get(kind)
    geom = parse_out(run / geom_out) if geom_out else {}
    dlpno = parse_out(run / "dlpno.out")
    rec = {
        "e_dft_ha": geom.get("e_scf_ha"),
        "e_dlpno_ha": dlpno.get("e_ccsdt_ha") or dlpno.get("e_scf_ha"),
        "g_ha": geom.get("g_ha"),
        "g_minus_eel_ha": geom.get("g_minus_eel_ha"),
        "n_imag": geom.get("n_imag", 0),
        "imag_freqs_cm": geom.get("imag_freqs_cm"),
        "geom_ok": geom.get("terminated_normally", False),
        "dlpno_ok": dlpno.get("terminated_normally", False),
    }
    if kind == "ts":
        irc = parse_out(run / "irc.out")
        rec["irc_ok"] = irc.get("terminated_normally", False)
    return rec


def kcal(a_ha, b_ha):
    if a_ha is None or b_ha is None:
        return None
    return (a_ha - b_ha) * HA2KCAL


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs-dir", type=Path, default=Path("tools/sn2/qm_reference/runs"))
    p.add_argument("--json-out", type=Path, default=Path("tools/sn2/qm_reference/qm_reference_results.json"))
    args = p.parse_args()

    kinds = {"ch3cl": "min", "clminus": "atom", "complex": "min", "ts": "ts"}
    data: dict = {}
    for env in ENVS:
        data[env] = {}
        for sp, kind in kinds.items():
            run = args.runs_dir / f"{env}_{sp}"
            data[env][sp] = species_energies(run, kind) if run.is_dir() else None

    print("=" * 78)
    print("SN2  Cl- + CH3Cl  ORCA reference (wB97X-D3/def2-TZVP // DLPNO-CCSD(T)/def2-TZVPP)")
    print("=" * 78)
    summary: dict = {}
    for env in ENVS:
        d = data[env]
        if not all(d.get(s) for s in kinds):
            print(f"\n[{env}] incomplete -- missing species, skipping"); continue
        ts, cx, mc, ci = d["ts"], d["complex"], d["ch3cl"], d["clminus"]
        # validation flags
        print(f"\n### {env.upper()} ###")
        print(f"  TS imaginary modes: {ts['n_imag']}  {ts.get('imag_freqs_cm')}  "
              f"(expect exactly 1); IRC ok={ts.get('irc_ok')}")
        for s in kinds:
            r = d[s]
            print(f"  {s:8s} geom_ok={r['geom_ok']} dlpno_ok={r['dlpno_ok']} "
                  f"n_imag={r['n_imag']}")
        # separated-reactant energies
        e_sep_dft = (mc["e_dft_ha"] or 0) + (ci["e_dft_ha"] or 0)
        e_sep_dlpno = (mc["e_dlpno_ha"] or 0) + (ci["e_dlpno_ha"] or 0)
        g_sep = (mc["g_ha"] or 0) + (ci["g_ha"] or 0) if (mc["g_ha"] and ci["g_ha"]) else None
        rows = {
            "dft_complex": kcal(ts["e_dft_ha"], cx["e_dft_ha"]),
            "dft_separated": kcal(ts["e_dft_ha"], e_sep_dft),
            "dlpno_complex": kcal(ts["e_dlpno_ha"], cx["e_dlpno_ha"]),
            "dlpno_separated": kcal(ts["e_dlpno_ha"], e_sep_dlpno),
        }
        # Gibbs barrier = DLPNO electronic + DFT thermal correction (G - E_el)
        if ts["g_minus_eel_ha"] is not None and cx["g_minus_eel_ha"] is not None:
            dgcorr_cx = (ts["g_minus_eel_ha"] - cx["g_minus_eel_ha"]) * HA2KCAL
            rows["gibbs_complex"] = (rows["dlpno_complex"] + dgcorr_cx
                                     if rows["dlpno_complex"] is not None else None)
        f = lambda v: f"{v:.2f}" if v is not None else " n/a"  # noqa: E731
        if rows["dft_complex"] is None or rows["dlpno_complex"] is None:
            print("  -- incomplete (a stationary point failed/missing); skipping barriers")
            summary[env] = rows
            continue
        print(f"  ΔE‡ DFT   : complex {f(rows['dft_complex'])}   "
              f"separated {f(rows['dft_separated'])}  kcal/mol")
        print(f"  ΔE‡ DLPNO : complex {f(rows['dlpno_complex'])}   "
              f"separated {f(rows['dlpno_separated'])}  kcal/mol")
        if rows.get("gibbs_complex") is not None:
            print(f"  ΔG‡ DLPNO+thermal : complex {f(rows['gibbs_complex'])}  kcal/mol")
        if g_sep is not None and cx["g_ha"] is not None:
            print(f"  complexation ΔG (sep->complex): {(cx['g_ha']-g_sep)*HA2KCAL:.2f} kcal/mol")
        summary[env] = rows

    print("\n" + "=" * 78)
    print("COMPARISON")
    print(f"  EVB gas {EVB['gas']:.2f} | EVB aqueous {EVB['aqueous']:.2f}")
    print(f"  exp gas central {EXP['gas_central']} | exp aqueous (sep) {EXP['aqueous_separated']}")
    if "gas" in summary:
        print(f"  QM gas DLPNO complex barrier: {summary['gas'].get('dlpno_complex')}")
    for env in ("smd", "cpcm"):
        if env in summary:
            print(f"  QM {env} DLPNO complex barrier: {summary[env].get('dlpno_complex')}  "
                  f"(vs EVB aqueous {EVB['aqueous']})")
    args.json_out.write_text(json.dumps({"energies": data, "barriers": summary}, indent=2))
    print(f"\n[qm_ref] wrote {args.json_out}")


if __name__ == "__main__":
    main()
