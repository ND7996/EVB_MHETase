"""Set up the three SN2 C–Cl Morse-fitting scans (rigid / relaxed /
constrained-relaxed) using the current qmbio library.

This script runs in the ``qmbio`` conda environment (which has
mdtraj + the qmbio package). It only emits ORCA *input files*; the
QM jobs run externally on whatever compute the user prefers, then
``qmbio.applications.morse_fit.fitter`` consumes the outputs.

Inputs
------
The SN2 reactant PDB at
``tests/fixtures/sn2/gas/states/reactant/prepared.pdb`` lays out:

    chain A, resSeq 1, residue CCL  → C1, H1, H2, H3, CL1   (CH3Cl)
    chain B, resSeq 2, residue CL   → CL1                   (spectator Cl⁻)

The diabatic Morse fits the C–Cl bond *as it exists in state 1* — i.e.
the bonded CH3Cl monomer. We carve a QMCluster from residue 1 only
(automatically dropping the spectator Cl⁻) and scan the C1↔CL1 bond
within that cluster.

What this writes
----------------
Three sub-directories under ``--out-root`` (default ``scans/sn2_ccl/``):

    rigid/system.inp       — single-points along the bond, no Opt
    relaxed/system.inp     — full relaxed scan
    constrained/system.inp — relaxed scan with non-reactive valence frozen

After ORCA runs:

    cd <run_dir> && orca system.inp > system.out

Then fit with::

    python -m qmbio.applications.morse_fit.fitter \\
        --scan rigid:scans/sn2_ccl/rigid \\
        --scan relaxed:scans/sn2_ccl/relaxed \\
        --scan constrained:scans/sn2_ccl/constrained \\
        --qm-method B3LYP --qm-basis def2-TZVP \\
        --output morse_results.json
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

# qmbio lives in a separate conda env and is intended to be importable directly.
from qmbio import QMCluster, QMRegion, StructureContext
from qmbio.programs.ORCA import (
    Constraint,
    ORCAInputBuilder,
    ScanSpec,
)


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PDB = (
    REPO_ROOT / "tests" / "fixtures" / "sn2" / "gas" / "states" / "reactant" / "prepared.pdb"
)
DEFAULT_OUT_ROOT = REPO_ROOT / "scans" / "sn2_ccl"

# Atom spec mode: (resSeq, name). We rely on the residue-level QMRegion
# selection to drop the spectator chloride, so the cluster contains only
# residue 1's atoms — ``(1, "C1")`` and ``(1, "CL1")`` resolve unambiguously.
BOND_ATOM_I = (1, "C1")
BOND_ATOM_J = (1, "CL1")


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    p.add_argument("--method", default="B3LYP")
    p.add_argument("--basis", default="def2-TZVP")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--multiplicity", type=int, default=1)
    p.add_argument("--n-points", type=int, default=25)
    p.add_argument(
        "--compress",
        type=float,
        default=None,
        help="Lower bound multiplier on covalent r0. When omitted, qmbio's "
        "ScanSpec.bond_around_equilibrium default is used (currently 0.85).",
    )
    p.add_argument(
        "--extend",
        type=float,
        default=None,
        help="Upper bound multiplier on covalent r0. When omitted, qmbio's default is used (currently 2.5).",
    )
    p.add_argument("--nprocs", type=int, default=1)
    p.add_argument("--maxcore-mb", type=int, default=2000)
    p.add_argument(
        "--extra-keyword",
        action="append",
        default=["RIJCOSX", "def2/J", "TightSCF"],
        help=(
            "Extra ! ORCA keyword. Repeatable. Defaults: RIJCOSX def2/J TightSCF "
            "(RI for Coulomb + COSX for exchange — standard hybrid-DFT acceleration "
            "for ORCA 6, requires a /J auxiliary basis to be on the keyword line)."
        ),
    )
    p.add_argument(
        "--modes",
        nargs="+",
        choices=("rigid", "relaxed", "constrained"),
        default=("rigid", "relaxed", "constrained"),
        help="Subset of scan modes to emit.",
    )
    return p.parse_args(argv)


def build_cluster(pdb_path: Path) -> QMCluster:
    """Carve the CH3Cl QM cluster from the SN2 reactant PDB."""
    context = StructureContext.from_pdb(str(pdb_path))
    # residue 1 = CCL (the bonded CH3Cl); residue 2 = the spectator Cl⁻.
    region = QMRegion.from_residues(context, [1])
    return QMCluster.from_region(region, cap="none")


def make_scan(
    *,
    cluster: QMCluster,
    n_points: int,
    compress: float | None,
    extend: float | None,
    rigid: bool,
) -> ScanSpec:
    """Use qmbio's covalent-radii heuristic for the bond range.

    ``compress`` and ``extend`` of ``None`` inherit the library defaults so
    qmbio-side tuning automatically propagates.
    """
    kwargs: dict = {"n_points": n_points, "rigid": rigid}
    if compress is not None:
        kwargs["compress"] = float(compress)
    if extend is not None:
        kwargs["extend"] = float(extend)
    return ScanSpec.bond_around_equilibrium(
        BOND_ATOM_I,
        BOND_ATOM_J,
        context=cluster,
        **kwargs,
    )


def make_orca_input(
    *,
    cluster: QMCluster,
    scan: ScanSpec,
    constraints: Sequence[Constraint] | None,
    method: str,
    basis: str,
    charge: int,
    multiplicity: int,
    nprocs: int,
    maxcore_mb: int,
    extra_keywords: Sequence[str],
    out_dir: Path,
    title: str = "system",
) -> Path:
    """Write a single ORCA input via the canonical builder."""
    builder = ORCAInputBuilder(
        cluster=cluster,
        method=method,
        basis=basis,
        charge=charge,
        multiplicity=multiplicity,
        scan=scan,
        constraints=constraints if constraints else None,
        nprocs=nprocs,
        maxcore_mb=maxcore_mb,
        title=title,
        extra_simple_keywords=tuple(extra_keywords),
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    return builder.prepare_run_directory(out_dir)


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)

    print(f"[setup] reading {args.pdb}")
    cluster = build_cluster(args.pdb)
    print(
        f"[setup] cluster: {cluster.n_atoms} atoms — "
        f"{[a.name for a in cluster.topology.atoms]}"
    )

    args.out_root.mkdir(parents=True, exist_ok=True)
    written: list[tuple[str, Path]] = []

    for mode in args.modes:
        rigid = mode == "rigid"
        scan = make_scan(
            cluster=cluster,
            n_points=args.n_points,
            compress=args.compress,
            extend=args.extend,
            rigid=rigid,
        )
        if mode == "constrained":
            constraints = Constraint.freeze_non_reactive_valence(
                scan, cluster=cluster
            )
        else:
            constraints = ()

        inp_path = make_orca_input(
            cluster=cluster,
            scan=scan,
            constraints=constraints,
            method=args.method,
            basis=args.basis,
            charge=args.charge,
            multiplicity=args.multiplicity,
            nprocs=args.nprocs,
            maxcore_mb=args.maxcore_mb,
            extra_keywords=args.extra_keyword,
            out_dir=args.out_root / mode,
        )
        written.append((mode, inp_path))
        n_constraints = len(constraints) if constraints else 0
        print(
            f"[setup] {mode:11s}  scan r∈[{scan.start:.3f}, {scan.end:.3f}] Å, "
            f"n={scan.n_points}  rigid={scan.rigid}  constraints={n_constraints}  "
            f"→ {inp_path.relative_to(args.out_root.parent.parent)}"
        )

    print()
    print("Run each scan externally:")
    for mode, inp in written:
        run_dir = inp.parent
        print(f"  cd {run_dir} && orca {inp.name} > system.out")
    print()
    print("Then fit with the qmbio fitter:")
    print(
        f"  python -m qmbio.applications.morse_fit.fitter \\"
    )
    for mode, inp in written:
        print(f"      --scan {mode}:{inp.parent} \\")
    print(
        f"      --qm-method {args.method} --qm-basis {args.basis} \\\n"
        f"      --output {args.out_root}/morse_results.json"
    )


if __name__ == "__main__":
    main()
