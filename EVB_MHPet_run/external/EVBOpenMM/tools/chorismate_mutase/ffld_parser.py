"""Deprecated shim -- OPLS-AA/M ffld_server parsing now lives in the library.

Kept so existing ``from ffld_parser import parse_ffld`` imports keep working.
New code should import from :mod:`evbopenmm.parameterizer.opls` directly.
"""
from evbopenmm.parameterizer.opls import FfldAtom, FfldFF, parse_ffld  # noqa: F401

__all__ = ["FfldAtom", "FfldFF", "parse_ffld"]


if __name__ == "__main__":
    import sys
    for f in sys.argv[1:]:
        ff = parse_ffld(f)
        qsum = sum(a.charge for a in ff.atoms)
        print(f"\n=== {f}  (molecule='{ff.molecule}') ===")
        print(f"  atoms={len(ff.atoms)}  sum(charge)={qsum:+.4f}  declared total={ff.total_charge:+.2f}")
        print(f"  stretch={len(ff.stretch)}  bending={len(ff.bending)}  "
              f"proper={len(ff.proper)}  improper={len(ff.improper)}")
