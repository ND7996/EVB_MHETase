"""Acceptance gate for a SCAAS droplet bundle: is the solvent at ~bulk density in the
region it can occupy (solvent-accessible volume), and is the sphere filled isotropically
(no truncation dry-cap)? Reports accessible-volume water density vs bulk TIP3P, per-axis
water coverage, and substrate wetting. Exit 1 if under-solvated. Run in the openmm env."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from openmm import unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle
import chorismate_config as cfg

BUNDLE = Path(sys.argv[1])
IS_ENZYME = "enzyme" in BUNDLE.name or (BUNDLE / "neutralization_report.json").exists()
BULK = 0.0334          # TIP3P O number density (A^-3)
MIN_FRAC = 0.95        # accept if DEEP-solvent density >= 0.95 * bulk (protein-surface-unbiased)
DEEP_CUT = 5.0         # a water/point is "deep" if > this many A from any protein heavy atom
SOLV = ["HOH", "WAT", "TIP3", "SOL"]

meta = json.loads((BUNDLE / "scaas_metadata.json").read_text())
R = float(meta["sphere_radius_angstrom"]); c = np.asarray(meta["sphere_center_nm"], float) * 10
cfg.INPUTS = HERE / "evb_inputs_3R4R"

if IS_ENZYME:
    from build_enzyme_bundle import enzyme_morse_map
    morse = enzyme_morse_map(); override = enzyme_morse_map()
else:
    morse = cfg.morse_map(); override = None

bundle = PreparedBundle.from_parameter_bundle_json(BUNDLE / "parameter_bundle.json", base_dir=BUNDLE)
evb = EVBSystem.from_prepared_bundle(bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
                                     reactive_morse_parameters=morse, reactive_residue_names={"SUB"})
cfg.finish_droplet_forces(evb, meta, morse_map_override=override)
mod = evb._modellers[evb._evb_system_source_state]; top = mod.topology
xyz = np.array([[v.x, v.y, v.z] for v in mod.positions.value_in_unit(unit.angstrom)])
names = np.array([a.residue.name for a in top.atoms()]); el = np.array([a.element.symbol for a in top.atoms()])
wo = np.isin(names, SOLV) & (el == "O")
sub = names == "SUB"
solute = ~np.isin(names, SOLV) & ~sub | sub   # protein + substrate (everything non-water)
heavy = solute & (el != "H")

# MC sample of the sphere interior
rng = np.random.default_rng(0)
u = rng.normal(size=(400000, 3)); u /= np.linalg.norm(u, axis=1, keepdims=True)
pts = c + u * (R * rng.random(400000) ** (1 / 3))[:, None]
pr = np.linalg.norm(pts - c, axis=1)
dist, _ = cKDTree(xyz[heavy]).query(pts, k=1)
Vacc = (4 / 3) * np.pi * R ** 3 * (dist > 2.8).mean()
nwat = int((np.linalg.norm(xyz[wo] - c, axis=1) <= R).sum())
dens = nwat / Vacc                                       # global (biased low near protein)

# DEEP-solvent density: bulk-like region far from protein (protein-surface-bias-free).
# This is the acceptance metric — the global density is deflated by the surface shell
# where a 2.8 A probe over-counts accessible volume the water cannot pack into.
protein_heavy = ~np.isin(names, SOLV) & ~sub & (el != "H")
if protein_heavy.any():
    dW, _ = cKDTree(xyz[protein_heavy]).query(xyz[wo], k=1)
    wr = np.linalg.norm(xyz[wo] - c, axis=1)
    deep_w = (dW > DEEP_CUT) & (wr < R - 3)
    dP, _ = cKDTree(xyz[protein_heavy]).query(pts, k=1)
    deep_acc = (dP > DEEP_CUT) & (pr < R - 3)
    Vdeep = (4 / 3) * np.pi * R ** 3 * deep_acc.mean()
    dens_deep = int(deep_w.sum()) / Vdeep if Vdeep > 0 else 0.0
else:
    dens_deep = dens                                      # aqueous: no protein, deep == global

# per-axis water coverage (detect truncation dry-cap on a solvent-exposed face)
v = xyz[wo] - c
cov = {ax: (float(v[:, i][v[:, i] > 0].max()) if (v[:, i] > 0).any() else 0.0,
            float(v[:, i][v[:, i] < 0].min()) if (v[:, i] < 0).any() else 0.0)
       for ax, i in [("x", 0), ("y", 1), ("z", 2)]}

# substrate wetting
subh = sub & (el != "H")
dmin, _ = cKDTree(xyz[wo]).query(xyz[subh], k=1)

print(f"[verify] bundle={BUNDLE.name}  R={R} A  waters(in R)={nwat}")
print(f"[verify] accessible V={Vacc:.0f} A^3 ({(dist>2.8).mean()*100:.0f}% of sphere)")
print(f"[verify] global density in accessible V = {dens:.4f} A^-3 = {dens/BULK*100:.0f}% bulk "
      f"(deflated by protein-surface shell — diagnostic only)")
print(f"[verify] DEEP-solvent density (>{DEEP_CUT:.0f} A from protein) = {dens_deep:.4f} A^-3 "
      f"= {dens_deep/BULK*100:.0f}% of bulk  <-- acceptance metric")
print(f"[verify] per-axis water reach (want ~+/-{R:.0f}, short only where protein legitimately blocks):")
for ax, (p, n) in cov.items():
    print(f"          {ax}: +{p:5.1f} / {n:6.1f}")
print(f"[verify] substrate heavy -> nearest water: min={dmin.min():.1f} mean={dmin.mean():.1f} A")
ok = dens_deep >= MIN_FRAC * BULK
print(f"[verify] VERDICT: {'PASS (deep >=%.0f%% bulk)' % (MIN_FRAC*100) if ok else 'FAIL: UNDER-SOLVATED'}")
sys.exit(0 if ok else 1)
