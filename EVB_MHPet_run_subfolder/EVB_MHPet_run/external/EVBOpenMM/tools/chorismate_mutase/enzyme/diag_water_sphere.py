"""Diagnose the enzyme-droplet water sphere: is the 'missing chunk' just protein-occupied
volume (expected for a surface/pocket active site) or a real solvation hole? Loads the
inspection topology, reports water count + radial density, then renders 3 orthogonal slabs
showing water O (blue), protein (grey), substrate (red) with the 30 A sphere overlaid."""
import sys
from pathlib import Path
import numpy as np
import mdtraj as md

HERE = Path(__file__).resolve().parent
PDB = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "traj_inspect" / "topology.pdb"
import json
meta = json.loads((HERE / "bundle_enzyme_droplet_30A_noc" / "scaas_metadata.json").read_text())
R = float(meta["sphere_radius_angstrom"])
center = np.asarray(meta["sphere_center_nm"], float) * 10.0  # A

t = md.load(str(PDB))
xyz = t.xyz[0] * 10.0  # A
top = t.topology
names = np.array([a.residue.name for a in top.atoms])
elems = np.array([a.element.symbol for a in top.atoms])
is_wat = np.isin(names, ["HOH", "WAT", "TIP3", "SOL"])
is_sub = names == "SUB"
is_prot = ~is_wat & ~is_sub
wat_o = is_wat & (elems == "O")

d = np.linalg.norm(xyz - center, axis=1)
print(f"[wsphere] center={center.round(1)} A  R={R} A")
print(f"[wsphere] waters (O): {wat_o.sum()}   protein atoms: {is_prot.sum()}   substrate: {is_sub.sum()}")
print(f"[wsphere] water-O radial: min={d[wat_o].min():.1f} max={d[wat_o].max():.1f} "
      f"mean={d[wat_o].mean():.1f} A  (within R: {(d[wat_o]<=R).sum()}/{wat_o.sum()})")

# --- angular coverage: split the sphere into octants, count water vs protein in each ---
# to reveal WHERE the missing chunk is and what fills it
v = xyz - center
oct_id = (v[:, 0] > 0).astype(int) * 4 + (v[:, 1] > 0).astype(int) * 2 + (v[:, 2] > 0).astype(int)
print("[wsphere] octant  water_O  protein  (within R):")
for o in range(8):
    sel = (oct_id == o) & (d <= R)
    sx = "+x" if o & 4 else "-x"; sy = "+y" if o & 2 else "-y"; sz = "+z" if o & 1 else "-z"
    print(f"   {sx}{sy}{sz}:  wat={ (sel & wat_o).sum():4d}   prot={ (sel & is_prot).sum():5d}")

# --- radial shell density of water (should plateau then drop at R if well solvated) ---
edges = np.linspace(0, R + 4, 18)
vol = (4/3) * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
hist, _ = np.histogram(d[wat_o], bins=edges)
dens = hist / vol
print("[wsphere] radial water-O number density (A^-3), shell -> density:")
for i in range(len(hist)):
    bar = "#" * int(dens[i] / max(dens.max(), 1e-9) * 40)
    print(f"   {edges[i]:4.1f}-{edges[i+1]:4.1f} A : {dens[i]:.4f} {bar}")

# --- figure: 3 orthogonal thin slabs through the center ---
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
planes = [(0, 1, "x", "y", 2), (0, 2, "x", "z", 1), (1, 2, "y", "z", 0)]
fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
SLAB = 6.0  # A half-thickness slab through center
for ax, (i, j, li, lj, k) in zip(axes, planes):
    slab = np.abs(v[:, k]) < SLAB
    for sel, col, s, a, z in [(is_prot & slab, "0.6", 4, 0.35, 1),
                              (wat_o & slab, "#3b7dd8", 10, 0.8, 2),
                              (is_sub & slab, "#C1121F", 45, 1.0, 3)]:
        ax.scatter(v[sel, i], v[sel, j], s=s, c=col, alpha=a, zorder=z, edgecolors="none")
    circ = plt.Circle((0, 0), R, fill=False, color="k", ls="--", lw=1.2)
    ax.add_patch(circ)
    ax.set_xlim(-R - 5, R + 5); ax.set_ylim(-R - 5, R + 5); ax.set_aspect("equal")
    ax.set_xlabel(f"{li} - center (A)"); ax.set_ylabel(f"{lj} - center (A)")
    ax.set_title(f"{li}{lj} slab (|{['x','y','z'][k]}|<{SLAB:.0f} A)")
axes[0].scatter([], [], c="#3b7dd8", s=20, label="water O")
axes[0].scatter([], [], c="0.6", s=20, label="protein")
axes[0].scatter([], [], c="#C1121F", s=40, label="substrate")
axes[0].legend(loc="upper left", fontsize=9)
fig.suptitle(f"BsCM enzyme SCAAS droplet — water vs protein occupancy (R={R} A sphere)", fontsize=12)
fig.tight_layout()
out = HERE / "traj_inspect" / "water_sphere_slabs.png"
fig.savefig(out, dpi=140)
print(f"[wsphere] figure -> {out}")
