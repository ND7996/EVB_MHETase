"""Energy and gradient of the QM region in the frozen MM field: DFT (PySCF, density fitting) with Gaussian-blurred MM point charges + QM-MM Lennard-Jones
(force-field parameters of the state, Lorentz-Berthelot, link atoms excluded)."""
import numpy as np
from pyscf import gto, dft, qmmm
from pyscf.data.nist import BOHR

LJ_CUT = 12.0  # Angstrom, QM-MM Lennard-Jones cutoff


def lj(qm_xyz, d, nlink):
    """E (kcal/mol) and gradient on the QM atoms (kcal/mol/A) for QM-MM LJ. Link atoms (last nlink) excluded."""
    n = len(qm_xyz) - nlink
    x = qm_xyz[:n]; E = 0.0; g = np.zeros_like(qm_xyz)
    for i in range(n):
        r_vec = x[i] - d['mm_xyz']; r = np.linalg.norm(r_vec, axis=1); m = r < LJ_CUT
        s = 0.5 * (d['qm_sigma'][i] + d['mm_sigma'][m]); e = np.sqrt(d['qm_eps'][i] * d['mm_eps'][m])
        ok = (e > 0) & (s > 0)
        rr = r[m][ok]; s6 = (s[ok] / rr) ** 6; ee = e[ok]
        E += np.sum(4 * ee * (s6 ** 2 - s6))
        dE_dr = 4 * ee * (-12 * s6 ** 2 + 6 * s6) / rr
        g[i] += ((dE_dr[:, None]) * (r_vec[m][ok] / rr[:, None])).sum(0)
    return E, g


class Engine:
    def __init__(self, d, xc='b3lyp', basis='6-31g*', charge=-2, radius=0.5, grid_level=2, conv_tol=1e-7):
        self.d, self.xc, self.basis, self.charge, self.radius, self.grid_level, self.conv_tol = d, xc, basis, charge, radius, grid_level, conv_tol
        self.dm = None; self.ncalls = 0

    def energy_grad(self, xyz_ang):
        """xyz_ang: (natoms,3) Angstrom for the QM atoms + links. Returns E (Hartree) and gradient (Hartree/Bohr)."""
        d = self.d
        mol = gto.M(atom=[(e, tuple(c)) for e, c in zip(d['elems'], xyz_ang)], basis=self.basis, charge=self.charge, spin=0, unit='Angstrom', verbose=0)
        mf = dft.RKS(mol).density_fit(auxbasis='def2-universal-jkfit'); mf.xc = self.xc; mf.grids.level = self.grid_level; mf.conv_tol = self.conv_tol; mf.max_cycle = 80
        mf = qmmm.mm_charge(mf, d['mm_xyz'], d['mm_q'], radii=np.full(len(d['mm_q']), self.radius), unit='Angstrom')
        mf.kernel(dm0=self.dm if (self.dm is not None and self.dm.shape[0] == mol.nao) else None)
        if not mf.converged: mf = mf.newton(); mf.kernel()
        self.dm = mf.make_rdm1(); self.ncalls += 1
        g = mf.nuc_grad_method().kernel()
        e_lj, g_lj = lj(np.asarray(xyz_ang), d, len(d['links']))
        kcal = 627.5094740631
        return mf.e_tot + e_lj / kcal, g + g_lj / kcal * BOHR, {'E_dft_embedded_Eh': float(mf.e_tot), 'E_lj_kcal': float(e_lj)}
