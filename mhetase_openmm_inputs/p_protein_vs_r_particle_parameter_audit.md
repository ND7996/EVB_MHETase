# Product protein per-particle parameter comparison

The product candidate’s 561-residue protein (8,074 atoms) was parameterized in a protein-only Amber19 ff19SB OpenMM System, then compared atom by atom with the mapped paper-derived R OpenMM System using the full audited R/P atom map.

At a 1e-6 tolerance for charge, sigma, and epsilon (sigma is ignored when both epsilons are zero), 8,067 of 8,074 particles match in mass and nonbonded particle parameters. The seven meaningful differences are confined to product SER183: CA, HA, CB, HB2, HB3, OG, and HG. These map to the acylated R SMT183 atoms (for five atoms and O1→OG) or to water H2 for HG. The differences are expected consequences of restoring standard Ser and transferring the proton; they need to be parameterized consistently with the P product TPA and EVB states.

This result supports reuse of the mapped protein particle parameters outside the changed Ser/proton region. It is not a full parameter audit: no bond, angle, torsion, CMAP, exception, constraint, or exclusion comparison has been completed by this check, and solvent/ion particles are absent from the P protein-only System. See `p_protein_vs_r_particle_parameter_audit.json` for all values, mappings, tolerances, and limitations. The result does not establish a complete product System.
