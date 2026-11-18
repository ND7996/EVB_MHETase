# SCAAS Validation Release Note

## Scope

This note records the current validation status of the EVBOpenMM SCAAS
implementation after the staged solvent-behavior campaign in
`/home/martin/Projects/EVBOpenMM/scaas/validation`.

It is a release-style summary, not a tuning document.

## Accepted Working Points

### Pure solvent

- `R = 25 A`
- `polarisation = on`
- `charge_correction = off`
- `polarisation_force_kcal_mol_rad2 = 5`
- `radial_force_kcal_mol_a2 = 60`
- `timestep_fs = 1.0`

Status:

- accepted
- locked regression status: pass

### Neutral solute

- centered `R = 30 A`
- `polarisation = on`
- `charge_correction = off`
- weak solute-centering restraint on the SCAAS side

Status:

- accepted pragmatically
- locked regression status: pass

### Charged single ion

- centered `R = 30 A`
- `polarisation = on`
- `charge_correction = on`
- ion-only center restraint `10 kcal mol^-1 A^-2`

Status:

- accepted pragmatically
- locked regression status: soft fail

Soft-fail reason:

- only `temperature_delta_k_abs_max` misses in Stage 16
- measured `+3.37 K`
- frozen threshold `<= 3.0 K`
- all other charged structural, centering, coordination, and restraint-energy
  checks pass

## Not Accepted

### Charged ion pair

The `CH3Cl/Cl-` ion-pair probe is not an accepted sign-off configuration for
the current validation campaign.

Reason:

- local charged hydration looked reasonable
- but the ion pair sampled the sphere boundary, so the broad annulus comparison
  was not clean

## Locked Regression Protocol

The default rerun protocol is Stage `16_regression_validation_suite`:

- campaign:
  - `/home/martin/Projects/EVBOpenMM/scaas/validation/campaigns/16_regression_validation_suite`
- notebook:
  - `/home/martin/Projects/EVBOpenMM/scaas/validation/scaas_validation_regression.ipynb`
- saved report:
  - `analysis/regression_report.json`

Repo-side checker:

- `tools/scaas/validation/check_regression_report.py`

Usage:

```bash
python tools/scaas/validation/check_regression_report.py \
  /home/martin/Projects/EVBOpenMM/scaas/validation/campaigns/16_regression_validation_suite/analysis/regression_report.json
```

Default behavior:

- returns success for `passed` and accepted `soft_failed` reports

Strict behavior:

```bash
python tools/scaas/validation/check_regression_report.py --strict \
  /home/martin/Projects/EVBOpenMM/scaas/validation/campaigns/16_regression_validation_suite/analysis/regression_report.json
```

- returns success only for `passed`
