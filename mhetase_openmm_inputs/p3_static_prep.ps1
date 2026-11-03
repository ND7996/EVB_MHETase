$ErrorActionPreference = 'Stop'

# Static preparation only. This script builds/rechecks the P3 coordinate and
# audit-only reactant System artifacts. It does not create an OpenMM Context,
# evaluate energies, minimize, or run MD/FEP.
$root = 'D:\MHETase'
$package = Join-Path $root 'mhetase_openmm_inputs'
$evbSrc = 'D:\EVBOpenMM\src'
$toolSetup = Join-Path $root 'parameterization_toolchain\use_mhetase_evb_tools.ps1'
if (-not (Test-Path -LiteralPath $toolSetup)) { throw "Toolchain setup script not found: $toolSetup" }
if (-not (Test-Path -LiteralPath (Join-Path $evbSrc 'evbopenmm\__init__.py'))) { throw "EVBOpenMM checkout not found: $evbSrc" }
. $toolSetup
$python = (Get-Command python -ErrorAction Stop).Source
$env:EVBOPENMM_SRC = $evbSrc

& $python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__); print('EVBOpenMM source', evbopenmm.__file__)"
if ($LASTEXITCODE -ne 0) { throw 'OpenMM/EVBOpenMM source import failed.' }

# Regenerate the mapped product coordinate candidate from P3 coordinates.
& $python (Join-Path $root 'build_p3_product_endpoint_geometry.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 product coordinate build failed.' }

# Verify source P3 atom identities/order and the filtered reactant endpoint.
& $python (Join-Path $package 'audit_p3_source_endpoint_alignment.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 source/reactant identity audit failed.' }

# Compare the deposited reactant-like and partially transformed snapshots.
& $python (Join-Path $package 'audit_p3_path_geometry.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 path-snapshot geometry audit failed.' }

# Generate the bijective R -> P3 relay snapshot -> P atom-reference map.
& $python (Join-Path $package 'build_audit_p3_relay_map.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 relay atom-map audit failed.' }

# Rebuild and statically audit the explicitly non-production R candidate.
$rCandidate = Join-Path $package 'p3_unhydrated_R_candidate'
& $python (Join-Path $rCandidate 'build_mhetase_P3_unhydrated_R_audit.py')
if ($LASTEXITCODE -ne 0) { throw 'Audit-only R System serialization failed.' }
& $python (Join-Path $rCandidate 'audit_p3_unhydrated_R_candidate.py')
if ($LASTEXITCODE -ne 0) { throw 'Audit-only R System internal audit failed.' }

# Prepare common solvent coordinates only; no production solvent parameters/System
# are assigned here. R and P use the exact same mapped water block and box.
& $python (Join-Path $package 'prepare_p3_shared_solvent_coordinates.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 shared-solvent coordinate preparation failed.' }
& $python (Join-Path $package 'audit_p3_shared_solvent_coordinates.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 shared-solvent mapping/box/clash audit failed.' }
& $python (Join-Path $package 'extend_p3_dry_system_with_shared_tip3p.py') `
  --dry-system (Join-Path $rCandidate 'mhetase_P3_unhydrated_R_audit_system.xml') `
  --dry-pdb (Join-Path $root 'mhetase_P3_reactant_endpoint.pdb') `
  --solvated-pdb (Join-Path $root 'P3_outputs\solvation_candidate\mhetase_P3_R_solvated_coordinates_candidate.pdb') `
  --output-system (Join-Path $root 'P3_outputs\solvation_candidate\mhetase_P3_R_shared_solvent_AUDIT_ONLY_system.xml') `
  --report (Join-Path $root 'P3_outputs\solvation_candidate\mhetase_P3_R_shared_solvent_AUDIT_ONLY_report.json')
if ($LASTEXITCODE -ne 0) { throw 'P3 audit-only R shared-water System extension failed.' }

# Audit the deposited transient His-mediated proton identity across R/I/P.
& $python (Join-Path $package 'audit_p3_histidine_relay_microstate.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 His528 relay microstate audit failed.' }

# Refresh the static parameter handoff records from the checked-out FFLD parser.
& $python (Join-Path $package 'extract_p3_ser_parameter_audit.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 Ser parameter extraction audit failed.' }
& $python (Join-Path $package 'build_p3_parameter_transfer_ledger.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 R/P parameter transfer ledger failed.' }
& $python (Join-Path $package 'build_p3_reactive_region_ffld_terms.py')
if ($LASTEXITCODE -ne 0) { throw 'P3 reactive-region FFLD term inventory failed.' }

Write-Host ''
Write-Host 'P3 static input preparation/audits finished. The R System remains audit-only and is not approved for EVB.'
Write-Host 'Production endpoint Systems, product force-field parameters, method-matched reaction references, and reviewed EVB fit remain required.'
Write-Host 'No Context, energy evaluation, minimization, MD, or FEP was run.'

