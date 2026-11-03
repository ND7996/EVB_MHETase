# Session-local setup for the AmberTools utilities bundled with UCSF Chimera 1.19.
# Dot-source this script in PowerShell; it changes only this PowerShell process.
$amberRoot = 'C:\Program Files\Chimera 1.19\bin\amber18'
$env:AMBERHOME = $amberRoot
$env:PATH = "$amberRoot\bin;$env:PATH"
Write-Host "AMBERHOME set for this PowerShell session: $env:AMBERHOME"
Write-Host "Available checks: Get-Command antechamber, parmchk2, respgen, sleap"
Write-Host "No QM, RESP, parameterization, or simulation is run by this setup script."
