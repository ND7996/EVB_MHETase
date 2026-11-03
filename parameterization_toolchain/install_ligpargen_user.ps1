param(
  [string]$Installer = (Join-Path $PSScriptRoot 'installers\LigParGen Setup 3.0.0.exe')
)
$ErrorActionPreference = 'Stop'
$expected = '6f8f7afaeedaf644de802a504dc908e81e7bc430b4b22e6175de3bdea34608dd'
if (-not (Test-Path -LiteralPath $Installer -PathType Leaf)) {
  throw "Installer not found: $Installer`nDownload LigParGen 3.0 for Windows from https://jorgensenresearch.com/ligpargen/download and save it here. The vendor page currently uses an interactive human-verification step."
}
$actual = (Get-FileHash -LiteralPath $Installer -Algorithm SHA256).Hash.ToLowerInvariant()
if ($actual -ne $expected) {
  throw "SHA-256 mismatch. Expected $expected; got $actual. Do not run this file; confirm the current hash on the official vendor page."
}
Write-Host 'Official LigParGen 3.0 Windows installer hash verified.'
Write-Host 'Starting the per-user installer. Follow its visible prompts to finish installation.'
$p = Start-Process -FilePath $Installer -Wait -PassThru
if ($p.ExitCode -ne 0) { throw "Installer returned exit code $($p.ExitCode)." }
Write-Host 'Installer exited successfully. Confirm LigParGen appears in the Start menu, then use its Help/About page to confirm version 3.0.'
