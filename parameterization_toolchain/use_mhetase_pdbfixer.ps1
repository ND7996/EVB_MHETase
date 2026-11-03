$ErrorActionPreference = "Stop"
$envDir = Join-Path $PSScriptRoot ".local_tools\envs\mhetase-pdbfixer-clean"
if (-not (Test-Path -LiteralPath (Join-Path $envDir "python.exe"))) {
    throw "PDBFixer environment is missing: $envDir"
}
$env:PATH = "$envDir;$envDir\Scripts;$envDir\Library\bin;$envDir\Library\usr\bin;$env:PATH"
$env:CONDA_PREFIX = $envDir
$env:CONDA_DEFAULT_ENV = "mhetase-pdbfixer"
Write-Host "Activated isolated PDBFixer environment: $envDir"
Write-Host "Run the import check with the command recorded in FREE_TOOL_INSTALLATION_STATUS.md."
