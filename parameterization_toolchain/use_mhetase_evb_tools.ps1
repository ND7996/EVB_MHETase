$ErrorActionPreference = 'Stop'
$toolRoot = 'D:\MHETase\parameterization_toolchain\.local_tools'
$env:MAMBA_ROOT_PREFIX = Join-Path $toolRoot 'mamba-root'
$evbSource = 'D:\EVBOpenMM\src'
if ($env:PYTHONPATH) {
    $env:PYTHONPATH = "$evbSource;$env:PYTHONPATH"
} else {
    $env:PYTHONPATH = $evbSource
}
$micromamba = Join-Path $toolRoot 'micromamba.exe'
$envPrefix = Join-Path $toolRoot 'envs\mhetase-evb-tools'
if (-not (Test-Path -LiteralPath $micromamba)) { throw "Micromamba is missing: $micromamba" }
if (-not (Test-Path -LiteralPath (Join-Path $envPrefix 'python.exe'))) { throw "The prepared environment is missing: $envPrefix" }
$hook = (& $micromamba shell hook --shell powershell | Out-String)
Invoke-Expression $hook
micromamba activate $envPrefix
Set-Location 'D:\MHETase'
Write-Host 'MHETase tool environment active. EVBOpenMM is available from D:\EVBOpenMM\src.'
Write-Host 'Version checks: python --version; psi4 --version; python -c "import openmm, rdkit, scipy"'


