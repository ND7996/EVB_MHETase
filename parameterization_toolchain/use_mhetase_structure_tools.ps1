$envPath = 'D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-structure-tools'
if (-not (Test-Path -LiteralPath (Join-Path $envPath 'python.exe'))) {
    throw "Environment not found: $envPath"
}
$env:PATH = "$envPath;$envPath\Library\bin;$env:PATH"
$env:CONDA_PREFIX = $envPath
$env:CONDA_DEFAULT_ENV = 'mhetase-structure-tools'
Set-Location 'D:\MHETase'
Write-Host 'Activated project-local mhetase-structure-tools (Open Babel 3.2.1, ParmEd 4.3.1).'
