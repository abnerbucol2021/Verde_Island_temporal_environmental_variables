param(
    [ValidateSet('all','historical','bathymetry','atlas')]
    [string]$Stage = 'all',
    [string]$Source = 'D:\temporal_environmental_data',
    [string]$AtlasVector = ''
)
$ErrorActionPreference = 'Stop'
if (!(Test-Path -LiteralPath (Join-Path $Source '01_raw'))) { throw "Missing original data folder: $Source\01_raw" }
$Script = Join-Path $PSScriptRoot 'scripts\run_verde.py'
$Arguments = @($Script, '--source', $Source, '--out', $PSScriptRoot, '--stage', $Stage)
if ($AtlasVector) { $Arguments += @('--atlas-vector',$AtlasVector) }
& python @Arguments
if ($LASTEXITCODE -ne 0) { throw "One or more stages failed. Check 07_logs\run_status_$Stage.json and the messages above." }
Write-Host "Finished. Outputs are in $PSScriptRoot"
