# run-pluginval.ps1: Windows counterpart of run-pluginval.sh. Validates a plugin with a pinned pluginval release.
# Usage: tools/run-pluginval.ps1 -Plugin <path to .vst3> [-Strictness 5] [-SkipGuiTests]
# The archive is checked against the pinned SHA-256 before it is unpacked.
param(
    [Parameter(Mandatory = $true)][string]$Plugin,
    [ValidateRange(1, 10)][int]$Strictness = 5,
    [switch]$SkipGuiTests
)
$ErrorActionPreference = 'Stop'
$Version = '1.0.4'
$Url = "https://github.com/Tracktion/pluginval/releases/download/v$Version/pluginval_Windows.zip"
$Sha256 = 'c08e61ce3b96db41636f8ec7e76f4c7e2c13ebdac7fa1b5a1f52b4f32ec715ab'

if (-not (Test-Path $Plugin)) { throw "no plugin at '$Plugin'" }
$pluginPath = (Resolve-Path $Plugin).Path
$work = Join-Path ([System.IO.Path]::GetTempPath()) ("pluginval-" + [guid]::NewGuid())
$unpack = Join-Path $work 'bin'
New-Item -ItemType Directory -Path $work, $unpack | Out-Null
$archive = Join-Path $work 'pluginval_Windows.zip'
Write-Host "run-pluginval: fetching pluginval $Version"
Invoke-WebRequest -Uri $Url -OutFile $archive -UseBasicParsing
$actual = (Get-FileHash -Algorithm SHA256 $archive).Hash.ToLowerInvariant()
if ($actual -ne $Sha256) { throw "SHA-256 mismatch: expected $Sha256, got $actual; nothing was unpacked" }
Expand-Archive -Path $archive -DestinationPath $unpack
$exe = Join-Path $unpack 'pluginval.exe'
$out = Join-Path $work 'logs'
New-Item -ItemType Directory -Path $out | Out-Null
$pvArgs = @('--validate', $pluginPath, '--strictness-level', "$Strictness", '--output-dir', $out)
if ($SkipGuiTests) { $pvArgs += '--skip-gui-tests' }
& $exe @args
$code = $LASTEXITCODE
Get-ChildItem $out -File | ForEach-Object { Write-Host "---- $($_.Name)"; Get-Content $_.FullName -Tail 40 }
exit $code
