# Windows runner only. Do not execute anything from an old release.
param([Parameter(Mandatory)][ValidateSet('History','Build','Package')][string]$Stage)
$ErrorActionPreference = 'Stop'
Set-Location "$PSScriptRoot/.."

function Write-Result([string]$line) {
    Write-Host $line
    if ($env:GITHUB_STEP_SUMMARY) { Add-Content $env:GITHUB_STEP_SUMMARY $line }
}

$status = Get-MpComputerStatus
if (!$status.AMServiceEnabled -or !$status.AntivirusEnabled) { throw 'Defender is unavailable' }
if ($status.AntivirusSignatureAge -ge 1) {
    Update-MpSignature
    $status = Get-MpComputerStatus
}
if (!$status.AntivirusSignatureVersion -or !$status.AntivirusSignatureLastUpdated -or
    $status.AntivirusSignatureLastUpdated -lt (Get-Date).AddDays(-3)) {
    throw 'Missing or stale Microsoft Defender definitions'
}
# Only enable additional scanning on an ephemeral GitHub-hosted runner.
if ($env:RUNNER_ENVIRONMENT -eq 'github-hosted' -and (Get-MpPreference).DisableArchiveScanning) {
    Set-MpPreference -DisableArchiveScanning $false
}
if ((Get-MpPreference).DisableArchiveScanning) { throw 'Archive scanning is disabled' }
Write-Result "### Defender $($status.AMEngineVersion) / $($status.AntivirusSignatureVersion) · $Stage"

$platform = Get-ChildItem "$env:ProgramData\Microsoft\Windows Defender\Platform" -Directory |
    Sort-Object LastWriteTime -Descending | Select-Object -First 1
$scanner = if ($platform) { Join-Path $platform.FullName 'MpCmdRun.exe' }
           else { "$env:ProgramFiles\Windows Defender\MpCmdRun.exe" }
if (!(Test-Path -LiteralPath $scanner -PathType Leaf)) { throw 'Missing MpCmdRun' }

function Invoke-MarsScan([string]$path) {
    $full = (Resolve-Path -LiteralPath $path).Path
    $files = if (Test-Path -LiteralPath $full -PathType Leaf) {
        @(Get-Item -LiteralPath $full)
    } else {
        @(Get-ChildItem -LiteralPath $full -Recurse -File -Force)
    }
    if (!$files.Count) { throw "No files at $path" }
    $before = @($files | Get-FileHash -Algorithm SHA256)
    if ($before.Count -ne $files.Count) { throw "Incomplete inventory at $path" }
    foreach ($item in $before) {
        # Microsoft documents 1 for a file covered by scanning, 0 for an exclusion.
        $check = & $scanner -CheckExclusion -Path $item.Path 2>&1
        if ($LASTEXITCODE -ne 1 -or "$check" -notmatch 'is not excluded') {
            throw "Cannot confirm Defender coverage for $($item.Path) ($check)"
        }
    }
    & $scanner -Scan -ScanType 3 -File $full
    $scanCode = $LASTEXITCODE
    # A successful exit alone is insufficient if Defender already remediated the file.
    $hits = @(Get-MpThreatDetection | Where-Object {
        ($_.Resources -join ' ') -match [regex]::Escape($full)
    })
    if ($hits.Count) {
        foreach ($hit in $hits) {
            $name = (Get-MpThreat -ThreatID $hit.ThreatID).ThreatName
            Write-Result "- DETECTED $path · $name ($($hit.ThreatID))"
        }
        throw "Defender detected a threat at $path"
    }
    if ($scanCode -ne 0) { throw "Defender exit $scanCode at $path" }
    foreach ($item in $before) {
        if ((Get-FileHash -LiteralPath $item.Path).Hash -ne $item.Hash) {
            throw "Changed during scan $($item.Path)"
        }
    }
    Write-Result "- OK $path ($($files.Count) files, coverage checked)"
}

if ($Stage -eq 'History') {
    $failed = 0
    foreach ($row in Import-Csv 'security/releases.tsv' -Delimiter ([char]9)) {
        $v = $row.version
        foreach ($path in "dist/Mars-Win64-v$v.zip","build/history/$v/Mars.exe","build/history/$v") {
            try { Invoke-MarsScan $path }
            catch { Write-Result "- FAILED $path · $_"; ++$failed }
        }
    }
    if ($failed) { throw "$failed historical checks failed" }
} elseif ($Stage -eq 'Build') {
    foreach ($file in 'Mars','relief','scale','ground','engine','performance','planet','climate','frames') {
        if (!(Test-Path "build/$file.exe" -PathType Leaf)) { throw "Missing $file.exe" }
    }
    Invoke-MarsScan 'build'
} else {
    Invoke-MarsScan 'build/Mars-Win64.zip'
    Invoke-MarsScan 'build/verified'
    Invoke-MarsScan 'build/Mars.bundle'
    $exe = (Get-FileHash 'build/verified/Mars.exe').Hash
    if ($exe -ne $env:MARS_BUILD_HASH) { throw 'Original Mars.exe changed' }
    Write-Result "- Mars.exe SHA-256 $exe"
    "MARS_ZIP_HASH=$((Get-FileHash 'build/Mars-Win64.zip').Hash)" >> $env:GITHUB_ENV
    "MARS_HISTORY_HASH=$((Get-FileHash 'build/Mars.bundle').Hash)" >> $env:GITHUB_ENV
}
