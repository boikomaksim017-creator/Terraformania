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
if ($env:GITHUB_ACTIONS -eq 'true' -and $env:RUNNER_ENVIRONMENT -eq 'github-hosted') {
    $pref = Get-MpPreference
    if ($pref.DisableArchiveScanning) { Set-MpPreference -DisableArchiveScanning $false }
    # Hosted images can exclude entire drives. Restore coverage on this disposable VM.
    if ($pref.ExclusionPath) { Remove-MpPreference -ExclusionPath $pref.ExclusionPath }
    if ($pref.ExclusionExtension) { Remove-MpPreference -ExclusionExtension $pref.ExclusionExtension }
}
if ((Get-MpPreference).DisableArchiveScanning) { throw 'Archive scanning is disabled' }
Write-Result "### Defender $($status.AMEngineVersion) / $($status.AntivirusSignatureVersion) · $Stage"

$scanner = Get-ChildItem "$env:ProgramData\Microsoft\Windows Defender\Platform\*\MpCmdRun.exe" -File -ErrorAction SilentlyContinue |
    Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
if (!$scanner) { $scanner = "$env:ProgramFiles\Windows Defender\MpCmdRun.exe" }
if (!(Test-Path -LiteralPath $scanner -PathType Leaf)) { throw 'Missing MpCmdRun' }
if ((Get-AuthenticodeSignature -LiteralPath $scanner).Status -ne 'Valid') {
    throw 'Invalid Defender executable signature'
}

function Invoke-MarsScan([string]$path, [switch]$Internet) {
    $full = (Resolve-Path -LiteralPath $path).Path
    $single = Test-Path -LiteralPath $full -PathType Leaf
    $files = @(if ($single) { Get-Item -LiteralPath $full }
               else { Get-ChildItem -LiteralPath $full -File -Force -Recurse })
    if (!$files.Count) { throw "No files at $path" }
    $label = if ($Internet) { "$path (Internet zone)" } else { $path }
    # The hosted runner's checkout can be excluded. Scan only byte-identical
    # copies in a new, checked directory. Verify coverage individually.
    $root = Join-Path $env:USERPROFILE ("MarsScan-" + [guid]::NewGuid())
    New-Item -ItemType Directory -Path $root | Out-Null
    $copies = @()
    try {
        foreach ($file in $files) {
            $name = if ($single) { $file.Name } else { [IO.Path]::GetRelativePath($full, $file.FullName) }
            $target = Join-Path $root $name
            [IO.Directory]::CreateDirectory((Split-Path $target)) | Out-Null
            $hash = (Get-FileHash -LiteralPath $file.FullName).Hash
            Copy-Item -LiteralPath $file.FullName -Destination $target
            if ($Internet) {
                # Additional positive provenance marker on a disposable ZIP copy only.
                $url = "https://github.com/$env:GITHUB_REPOSITORY/raw/$env:GITHUB_SHA/$path"
                Set-Content -LiteralPath $target -Stream Zone.Identifier -Encoding ascii -Value @(
                    '[ZoneTransfer]', 'ZoneId=3', "HostUrl=$url"
                )
                if ((Get-Content -LiteralPath $target -Stream Zone.Identifier) -notcontains 'ZoneId=3') {
                    throw 'Internet zone marker missing'
                }
            }
            if ((Get-FileHash -LiteralPath $target).Hash -ne $hash) { throw "Copy mismatch $name" }
            $copies += [pscustomobject]@{ Source=$file.FullName; Copy=$target; Hash=$hash }
            # Microsoft documents 1 for a file covered by scanning, 0 for an exclusion.
            # Defender applies runner policy asynchronously. Do not start a scan
            # while coverage is pending. A persistent exclusion still fails the job.
            $deadline = [DateTime]::UtcNow.AddSeconds(15)
            do {
                $check = & $scanner -CheckExclusion -Path $target 2>&1
                $coverageCode = $LASTEXITCODE
                if ($coverageCode -ne 0) { break }
                Start-Sleep -Milliseconds 500
            } while ([DateTime]::UtcNow -lt $deadline)
            if ($coverageCode -ne 1 -or "$check" -notmatch 'is not excluded') {
                throw "Cannot confirm Defender coverage for $name ($check)"
            }
        }
        $scanPath = if ($single) { $copies[0].Copy } else { $root }
        & $scanner -Scan -ScanType 3 -File $scanPath
        if ($LASTEXITCODE -ne 0) { throw "Defender exit $LASTEXITCODE at $label" }
        foreach ($item in $copies) {
            foreach ($checked in $item.Source,$item.Copy) {
                if ((Get-FileHash -LiteralPath $checked).Hash -ne $item.Hash) {
                    throw "Changed during scan $checked"
                }
            }
        }
    } finally {
        # Defender can remediate a threat even when the command returns zero.
        try {
            $hits = @(Get-MpThreatDetection | Where-Object {
                ($_.Resources -join ' ') -match [regex]::Escape($root)
            })
            if ($hits.Count) {
                foreach ($hit in $hits) {
                    $name = (Get-MpThreat -ThreatID $hit.ThreatID).ThreatName
                    Write-Result "- DETECTED $label · $name ($($hit.ThreatID))"
                }
                throw "Defender detected a threat at $label"
            }
        } finally {
            Remove-Item -LiteralPath $root -Recurse -Force
        }
    }
    Write-Result "- OK $label ($($files.Count) files, coverage checked)"
}

if ($Stage -eq 'History') {
    $failed = 0
    foreach ($row in Import-Csv 'security/releases.tsv' -Delimiter ([char]9)) {
        $v = $row.version
        foreach ($path in "dist/Mars-Win64-v$v.zip","build/history/$v/Mars.exe","build/history/$v") {
            try { Invoke-MarsScan $path }
            catch { Write-Result "- FAILED $path · $_"; ++$failed }
        }
        try { Invoke-MarsScan "dist/Mars-Win64-v$v.zip" -Internet }
        catch { Write-Result "- FAILED v$v Internet zone · $_"; ++$failed }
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
