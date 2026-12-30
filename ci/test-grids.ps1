# Exercise only the five executables, from a different working directory.
param([string]$Source='build/verified')
$ErrorActionPreference = 'Stop'
$Source = (Resolve-Path -LiteralPath $Source).Path
$build = (Resolve-Path -LiteralPath "$PSScriptRoot/../build").Path
$scratch = Join-Path $build ("grid-test-" + [guid]::NewGuid())
$bin = Join-Path $scratch 'Проверка Mars-Win64 (4)'
$sizes = '120x60','240x120','480x240','960x480'

function Invoke-GridBenchmark([string]$name, [string]$option, [switch]$ExpectFailure) {
    $prior = @((Get-ChildItem -LiteralPath $bin -File -Filter "$name-*.txt").FullName)
    $process = Start-Process -FilePath "$bin/$name.exe" -ArgumentList $option -WorkingDirectory $scratch `
        -NoNewWindow -Wait -PassThru
    if ($ExpectFailure.IsPresent -ne ($process.ExitCode -ne 0)) {
        throw "$name $option returned unexpected exit code $($process.ExitCode)"
    }
    $new = @(Get-ChildItem -LiteralPath $bin -File -Filter "$name-*.txt" |
        Where-Object { $_.FullName -notin $prior })
    if ($new.Count -ne 1) { throw "$name must create exactly one new report next to the executable" }
    return $new[0].FullName
}

function Test-GridReport([string]$path, [string[]]$expected, [int]$total) {
    $utf8 = [Text.UTF8Encoding]::new($false, $true)
    $text = $utf8.GetString([IO.File]::ReadAllBytes($path)).TrimStart([char]0xfeff)
    if ($text -cmatch 'GPU step_ms|GPU_ms=|CUDA step_ms|CUDA_ms=') { throw "WARP reported as hardware in $path" }
    $number = '[0-9]+(?:\.[0-9]+)?'
    foreach ($mode in 'CPU','WARP') {
        $rows = [regex]::Matches($text, "$mode step_ms n=20 median=($number) p95=($number)\b")
        if ($rows.Count -ne $expected.Count) { throw "Missing or duplicate $mode timings in $path" }
        foreach ($row in $rows) {
            $median = [double]$row.Groups[1].Value
            if ($median -le 0 -or [double]$row.Groups[2].Value -lt $median) { throw "Invalid timing $row" }
        }
    }
    foreach ($size in $expected) {
        $width, $height = $size -split 'x'
        $cells = [int]$width * [int]$height
        if ($text -cnotmatch "grid=$size columns=$cells\b") { throw "Missing grid $size in $path" }
        if ($text -cnotmatch "RESULT $size CPU_ms=$number WARP_ms=$number ratio=$number\b") {
            throw "Missing comparison for $size in $path"
        }
    }
    if ($text -cnotmatch "completed=$($expected.Count)/$total\s*$") {
        throw "Unexpected completion count in $path"
    }
}

try {
    [IO.Directory]::CreateDirectory($bin) | Out-Null
    foreach ($id in @('Benchmark') + $sizes) {
        Copy-Item -LiteralPath "$Source/Mars-$id.exe" -Destination $bin
    }
    $all = Invoke-GridBenchmark 'Mars-Benchmark' '--column-warp'
    Test-GridReport $all $sizes 4
    $hash = (Get-FileHash -LiteralPath $all).Hash
    $single = Invoke-GridBenchmark 'Mars-120x60' '--report-warp'
    Test-GridReport $single '120x60' 1

    # Keep one working grid. The launcher must preserve it and signal the missing three.
    foreach ($size in $sizes[1..3]) {
        Rename-Item -LiteralPath "$bin/Mars-$size.exe" -NewName "Mars-$size.disabled"
    }
    $partial = Invoke-GridBenchmark 'Mars-Benchmark' '--column-warp' -ExpectFailure
    Test-GridReport $partial '120x60' 4
    # The default hardware path must keep CPU results even on a software-only runner.
    $actual = Invoke-GridBenchmark 'Mars-Benchmark' '--column-gpu' -ExpectFailure
    $hardware = Get-Content -LiteralPath $actual -Raw -Encoding utf8
    if ($hardware -cnotmatch 'CPU step_ms n=20' -or $hardware -cmatch 'WARP step_ms') {
        throw 'Missing CPU result or implicit WARP fallback'
    }
    if ($hardware -cmatch 'CUDA unavailable') {
        if ($hardware -cmatch 'CUDA step_ms|CUDA_ms=|operation=PTX') {
            throw 'False CUDA timing or missing embedded PTX'
        }
    } elseif ($hardware -cnotmatch 'RESULT 120x60 CPU_ms=[0-9.]+ CUDA_ms=') {
        throw 'Missing CUDA result or failure diagnostics'
    }
    if ($hardware -match 'Microsoft Basic Render Driver|GPU unavailable') {
        if ($hardware -cnotmatch 'GPU unavailable' -or ($hardware -cnotmatch 'Код 3\b' -and $hardware -cmatch 'CUDA unavailable') -or
            $hardware -cmatch 'GPU step_ms|GPU_ms=') { throw 'Software adapter timed as physical GPU' }
    } elseif ($hardware -cnotmatch 'RESULT 120x60 CPU_ms=[0-9.]+ GPU_ms=') {
        throw 'Missing hardware timing'
    }
    if ((Get-FileHash -LiteralPath $all).Hash -ne $hash) { throw 'Original benchmark report overwritten' }
    Copy-Item -LiteralPath $all -Destination "$build/Mars-WARP.txt"
} finally {
    if (Test-Path -LiteralPath $scratch) { Remove-Item -LiteralPath $scratch -Recurse -Force }
}
