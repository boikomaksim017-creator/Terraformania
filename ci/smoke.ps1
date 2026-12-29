# Exercise the packaged UI in an isolated profile, including a real restart.
$ErrorActionPreference = 'Stop'
$exe = (Resolve-Path "$PSScriptRoot/../build/verified/Mars.exe").Path
$profileRoot = Join-Path ([IO.Path]::GetTempPath()) ("mars-" + [guid]::NewGuid())
$manual = "$profileRoot/Terraformania/world.mars"
$auto = "$profileRoot/Terraformania/auto.mars"
Add-Type @'
using System;
using System.Runtime.InteropServices;
public static class MarsWindow {
    [DllImport("user32.dll", EntryPoint="PostMessageW")]
    public static extern bool Post(IntPtr window, uint message, UIntPtr key, IntPtr data);
}
'@
function Send-MarsKey([int]$code) {
    foreach ($message in 0x100,0x101) {
        if (-not [MarsWindow]::Post($app.MainWindowHandle,$message,[UIntPtr]$code,[IntPtr]::Zero)) {
            throw "Could not send key $code"
        }
    }
}
function Wait-MarsTitle([string]$match) {
    $clock = [Diagnostics.Stopwatch]::StartNew()
    do {
        Start-Sleep -Milliseconds 100
        $app.Refresh()
        if ($app.HasExited) { throw "Premature exit $($app.ExitCode)" }
        if ($clock.Elapsed.TotalSeconds -gt 20) { throw "Expected $match, got $($app.MainWindowTitle)" }
    } until ($app.MainWindowHandle -ne [IntPtr]::Zero -and $app.Responding -and $app.MainWindowTitle.Contains($match))
    Write-Host "Responsive: $($app.MainWindowTitle)"
}
$prior = $env:LOCALAPPDATA
try {
    $env:LOCALAPPDATA = $profileRoot
    foreach ($mode in 'default','--warp','--cpu') {
        $params = @{FilePath=$exe; WorkingDirectory=(Split-Path $exe); WindowStyle='Normal'; PassThru=$true}
        if ($mode -ne 'default') { $params.ArgumentList = $mode }
        $app = Start-Process @params
        try {
            Wait-MarsTitle 'v0.5.0'
            if (-not $app.WaitForInputIdle(10000)) { throw 'Input loop did not become idle' }
            if ($mode -ne 'default') { Wait-MarsTitle 'Пауза' }
            Send-MarsKey 0x72 # F3
            Wait-MarsTitle 'FPS'
            if ($mode -eq '--warp') { Wait-MarsTitle 'D3D11 WARP' }
            if ($mode -eq '--cpu')  { Wait-MarsTitle 'CPU' }
            if ($mode -eq 'default') {
                Send-MarsKey 0x20 # Space
                Wait-MarsTitle 'Пауза'
                Send-MarsKey 0x4D # M
                Send-MarsKey 0x74 # F5
                Wait-MarsTitle 'Сохранено'
                $expected = (Get-FileHash $manual).Hash
            }
            Send-MarsKey 0x4D
            Send-MarsKey 0x78 # F9
            Wait-MarsTitle 'Загружено'
            if (-not $app.CloseMainWindow()) { throw 'Window rejected WM_CLOSE' }
            if (-not $app.WaitForExit(10000)) { throw 'Shutdown timed out' }
            if ($app.ExitCode -ne 0) { throw "Exit code $($app.ExitCode)" }
            if ($expected -ne (Get-FileHash $auto).Hash) { throw 'Restored state differs from manual save' }
            Write-Host "Mars.exe $mode closed with code 0, save matched"
        } finally {
            if (-not $app.HasExited) { $app.Kill() }
            $app.Dispose()
        }
    }
} finally {
    $env:LOCALAPPDATA = $prior
    if (Test-Path $profileRoot) { Remove-Item -Recurse -Force -LiteralPath $profileRoot }
}
