# Test the executable that was extracted from the downloadable ZIP.
$ErrorActionPreference = 'Stop'
$exe = (Resolve-Path "$PSScriptRoot/../build/verified/Mars.exe").Path
$app = Start-Process -FilePath $exe -WorkingDirectory (Split-Path $exe) -WindowStyle Normal -PassThru
try {
    $clock = [Diagnostics.Stopwatch]::StartNew()
    do {
        Start-Sleep -Milliseconds 200
        $app.Refresh()
        if ($app.HasExited) { throw "Mars.exe exited during startup with code $($app.ExitCode)" }
        if ($clock.Elapsed.TotalSeconds -gt 30) { throw 'No responsive Mars window within 30 seconds' }
    } until ($app.MainWindowHandle -ne [IntPtr]::Zero -and $app.Responding)
    if (-not $app.WaitForInputIdle(10000)) { throw 'Window message loop did not become idle' }
    Write-Host "Responsive window '$($app.MainWindowTitle)' after $($clock.ElapsedMilliseconds) ms"
    if (-not $app.CloseMainWindow()) { throw 'The window rejected WM_CLOSE' }
    if (-not $app.WaitForExit(10000)) { throw 'Mars.exe did not close in 10 seconds' }
    if ($app.ExitCode -ne 0) { throw "Unexpected exit code $($app.ExitCode)" }
    Write-Host 'Mars.exe closed cleanly with exit code 0'
} finally {
    if (-not $app.HasExited) { $app.Kill() }
    $app.Dispose()
}
