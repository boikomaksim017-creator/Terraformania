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
    [StructLayout(LayoutKind.Sequential)]
    struct Bounds { public int Left, Top, Right, Bottom; }
    [DllImport("user32.dll")]
    static extern bool GetClientRect(IntPtr window, out Bounds rect);
    public static bool Probe(IntPtr window) {
        Bounds r;
        if(!GetClientRect(window, out r)) return false;
        IntPtr xy = new IntPtr((r.Right / 2) | ((r.Bottom / 2) << 16));
        return Post(window,0x200,UIntPtr.Zero,xy) && Post(window,0x204,new UIntPtr(2),xy)
            && Post(window,0x205,UIntPtr.Zero,xy);
    }
    public static bool SelectCenter(IntPtr window) {
        Bounds r;
        if(!GetClientRect(window, out r)) return false;
        IntPtr xy = new IntPtr((r.Right / 2) | ((r.Bottom / 2) << 16));
        return Post(window,0x201,new UIntPtr(1),xy) && Post(window,0x202,UIntPtr.Zero,xy);
    }
}
'@
function Send-MarsKey([int]$code) {
    foreach ($message in 0x100,0x101) {
        if (-not [MarsWindow]::Post($app.MainWindowHandle,$message,[UIntPtr]$code,[IntPtr]::Zero)) {
            throw "Could not send key $code"
        }
    }
}
function Wait-MarsTitle([string]$match, [int]$seconds = 20, [switch]$regex) {
    $clock = [Diagnostics.Stopwatch]::StartNew()
    do {
        Start-Sleep -Milliseconds 100
        $app.Refresh()
        if ($app.HasExited) { throw "Premature exit $($app.ExitCode)" }
        if ($clock.Elapsed.TotalSeconds -gt $seconds) { throw "Expected $match, got $($app.MainWindowTitle)" }
        $found = if ($regex) { $app.MainWindowTitle -match $match } else { $app.MainWindowTitle.Contains($match) }
    } until ($app.MainWindowHandle -ne [IntPtr]::Zero -and $app.Responding -and $found)
    Write-Host "Responsive: $($app.MainWindowTitle)"
}
$prior = $env:LOCALAPPDATA
try {
    $env:LOCALAPPDATA = $profileRoot
    foreach ($mode in 'default','--warp','--cpu','--cpu --column-warp') {
        $params = @{FilePath=$exe; WorkingDirectory=(Split-Path $exe); WindowStyle='Normal'; PassThru=$true}
        if ($mode -ne 'default') { $params.ArgumentList = $mode }
        $app = Start-Process @params
        try {
            Wait-MarsTitle 'v0.22.0'
            if (-not $app.WaitForInputIdle(10000)) { throw 'Input loop did not become idle' }
            if ($mode -ne 'default') { Wait-MarsTitle 'Пауза' }
            Send-MarsKey 0x72 # F3
            Wait-MarsTitle 'FPS'
            Wait-MarsTitle 'колонки .+ветер .+утечка .+лёд .+учёт' -regex
            if ($mode -eq '--warp') { Wait-MarsTitle 'D3D11 WARP' }
            if ($mode -like '--cpu*') { Wait-MarsTitle '|  CPU  ' }
            if ($mode -eq '--cpu --column-warp') {
                Wait-MarsTitle 'Физика WARP'
                Send-MarsKey 0x54 # a quarter sol on the restored paused world
                Wait-MarsTitle 'Физика WARP [1-9][0-9]*/7200' -regex
                Send-MarsKey 0x78 # restore before comparing the save below
                Wait-MarsTitle 'Загружено'
                Wait-MarsTitle 'Физика WARP 0/0'
            } else { Wait-MarsTitle 'Физика CPU' }
            Send-MarsKey 0x30 # planet statistics
            Wait-MarsTitle 'Статистика 1 · 1 · 1'
            Send-MarsKey 0x22
            Wait-MarsTitle 'Статистика 2 · 1 · 1'
            Send-MarsKey 0x38
            Wait-MarsTitle 'Статистика 2 · 2 · 1'
            Send-MarsKey 0x39
            Wait-MarsTitle 'Статистика 2 · 2 · 2'
            Send-MarsKey 0x37
            Wait-MarsTitle 'Статистика 2 · 1 · 2'
            foreach ($tab in 3,4,5,1) {
                Send-MarsKey 0x22
                Wait-MarsTitle "Статистика $tab · 1 · 2"
            }
            Send-MarsKey 0x30
            Send-MarsKey 0x43 # C
            Wait-MarsTitle 'Пещера №1 '
            Wait-MarsTitle 'иней'
            Send-MarsKey 0x35
            Wait-MarsTitle 'Разрез · Облака · τ'
            Send-MarsKey 0x36
            Wait-MarsTitle 'Разрез · Рад. баланс'
            Send-MarsKey 0x73 # F4 stays in section
            Wait-MarsTitle 'Разрез · Температура'
            if (-not [MarsWindow]::Probe($app.MainWindowHandle)) { throw 'Probe failed' }
            Wait-MarsTitle 'Точка закреплена'
            Send-MarsKey 0x51 # Q
            Wait-MarsTitle 'Температура · авто'
            foreach ($code in 0x5A,0x48,0x46,0x4E) { Send-MarsKey $code }
            Wait-MarsTitle 'Разрез · Высота MOLA'
            foreach ($code in 0x4E,0x4E,0x4E) { Send-MarsKey $code }
            Wait-MarsTitle 'Разрез · Жидкая вода'
            Send-MarsKey 0x7B
            Wait-MarsTitle 'Курсор скрыт'
            Send-MarsKey 0x7B
            Wait-MarsTitle 'Курсор включён'
            foreach ($code in 0x48,0x46,0x51,0x71) { Send-MarsKey $code }
            Wait-MarsTitle 'Разрез'
            Send-MarsKey 0x56 # V, select the two galleries and return to the hall
            Wait-MarsTitle 'Камера 2'
            Send-MarsKey 0x22
            Wait-MarsTitle 'Камера 3'
            Send-MarsKey 0x22
            Wait-MarsTitle 'Камера 1'
            Send-MarsKey 0x21
            Wait-MarsTitle 'Камера 3'
            Send-MarsKey 0x55 # U, soil at a cave
            Wait-MarsTitle 'Глубина 10 см'
            Send-MarsKey 0x22 # Page Down
            Wait-MarsTitle 'Глубина 11.5 см'
            Send-MarsKey 0x21
            Wait-MarsTitle 'Глубина 10 см'
            Send-MarsKey 0x4C # L
            Wait-MarsTitle 'Пласт 3'
            Send-MarsKey 0x22
            Wait-MarsTitle 'Пласт 4'
            Send-MarsKey 0x21
            Wait-MarsTitle 'Пласт 3'
            Send-MarsKey 0x49 # I, switch panel in place
            Wait-MarsTitle 'Слой 1'
            Send-MarsKey 0x55
            Wait-MarsTitle 'Глубина 10 см'
            Send-MarsKey 0x1B
            Send-MarsKey 0x43
            Wait-MarsTitle 'Пещера №2 '
            Send-MarsKey 0x4F # O
            Wait-MarsTitle 'Орбиты'
            Send-MarsKey 0x50 # P
            Wait-MarsTitle 'Фобос'
            Send-MarsKey 0x50
            Wait-MarsTitle 'Деймос'
            if ($mode -ne 'default') {
                Send-MarsKey 0x78
                Wait-MarsTitle 'Разрез'
            }
            if ($mode -eq 'default') {
                Send-MarsKey 0x71 # F2
                Wait-MarsTitle 'Глобус'

                Send-MarsKey 0x20 # Space
                Wait-MarsTitle 'Пауза'
                Wait-MarsTitle 'Глобус'
                Send-MarsKey 0x49 # I
                Wait-MarsTitle 'Слой 1'
                Send-MarsKey 0x21 # Page Up
                Wait-MarsTitle 'Слой 2'
                foreach ($id in 3..8) {
                    Send-MarsKey 0x21
                    Wait-MarsTitle "Слой $id"
                }
                foreach ($id in 7..1) {
                    Send-MarsKey 0x22
                    Wait-MarsTitle "Слой $id"
                }
                Wait-MarsTitle 'Слой 1'
                Send-MarsKey 0x49
                Send-MarsKey 0x73
                Wait-MarsTitle 'Воздух'
                Send-MarsKey 0x75
                Wait-MarsTitle 'Давление'
                Send-MarsKey 0x76
                Wait-MarsTitle 'Влажность'
                Send-MarsKey 0x77
                Wait-MarsTitle 'Связанная вода'
                Send-MarsKey 0x79
                Wait-MarsTitle 'Лёд H₂O'
                Send-MarsKey 0x7A
                Wait-MarsTitle 'Лёд CO₂'
                Send-MarsKey 0x4B # K
                Wait-MarsTitle 'Подземный лёд'
                Send-MarsKey 0x35
                Wait-MarsTitle 'Облака · τ   0'
                Send-MarsKey 0x49
                Wait-MarsTitle 'Слой 1'
                Send-MarsKey 0x36
                Wait-MarsTitle 'Рад. баланс   ±500'
                Send-MarsKey 0x37 # 7 outside the statistics panel
                Wait-MarsTitle 'Ветер · слой 1 / 8'
                Send-MarsKey 0x21
                Wait-MarsTitle 'Ветер · слой 2 / 8'
                Send-MarsKey 0x22
                Wait-MarsTitle 'Ветер · слой 1 / 8'
                Send-MarsKey 0x49
                Send-MarsKey 0x09 # Tab keeps the diagnostic selection
                Wait-MarsTitle 'Разрез · Ветер'
                Send-MarsKey 0x71
                Wait-MarsTitle 'Разрез  '
                Send-MarsKey 0xBC # comma
                Wait-MarsTitle 'Разрез · Ветер'
                Send-MarsKey 0x09
                Wait-MarsTitle 'Ветер · слой 1 / 8'
                Send-MarsKey 0x71
                Wait-MarsTitle 'Глобус'
                Send-MarsKey 0x45 # E
                Wait-MarsTitle 'Пауза' 90
                Send-MarsKey 0xBE # single six-second step
                Send-MarsKey 0x42 # B
                Wait-MarsTitle 'Кратер Ø' 90
                Send-MarsKey 0x4A # J
                Wait-MarsTitle 'Разрез'
                Send-MarsKey 0x09 # Tab from impact section
                Wait-MarsTitle 'Глобус'
                Send-MarsKey 0x59 # Y, cancel without changing the saved state
                Wait-MarsTitle 'Расчёт атмосферы'
                Send-MarsKey 0x1B
                Wait-MarsTitle 'Пауза'
                Send-MarsKey 0x59 # Y, first northern summer
                # The first season spans ~4,800 hours. With liquid present
                # the calendar uses full hourly steps (100 ms median budget).
                # Allow time for this integration only, including UI polling.
                Wait-MarsTitle 'Ls 90' 1200
                Send-MarsKey 0x33 # speed 3
                Wait-MarsTitle '×3600'
                Send-MarsKey 0x54 # T, quarter sol
                if (-not [MarsWindow]::SelectCenter($app.MainWindowHandle)) { throw 'Globe click failed' }
                Wait-MarsTitle 'Разрез'
                Send-MarsKey 0x76 # F7 from section
                Wait-MarsTitle 'Разрез · Влажность'
                Send-MarsKey 0x09
                Wait-MarsTitle 'Влажность   0'
                Send-MarsKey 0x09
                Wait-MarsTitle 'Разрез · Влажность'
                Send-MarsKey 0x71
                Send-MarsKey 0x47 # G, SHARAD and MARSIS sections
                Wait-MarsTitle '81.01°N'
                Send-MarsKey 0x47
                Wait-MarsTitle '85.90°S'
                Send-MarsKey 0x4C # L
                Wait-MarsTitle 'Пласт 3'
                Send-MarsKey 0x52 # R
                Wait-MarsTitle 'Смешивание включено'
                Send-MarsKey 0x52
                Wait-MarsTitle 'Смешивание выключено'
                Send-MarsKey 0x1B
                Send-MarsKey 0x4D # M
                Send-MarsKey 0x74 # F5
                Wait-MarsTitle 'Сохранено'
                $expected = (Get-FileHash $manual).Hash
            }
            Send-MarsKey 0x09 # Tab
            Wait-MarsTitle 'Глобус'
            Send-MarsKey 0x78 # F9
            Wait-MarsTitle 'Загружено'
            Wait-MarsTitle 'Разрез'
            Wait-MarsTitle '×3600'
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
