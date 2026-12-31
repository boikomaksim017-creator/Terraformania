# Run from a clean checkout after ci/build.cmd and the tests.
$ErrorActionPreference = 'Stop'
Set-Location "$PSScriptRoot/.."
$package = 'build/package'
New-Item -ItemType Directory -Path $package | Out-Null
Copy-Item -Path 'build/Mars.exe','README.txt','src','tests','ci' -Destination $package -Recurse
Copy-Item 'build/longterm.exe' "$package/Mars-Longterm.exe"
Copy-Item 'docs/LONGTERM.md' $package
# Keep past dist ZIPs in the source history, outside the playable archive.
git bundle create build/Mars.bundle HEAD
if ($LASTEXITCODE -ne 0) { throw 'Could not bundle the source history' }
$zip = 'build/Mars-Win64.zip'
Compress-Archive -Path "$package/*" -DestinationPath $zip
Expand-Archive -Path $zip -DestinationPath 'build/verified'
foreach ($file in Get-ChildItem $package -File -Recurse) {
    $relative = [IO.Path]::GetRelativePath((Resolve-Path $package).Path, $file.FullName)
    $hash = (Get-FileHash "build/verified/$relative").Hash
    if ($hash -ne (Get-FileHash $file.FullName).Hash) { throw "ZIP mismatch in $relative" }
}
if (Test-Path build/verified/Mars.bundle) { throw 'Unexpected nested release history' }
git bundle verify build/Mars.bundle
if ($LASTEXITCODE -ne 0) { throw 'Invalid source bundle' }
Write-Host "Verified Windows ZIP. SHA256 $((Get-FileHash $zip).Hash)"
