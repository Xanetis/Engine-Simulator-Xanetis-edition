# Assembles a ready-to-run folder from a build (Xanetis edition).
#
#   run\bin\       engine-sim-app.exe, eshead.exe, DLLs, delta.conf
#   run\basic\     fonts + shaders of the delta "basic" engine
#   run\es\        .mr script library
#   run\assets\    main.mr (engine selection) + engines
#   run\recordings\  F5 recordings land here
#
# The app resolves ../assets, ../es and ../basic relative to bin\, so start it
# from run\bin (double-click works).
#
# Example:
#   .\scripts\make-run-folder.ps1 -BuildDir build\Release `
#       -VcpkgBin C:\vcpkg\installed\x64-windows\bin `
#       -D3DXDir "C:\engine-sim-build-v0.1.11a\bin"

param(
    [string]$BuildDir = "build\Release",
    [string]$VcpkgBin = "",     # folder with SDL2.dll, SDL2_image.dll, libpng16.dll, zlib1/libz dll
    [string]$D3DXDir = "",      # folder with D3DX10d_43.dll (e.g. the bin folder of an official engine-sim release)
    [string]$OutDir = "run",
    [switch]$KeepAssets         # do not overwrite run\assets (keeps your main.mr / own engines)
)

$ErrorActionPreference = 'Stop'
$repo = Split-Path -Parent $PSScriptRoot
function Resolve-Repo([string]$p) { if ([System.IO.Path]::IsPathRooted($p)) { $p } else { Join-Path $repo $p } }

$build = Resolve-Repo $BuildDir
$out = Resolve-Repo $OutDir
$bin = Join-Path $out "bin"
New-Item -ItemType Directory -Force $bin, (Join-Path $out "recordings") | Out-Null

foreach ($exe in 'engine-sim-app.exe', 'eshead.exe') {
    $src = Join-Path $build $exe
    if (Test-Path $src) { Copy-Item -Force $src $bin; Write-Host "copied $exe" }
    elseif ($exe -eq 'engine-sim-app.exe') { throw "engine-sim-app.exe not found in $build - build it first" }
}

if ($VcpkgBin -ne "") {
    foreach ($dll in 'SDL2.dll', 'SDL2_image.dll', 'libpng16.dll', 'zlib1.dll', 'libz.dll') {
        $src = Join-Path $VcpkgBin $dll
        if (Test-Path $src) { Copy-Item -Force $src $bin; Write-Host "copied $dll" }
    }
}
if ($D3DXDir -ne "") {
    foreach ($dll in 'D3DX10d_43.dll', 'd3dcompiler_47.dll') {
        $src = Join-Path $D3DXDir $dll
        if (Test-Path $src) { Copy-Item -Force $src $bin; Write-Host "copied $dll" }
    }
}

# Script library and engines
$es = Join-Path $out "es"
if (Test-Path $es) { Remove-Item -Recurse -Force $es }
Copy-Item -Recurse (Join-Path $repo "es") $es
$assets = Join-Path $out "assets"
if (-not ($KeepAssets -and (Test-Path $assets))) {
    if (Test-Path $assets) { Remove-Item -Recurse -Force $assets }
    Copy-Item -Recurse (Join-Path $repo "assets") $assets
}

# Fonts and shaders of the delta basic engine
$basicSrc = Join-Path $repo "dependencies\submodules\delta-studio\engines\basic"
$basic = Join-Path $out "basic"
New-Item -ItemType Directory -Force $basic | Out-Null
foreach ($d in 'fonts', 'shaders') {
    $dst = Join-Path $basic $d
    if (Test-Path $dst) { Remove-Item -Recurse -Force $dst }
    Copy-Item -Recurse (Join-Path $basicSrc $d) $dst
}

Set-Content -NoNewline -Encoding ascii (Join-Path $bin "delta.conf") "../basic`n../assets"

$missing = @('SDL2.dll', 'SDL2_image.dll', 'D3DX10d_43.dll') | Where-Object { -not (Test-Path (Join-Path $bin $_)) }
Write-Host ""
Write-Host "Run folder ready: $out"
if ($missing) {
    Write-Warning ("Missing in bin: " + ($missing -join ', ') + " - see README (Building).")
}
