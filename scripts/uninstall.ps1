# Remove the copy of VisualPDE Research that holds this script, which install.ps1 put there
# (docs/decisions/0020-installers.md). With -Yes, it doesn't ask first, and keeps the settings.
param([switch]$Yes)
$ErrorActionPreference = "Stop"
$repo = Split-Path -Parent $PSScriptRoot
$record = Join-Path $repo ".installed"
. (Join-Path $PSScriptRoot "uv.ps1")

if ((Test-Path (Join-Path $repo ".git")) -or -not (Test-Path $record)) {
    Exit-WithMessage "The installer didn't put $repo here, so this can't tell what to remove. Delete the folder yourself if you don't need anything in it."
}

Write-Host "This removes VisualPDE Research from $repo"
Write-Host "Your runs are kept, and so are any files that you added to that folder."
Write-Host "If the hub is open, close it first."
if (-not $Yes -and -not (Read-Choice "Uninstall it?" $false)) { Exit-WithMessage "Nothing was removed." }

# Windows can't remove a folder that a program is working in.
Set-Location ([IO.Path]::GetTempPath())
# Moving the packages fails if the hub is open, before anything is deleted.
$packages = Join-Path $repo "python\.venv"
$moved = Join-Path $repo ".packages"
if ((Test-Path $packages) -and -not (Test-Path $moved)) {
    try { Move-Item $packages $moved }
    catch { Exit-WithMessage "The hub's files are in use. Close the hub and run this again. ($_)" }
}

$shortcut = Join-Path ([Environment]::GetFolderPath("Programs")) "VisualPDE Research.lnk"
if (Test-Path $shortcut) {
    # It may open another copy.
    $arguments = (New-Object -ComObject WScript.Shell).CreateShortcut($shortcut).Arguments
    if ($arguments.Contains("`"$(Join-Path $repo "scripts\launch.ps1")`"")) { Remove-Item $shortcut }
}

foreach ($name in @(Get-Content $record) + ".packages" + ".installed") {
    $path = Join-Path $repo $name
    if (Test-Path $path) { Remove-Item -Recurse -Force $path }
}
if (Get-ChildItem -Force $repo) { Write-Host "Your own files are still in $repo. Move them before installing here again." }
else { Remove-Item $repo }

$settings = Join-Path $env:APPDATA "visualpde-research"
if (-not $Yes -and (Test-Path $settings) -and
    (Read-Choice "Remove your settings too? They say where your runs are, if you install it again." $false)) {
    Remove-Item -Recurse -Force $settings
}

Write-Host ""
Write-Host "VisualPDE Research is uninstalled."
Write-Host "uv, and the Python that it fetched, are still here, as other programs may use them. To remove"
Write-Host "them, see https://docs.astral.sh/uv/getting-started/installation/#uninstallation"
