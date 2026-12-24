# Install VisualPDE Research on Windows, or update the copy that this installed before
# (docs/decisions/0020-installers.md). VISUALPDE_RESEARCH_HOME changes where it goes, on the drive
# that holds temporary files, and VISUALPDE_RESEARCH_SOURCE the address of the .zip it comes from.
$ErrorActionPreference = "Stop"

# In a function, so that nothing runs if the download of this script is cut short.
function Install-VisualPDEResearch {
    $source = $env:VISUALPDE_RESEARCH_SOURCE
    if (-not $source) { $source = "https://github.com/Mar5bar/VisualPDE-Research/archive/refs/heads/main.zip" }
    $repo = $env:VISUALPDE_RESEARCH_HOME
    if (-not $repo) { $repo = Join-Path $env:LOCALAPPDATA "Programs\VisualPDE Research" }

    if (Test-Path (Join-Path $repo ".git")) {
        throw "$repo is a git repository. Update it with git pull."
    } elseif (Test-Path (Join-Path $repo "scripts\install.ps1")) {
        Write-Host "Updating VisualPDE Research in $repo"
        Write-Host "Your runs and settings are kept. If the hub is open, close it first."
        if (-not [Console]::IsInputRedirected) { Read-Host "Press Enter to continue, or Ctrl-C to stop" | Out-Null }
    } elseif ((Test-Path $repo) -and (Get-ChildItem -Force $repo)) {
        throw "$repo holds something else. Move it, or set VISUALPDE_RESEARCH_HOME to another folder."
    } else {
        Write-Host "Installing VisualPDE Research in $repo"
    }

    # Nothing is deleted: what an update replaces is left here, for the system to clear.
    $temporary = Join-Path ([IO.Path]::GetTempPath()) ([IO.Path]::GetRandomFileName())
    $replaced = Join-Path $temporary "old"
    New-Item -ItemType Directory $replaced | Out-Null
    $archive = Join-Path $temporary "archive.zip"
    # Older versions of Windows don't offer TLS 1.2, which GitHub needs, unless asked.
    [Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
    (New-Object Net.WebClient).DownloadFile($source, $archive)
    $ProgressPreference = "SilentlyContinue"  # drawing the progress bar is slow
    Expand-Archive $archive (Join-Path $temporary "new")
    # GitHub's archives hold one folder.
    $files = (Get-ChildItem -Directory (Join-Path $temporary "new") | Select-Object -First 1).FullName
    if (-not $files -or -not (Test-Path (Join-Path $files "scripts\install.ps1"))) {
        throw "The download from $source isn't VisualPDE Research."
    }

    New-Item -ItemType Directory -Force $repo | Out-Null
    # Keep the packages, which are slow to fetch again, and anything that the user put here.
    $packages = Join-Path $repo "python\.venv"
    $kept = Join-Path $repo ".packages"
    if ((Test-Path $packages) -and -not (Test-Path $kept)) {
        try { Move-Item $packages $kept }
        catch { throw "The hub's files are in use. Close the hub and run this again. ($_)" }
    }
    # What the uninstaller may delete.
    (Get-ChildItem -Force $files).Name | Set-Content (Join-Path $repo ".installed")
    foreach ($new in Get-ChildItem -Force $files) {
        $old = Join-Path $repo $new.Name
        if (Test-Path $old) { Move-Item $old $replaced }
        Move-Item $new.FullName $old
    }
    if (Test-Path $kept) { Move-Item $kept $packages }

    . (Join-Path $repo "scripts\uv.ps1")
    $uv = Get-Uv
    Write-Host ""
    Write-Host "Numba is optional. It makes solving large problems about twice as fast, and takes about"
    Write-Host "150 MB. You can also add it later, from Settings in the hub."
    # An update suggests what was chosen before.
    $suggested = (Test-Numba) -or -not (Test-Path $packages)
    if (Read-Choice "Use Numba?" $suggested) { $environment += "--extra", "fast" }
    & $uv sync @environment --project (Join-Path $repo "python")
    if ($LASTEXITCODE -ne 0) { throw "uv couldn't install the hub's packages. Run this again to retry." }

    $launcher = Join-Path $repo "scripts\launch.ps1"
    $shell = New-Object -ComObject WScript.Shell
    $shortcut = $shell.CreateShortcut((Join-Path ([Environment]::GetFolderPath("Programs")) "VisualPDE Research.lnk"))
    $shortcut.TargetPath = "powershell.exe"
    $shortcut.Arguments = "-ExecutionPolicy Bypass -File `"$launcher`""
    $shortcut.WorkingDirectory = $repo
    $shortcut.Save()

    Write-Host ""
    Write-Host "VisualPDE Research is installed. To open it, choose VisualPDE Research from the Start menu."
    Write-Host "To update it, run this installer again. To uninstall it, see Settings in the hub."
    if (Read-Choice "Open it now?" $false) { & $launcher }
}

Install-VisualPDEResearch
