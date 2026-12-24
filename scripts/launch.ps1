# Open the VisualPDE Research hub from this copy of the repository, installing uv if needed.
# Arguments are passed to the hub: for example, --port 9000.
$ErrorActionPreference = "Stop"
$repo = Split-Path -Parent $PSScriptRoot

function Find-Uv {
    $command = Get-Command uv -ErrorAction SilentlyContinue
    if ($command) { return $command.Source }
    # Where Astral's installer puts uv, in its order of preference.
    $candidates = @()
    if ($env:UV_INSTALL_DIR) { $candidates += "$env:UV_INSTALL_DIR\uv.exe" }
    if ($env:XDG_BIN_HOME) { $candidates += "$env:XDG_BIN_HOME\uv.exe" }
    if ($env:XDG_DATA_HOME) { $candidates += "$env:XDG_DATA_HOME\..\bin\uv.exe" }
    foreach ($candidate in $candidates + "$HOME\.local\bin\uv.exe") {
        if (Test-Path $candidate) { return $candidate }
    }
    return $null
}

# Run from Explorer, the window closes when the script ends, so wait or the error closes with it.
function Exit-WithMessage($message) {
    Write-Host $message
    Read-Host "Press Enter to close"
    exit 1
}

$uv = Find-Uv
if (-not $uv) {
    Write-Host "VisualPDE Research needs uv, which installs Python and the hub's packages for you"
    Write-Host "(https://docs.astral.sh/uv/)."
    $answer = Read-Host "Install uv now with Astral's installer? [y/N]"
    if ($answer -notmatch "^[yY]") {
        Exit-WithMessage "Install uv from https://docs.astral.sh/uv/getting-started/installation/ and run this again."
    }
    powershell -ExecutionPolicy ByPass -Command "irm https://astral.sh/uv/install.ps1 | iex"
    $uv = Find-Uv
    if (-not $uv) {
        Exit-WithMessage "uv can't be found. If it installed, open a new window and run this again; otherwise see https://docs.astral.sh/uv/getting-started/installation/."
    }
}

# uv's own Python, as one already on the computer may be incomplete.
& $uv run --managed-python --python 3.13 --frozen --no-dev --extra sensitivity --extra fast --project (Join-Path $repo "python") visualpde-research hub @args
if ($LASTEXITCODE -ne 0) { Exit-WithMessage "The hub stopped with an error." }
