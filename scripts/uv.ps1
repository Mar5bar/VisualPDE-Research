# Finding uv and asking questions, for install.ps1 and launch.ps1, which set $repo and source this.

# The hub's environment. It uses uv's own Python, as one already on the computer may be incomplete.
$environment = "--managed-python", "--python", "3.13", "--frozen", "--no-dev", "--extra", "sensitivity"

# Ask a yes-or-no question whose default is also the answer if nobody can be asked.
function Read-Choice($question, [bool]$default) {
    if ([Console]::IsInputRedirected) { return $default }
    $choices = if ($default) { "[Y/n]" } else { "[y/N]" }
    $answer = Read-Host "$question $choices"
    if (-not $answer) { return $default }
    return $answer -match "^[yY]"
}

# Run from Explorer, the window closes when the script ends, so wait or the error closes with it.
function Exit-WithMessage($message) {
    Write-Host $message
    if (-not [Console]::IsInputRedirected) { Read-Host "Press Enter to close" }
    exit 1
}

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

# Return where uv is, offering to install it if it is missing.
function Get-Uv {
    $uv = Find-Uv
    if ($uv) { return $uv }
    Write-Host "VisualPDE Research needs uv, which installs Python and the hub's packages for you"
    Write-Host "(https://docs.astral.sh/uv/)."
    if (-not (Read-Choice "Install uv now with Astral's installer?" $false)) {
        Exit-WithMessage "Install uv from https://docs.astral.sh/uv/getting-started/installation/ and run this again."
    }
    powershell -ExecutionPolicy ByPass -Command "irm https://astral.sh/uv/install.ps1 | iex" | Out-Host
    $uv = Find-Uv
    if (-not $uv) {
        Exit-WithMessage "uv can't be found. If it installed, open a new window and run this again; otherwise see https://docs.astral.sh/uv/getting-started/installation/."
    }
    return $uv
}

function Test-Numba {
    return Test-Path (Join-Path $repo "python\.venv\Lib\site-packages\numba")
}
