# Open the VisualPDE Research hub from this copy of the repository, installing uv if needed.
# Arguments are passed to the hub: for example, --port 9000.
$ErrorActionPreference = "Stop"
$repo = Split-Path -Parent $PSScriptRoot
. (Join-Path $PSScriptRoot "uv.ps1")
$uv = Get-Uv

# Named if it is installed, so that uv keeps it in step with the other packages.
if (Test-Numba) { $environment += "--extra", "fast" }

& $uv run @environment --project (Join-Path $repo "python") visualpde-research hub @args
if ($LASTEXITCODE -ne 0) { Exit-WithMessage "The hub stopped with an error." }
