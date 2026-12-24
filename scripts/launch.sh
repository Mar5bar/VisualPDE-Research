#!/bin/sh
# Open the VisualPDE Research hub from this copy of the repository, installing uv if needed.
# Arguments are passed to the hub: for example, --port 9000.
set -eu
repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
. "$repo/scripts/uv.sh"
need_uv

# Named if it is installed, so that uv keeps it in step with the other packages.
if has_numba; then environment="$environment --extra fast"; fi

# iCloud Drive can hide the files that make the package importable, so name its code directly.
# shellcheck disable=SC2086  # $environment is a list of options
PYTHONPATH="$repo/python/src${PYTHONPATH:+:$PYTHONPATH}" \
    exec "$uv" run $environment --project "$repo/python" visualpde-research hub "$@"
