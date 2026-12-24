#!/bin/sh
# Open the VisualPDE Research hub from this copy of the repository, installing uv if needed.
# Arguments are passed to the hub: for example, --port 9000.
set -eu
repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)

find_uv() {
    command -v uv && return
    # Where Astral's installer puts uv, in its order of preference.
    for candidate in ${UV_INSTALL_DIR:+"$UV_INSTALL_DIR/uv"} ${XDG_BIN_HOME:+"$XDG_BIN_HOME/uv"} \
        ${XDG_DATA_HOME:+"$XDG_DATA_HOME/../bin/uv"} "$HOME/.local/bin/uv"; do
        [ -x "$candidate" ] && echo "$candidate" && return
    done
    return 1
}

if ! uv=$(find_uv); then
    echo "VisualPDE Research needs uv, which installs Python and the hub's packages for you"
    echo "(https://docs.astral.sh/uv/)."
    printf "Install uv now with Astral's installer? [y/N] "
    read -r answer || answer=
    case "$answer" in
    [yY]*)
        if command -v curl >/dev/null; then
            curl -LsSf https://astral.sh/uv/install.sh | sh
        else
            wget -qO- https://astral.sh/uv/install.sh | sh
        fi
        ;;
    *)
        echo "Install uv from https://docs.astral.sh/uv/getting-started/installation/ and run this again."
        exit 1
        ;;
    esac
    uv=$(find_uv) || {
        echo "uv can't be found. If it installed, open a new terminal and run this again; otherwise see"
        echo "https://docs.astral.sh/uv/getting-started/installation/."
        exit 1
    }
fi

# uv's own Python, as one already on the computer may be incomplete.
# iCloud Drive can hide the files that make the package importable, so name its code directly.
PYTHONPATH="$repo/python/src${PYTHONPATH:+:$PYTHONPATH}" \
    exec "$uv" run --managed-python --python 3.13 --frozen --no-dev --extra sensitivity --extra fast --project "$repo/python" visualpde-research hub "$@"
