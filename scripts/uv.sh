# Finding uv and asking questions, for install.sh and launch.sh, which set $repo and source this.

# The hub's environment. It uses uv's own Python, as one already on the computer may be incomplete.
environment="--managed-python --python 3.13 --frozen --no-dev --extra sensitivity"

# Ask a yes-or-no question whose default is $2, which is also the answer if nobody can be asked.
# The terminal is read directly, as standard input may be the script itself (curl ... | sh).
ask() {
    if [ "$2" = y ]; then choices="[Y/n]"; else choices="[y/N]"; fi
    answer=
    if (: </dev/tty) 2>/dev/null; then
        printf "%s %s " "$1" "$choices" >/dev/tty
        read -r answer </dev/tty || answer=
    fi
    case "${answer:-$2}" in
    [yY]*) return 0 ;;
    *) return 1 ;;
    esac
}

find_uv() {
    command -v uv && return
    # Where Astral's installer puts uv, in its order of preference.
    for candidate in ${UV_INSTALL_DIR:+"$UV_INSTALL_DIR/uv"} ${XDG_BIN_HOME:+"$XDG_BIN_HOME/uv"} \
        ${XDG_DATA_HOME:+"$XDG_DATA_HOME/../bin/uv"} "$HOME/.local/bin/uv"; do
        [ -x "$candidate" ] && echo "$candidate" && return
    done
    return 1
}

# Set $uv, offering to install it if it is missing.
need_uv() {
    uv=$(find_uv) && return
    echo "VisualPDE Research needs uv, which installs Python and the hub's packages for you"
    echo "(https://docs.astral.sh/uv/)."
    if ! ask "Install uv now with Astral's installer?" n; then
        echo "Install uv from https://docs.astral.sh/uv/getting-started/installation/ and run this again."
        exit 1
    fi
    if command -v curl >/dev/null; then
        curl -LsSf https://astral.sh/uv/install.sh | sh
    else
        wget -qO- https://astral.sh/uv/install.sh | sh
    fi
    uv=$(find_uv) || {
        echo "uv can't be found. If it installed, open a new terminal and run this again; otherwise see"
        echo "https://docs.astral.sh/uv/getting-started/installation/."
        exit 1
    }
}

has_numba() {
    for folder in "$repo"/python/.venv/lib/python*/site-packages/numba; do
        [ -d "$folder" ] && return 0
    done
    return 1
}
