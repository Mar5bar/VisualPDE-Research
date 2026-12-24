#!/bin/sh
# Install VisualPDE Research on macOS or Linux, or update the copy that this installed before
# (docs/decisions/0020-installers.md). VISUALPDE_RESEARCH_HOME changes where it goes, and
# VISUALPDE_RESEARCH_SOURCE the address of the .tar.gz that it comes from.
set -eu

# In a function, so that nothing runs if the download of this script is cut short.
main() {
    source=${VISUALPDE_RESEARCH_SOURCE:-https://github.com/Mar5bar/VisualPDE-Research/archive/refs/heads/main.tar.gz}
    case "$(uname -s)" in
    Darwin) usual="$HOME/Applications/VisualPDE Research" ;;
    *) usual="${XDG_DATA_HOME:-$HOME/.local/share}/visualpde-research" ;;
    esac
    repo=${VISUALPDE_RESEARCH_HOME:-$usual}

    if [ -e "$repo/.git" ]; then
        echo "$repo is a git repository. Update it with git pull."
        exit 1
    elif [ -f "$repo/scripts/install.sh" ]; then
        echo "Updating VisualPDE Research in $repo"
        echo "Your runs and settings are kept. If the hub is open, close it first."
        if (: </dev/tty) 2>/dev/null; then
            printf "Press Enter to continue, or Ctrl-C to stop. " >/dev/tty
            read -r _ </dev/tty
        fi
    elif [ -d "$repo" ] && [ -n "$(ls -A "$repo")" ]; then
        echo "$repo holds something else. Move it, or set VISUALPDE_RESEARCH_HOME to another folder."
        exit 1
    else
        echo "Installing VisualPDE Research in $repo"
    fi

    # Nothing is deleted: what an update replaces is left here, for the system to clear.
    temporary=$(mktemp -d "${TMPDIR:-/tmp}/visualpde-research.XXXXXX")
    mkdir "$temporary/new" "$temporary/old"
    if command -v curl >/dev/null; then
        curl -LsSf -o "$temporary/archive.tar.gz" "$source"
    else
        wget -qO "$temporary/archive.tar.gz" "$source"
    fi
    tar -xzf "$temporary/archive.tar.gz" -C "$temporary/new" --strip-components 1
    if [ ! -f "$temporary/new/scripts/install.sh" ]; then
        echo "The download from $source isn't VisualPDE Research."
        exit 1
    fi

    mkdir -p "$repo"
    repo=$(CDPATH= cd -- "$repo" && pwd)
    # Keep the packages, which are slow to fetch again, and anything that the user put here.
    kept="$repo/.packages"
    if [ -d "$repo/python/.venv" ] && [ ! -e "$kept" ]; then mv "$repo/python/.venv" "$kept"; fi
    # What the uninstaller may delete.
    ls -A "$temporary/new" >"$temporary/installed"
    mv "$temporary/installed" "$repo/.installed"
    for new in "$temporary/new"/* "$temporary/new"/.[!.]*; do
        [ -e "$new" ] || continue
        old="$repo/${new##*/}"
        if [ -e "$old" ]; then mv "$old" "$temporary/old/"; fi
        mv "$new" "$old"
    done
    if [ -d "$kept" ]; then mv "$kept" "$repo/python/.venv"; fi

    . "$repo/scripts/uv.sh"
    need_uv
    echo
    echo "Numba is optional. It makes solving large problems about twice as fast, and takes about"
    echo "150 MB. You can also add it later, from Settings in the hub."
    # An update suggests what was chosen before.
    if [ -d "$repo/python/.venv" ] && ! has_numba; then suggested=n; else suggested=y; fi
    if ask "Use Numba?" "$suggested"; then environment="$environment --extra fast"; fi
    # shellcheck disable=SC2086  # $environment is a list of options
    "$uv" sync $environment --project "$repo/python"

    add_shortcut
    echo
    echo "VisualPDE Research is installed. To open it, $how, or type:"
    echo "    sh \"$repo/scripts/launch.sh\""
    echo "To update it, run this installer again. To uninstall it, see Settings in the hub."
    if ask "Open it now?" n; then exec sh "$repo/scripts/launch.sh"; fi
}

# Add something to click, and set $how to say what it is.
add_shortcut() {
    if [ "$(uname -s)" = Darwin ]; then
        shortcut="$repo/Open VisualPDE Research.command"
        cat >"$shortcut" <<'END'
#!/bin/sh
exec sh "$(dirname -- "$0")/scripts/launch.sh"
END
        chmod +x "$shortcut"
        # Finder shows /Applications, but only administrators can write there.
        if [ -w /Applications ]; then applications=/Applications; else applications="$HOME/Applications"; fi
        app="$applications/VisualPDE Research.app"
        mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources"
        cp "$repo/scripts/macos/Info.plist" "$app/Contents/Info.plist"
        cp "$repo/scripts/macos/icon.icns" "$app/Contents/Resources/icon.icns"
        # In a terminal, so that the hub's messages show, and closing the window stops it.
        cat >"$app/Contents/MacOS/open-hub" <<END
#!/bin/sh
exec open "$shortcut"
END
        chmod +x "$app/Contents/MacOS/open-hub"
        how="find VisualPDE Research in $applications or with Spotlight"
    else
        applications="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
        mkdir -p "$applications"
        cat >"$applications/visualpde-research.desktop" <<END
[Desktop Entry]
Type=Application
Name=VisualPDE Research
Comment=Solve models from VisualPDE
Exec=sh "$repo/scripts/launch.sh"
Terminal=true
Categories=Science;Math;
END
        how="choose VisualPDE Research from your applications"
    fi
}

main
