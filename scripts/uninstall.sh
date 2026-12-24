#!/bin/sh
# Remove the copy of VisualPDE Research that holds this script, which install.sh put there
# (docs/decisions/0020-installers.md). With --yes, it doesn't ask first, and keeps the settings.
set -eu

# In a function, so that the shell has read all of this script before it is deleted.
main() {
    repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
    if [ -e "$repo/.git" ] || [ ! -f "$repo/.installed" ]; then
        echo "The installer didn't put $repo here, so this can't tell what to remove."
        echo "Delete the folder yourself if you don't need anything in it."
        exit 1
    fi
    . "$repo/scripts/uv.sh"

    echo "This removes VisualPDE Research from $repo"
    echo "Your runs are kept, and so are any files that you added to that folder."
    echo "If the hub is open, close it first."
    if [ "${1:-}" != --yes ] && ! ask "Uninstall it?" n; then
        echo "Nothing was removed."
        exit 1
    fi

    cd /
    remove_shortcut
    while IFS= read -r name; do
        rm -rf "$repo/${name:?}"
    done <"$repo/.installed"
    rm -rf "$repo/.packages" "$repo/.installed" "$repo/.DS_Store"
    if ! rmdir "$repo" 2>/dev/null; then echo "Your own files are still in $repo. Move them before installing here again."; fi

    case "$(uname -s)" in
    Darwin) settings="$HOME/Library/Application Support/visualpde-research" ;;
    *) settings="${XDG_CONFIG_HOME:-$HOME/.config}/visualpde-research" ;;
    esac
    if [ "${1:-}" != --yes ] && [ -d "$settings" ] &&
        ask "Remove your settings too? They say where your runs are, if you install it again." n; then
        rm -f "$settings/settings.json" "$settings/hub-address"
        rmdir "$settings" 2>/dev/null || true
    fi

    echo
    echo "VisualPDE Research is uninstalled."
    echo "uv, and the Python that it fetched, are still here, as other programs may use them. To remove"
    echo "them, see https://docs.astral.sh/uv/getting-started/installation/#uninstallation"
}

# Remove what add_shortcut in install.sh made, unless it opens another copy.
remove_shortcut() {
    if [ "$(uname -s)" = Darwin ]; then
        shortcut="$repo/Open VisualPDE Research.command"
        for app in "/Applications/VisualPDE Research.app" "$HOME/Applications/VisualPDE Research.app"; do
            if grep -qsF "\"$shortcut\"" "$app/Contents/MacOS/open-hub"; then
                rm -rf "$app" || echo "$app couldn't be removed. Drag it to the Bin."
            fi
        done
        rm -f "$shortcut"
    else
        entry="${XDG_DATA_HOME:-$HOME/.local/share}/applications/visualpde-research.desktop"
        if grep -qsF "\"$repo/scripts/launch.sh\"" "$entry"; then rm -f "$entry"; fi
    fi
}

main "$@"
