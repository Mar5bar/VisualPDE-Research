# 0020: Installers that download the repository

**Status:** accepted (24 December 2026)

## Context

Installing meant downloading a ZIP, finding it in a terminal and running a launch script, and updating meant doing it all again. The package isn't published, and the hub needs the MATLAB and Julia code beside it. Numba (ADR 0019) is worth having but large, so users should choose.

## Decision

One script for macOS and Linux (`scripts/install.sh`) and one for Windows (`scripts/install.ps1`), each run with one command. The same command installs and updates. Each:

- downloads the `main` branch from GitHub, without git;
- puts it in `~/Applications/VisualPDE Research` (macOS), `~/.local/share/visualpde-research` (Linux) or `%LOCALAPPDATA%\Programs\VisualPDE Research` (Windows), so that no administrator is needed and the examples are easy to find;
- asks before installing uv, and whether to use Numba, suggesting yes at first and the earlier choice in an update;
- installs the hub's packages, and adds something to click: an app in `/Applications` on macOS (or in `~/Applications` if the user isn't an administrator), and an entry in the Start menu or the desktop's applications elsewhere.

**An update replaces only what the download contains.** Other files at the top of the folder stay, as do the installed packages. What is replaced moves to the system's temporary folder, so the installers never delete anything. Runs and settings are kept elsewhere (ADR 0006). The installers refuse a git repository, and a folder that holds something else.

**Uninstalling is a script in the installed folder** (`scripts/uninstall.sh` or `uninstall.ps1`), and Settings in the hub gives the command that runs it. The hub can't remove itself, as Windows refuses to delete files in use. The installers list what they put at the top of the folder in `.installed`, and the uninstaller deletes only that and the shortcut or app. It keeps runs and the user's own files, asks before removing settings, and leaves uv and its Python, which other programs may use.

**Whether Numba is installed is the only record of the choice.** The launch scripts ask uv for it if it is there. **Settings → Install Numba** in the hub adds it at any time.

## Rationale

- macOS and Windows warn about downloaded programs that aren't signed, which costs money and upkeep. Files fetched by a command aren't marked as downloads. The app on macOS is written on the user's own computer, so it opens without a warning. It only opens a `.command` file in Terminal, so that the hub's messages show and closing the window stops it. It is outside the installed folder because Finder's sidebar shows `/Applications`, not the one in the home folder.
- A graphical installer for each system would need building and testing on each.

## Consequences

- Users get whatever is on `main`, so it must always work. Tagged releases would be safer once there are any.
- An update sets up the Julia backend again on its next run.
- Copies that were unzipped by hand aren't found or updated, but share their runs and settings with the installed one.
