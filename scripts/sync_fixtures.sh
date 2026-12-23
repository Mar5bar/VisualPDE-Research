#!/usr/bin/env bash
# Regenerate fixtures/ from the VisualPDE presets, using the converter in the VisualPDE repo.
#
#   scripts/sync_fixtures.sh [path/to/VisualPDE]
#
# The VisualPDE checkout defaults to $VISUALPDE_REPO, then the first of the checkouts below
# that has the converter.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="${1:-${VISUALPDE_REPO:-}}"
if [[ -z "$repo" ]]; then
  for candidate in "$here/../VisualPDECanary-copy-for-merging" "$here/../VisualPDECanary" "$here/../VisualPDE"; do
    if [[ -f "$candidate/sim/scripts/RD/research_export.js" ]]; then repo="$candidate"; break; fi
  done
fi
if [[ -z "$repo" || ! -f "$repo/sim/scripts/RD/research_export.js" ]]; then
  echo "Couldn't find a VisualPDE checkout with sim/scripts/RD/research_export.js." >&2
  echo "Pass its path as an argument or set VISUALPDE_REPO." >&2
  exit 1
fi

node "$repo/sim/scripts/tests/dump_research_fixtures.mjs" "$here/fixtures"
echo "VisualPDE commit: $(git -C "$repo" rev-parse --short HEAD) ($(git -C "$repo" rev-parse --abbrev-ref HEAD))"
