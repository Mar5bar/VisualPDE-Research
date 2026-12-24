# 0021: Telling users when to update

**Status:** accepted (24 December 2026)

## Context

VisualPDE.com changes for everyone at once, but each user updates their own hub. A model from the site can use a format that an older hub can't read, and nobody would hear about a fix to the hub itself.

## Decision

**The hub says when the format is to blame.** If it can't read a model whose `specVersion` differs from its own, it says so when the model is opened, whether from the site or a file. If the model is newer, it gives the command that updates this copy (ADR 0020), or `git pull` for a clone. If the model is older, it suggests exporting it again. A model that it can read opens without comment.

**The hub looks for a newer version when it opens.** The page reads `version.py` from `main` on GitHub, and shows the same command if the number there is higher. The request says nothing about the user or their models, though GitHub sees their IP address, as for any request. It fails silently, as the hub must work offline, and can be turned off in Settings. Nothing is asked before the first settings are saved.

**The version number is increased whenever users should update,** in all three backends together: `version.py`, `packageVersion.m` and `julia/Project.toml`.

## Rationale

- The hub sees every model and knows its own version, so the website needs no part in this.
- The hub doesn't update itself, as it would be replacing files in use, which Windows refuses.

## Consequences

- Copies older than version 0.1.0 can't tell their users to update.
- The command for an installed copy updates the usual folder, not one chosen with `VISUALPDE_RESEARCH_HOME`.
