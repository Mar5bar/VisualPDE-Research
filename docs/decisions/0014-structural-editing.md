# 0014: Structural editing in the hub

**Status:** accepted (23 December 2026)

## Context

The hub's editor changes a model's values and expressions, but not its structure. To add a species or resize the domain, users must return to the website, which allows at most 8 species. The plan always included structural editing (`docs/proposal.md`).

## Decision

**The editor can:**

- add, remove and rename species, and switch one between dynamic and algebraic;
- add, remove and rename parameters and substitutions;
- change the ends of each side of the domain, and add, edit or remove a mask;
- change between 1D and 2D;
- start from a blank model, as well as from a file or an example.

**Each change is one operation on the spec, made in Python.** The page sends the spec and the operation to `POST /api/edit`, and gets back the new spec, which it shows and checks as usual. The operations live in `hub/editing.py` and can be tested without a browser.

**Renaming rewrites every expression.** It works on whole names, so renaming `u` changes `u`, `u_x`, `u_xb` and `u[x, y]`, but not `mu`. It also changes the plotted quantity. A name that is taken, or that the language reserves, is refused.

**Removing leaves broken references in view.** Removing `v` deletes its row and column of the diffusion matrix, but the expressions that use `v` stay as written, and the usual check marks each one. Silently replacing `v` with 0 could change a model without the user noticing.

**New parts start neutral:** a species has no reaction, a zero initial condition, a diffusion coefficient of 1, no cross-diffusion, and no-flux sides, or periodic ones where every other species is periodic.

**Changing the dimension keeps what it can.** Going to 2D copies the ends of x to y, with no-flux sides at the bottom and top, or periodic ones if x is periodic. Going to 1D drops y and its sides, and expressions that use `y` are marked.

**Undo and redo** cover every edit made since the model was opened, structural or not. A finished run is never changed: editing always works on a copy.

**The results record that a model was edited.** `provenance` keeps where it came from, and the spec gains `"_edited": true`, an informational key that codes ignore.

**Save as a file** writes the edited spec, so that a model made in the hub can be shared.

## Rationale

- Rewriting names correctly needs the expression language's rules, which Python already has.
- One operation at a time makes undo simple, and gives each edit a clear error message.

## Consequences

- Models can exceed what the website can open. There is no way back to the website, and this doesn't add one.
- Mistakes that names cause (an undefined name, or `y` in 1D) are reported beside every expression that has them, rather than one at a time.
- A parameter's range isn't editable, as sweeps ask for their own.
- Drawing a domain by hand remains a later goal.
