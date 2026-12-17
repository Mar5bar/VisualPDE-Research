# 0002: A normalised, versioned problem spec as the interchange format

**Status:** accepted (17 December 2026)

## Context

VisualPDE could export its own options object directly, with fields such as `diffusionStr_1_2`, `boundaryConditions_3` and `kineticParams`. That would be the least effort on the website side. However, VisualPDE Research will soon exceed what the website can express: an arbitrary number of species, 3D and complex domains, and new solver options. Tying the research codes to web option names, and to limits such as a maximum of 8 species, would hinder this.

## Decision

- The interchange format is a **new, language-neutral, versioned JSON spec** (`spec/`), owned by this repository.
- VisualPDE converts its options into this spec (`sim/scripts/RD/research_export.js` in the VisualPDE repo). The research codes only ever read the spec.
- Web-only features that the spec doesn't define yet (such as `Int(...)`, images and random fields) are listed in the spec's `features` array, so that codes can refuse or warn explicitly.
- The spec version and the converter's `SPEC_VERSION` change together.

## Consequences

- The research codes stay independent of web implementation details, and the spec can grow, for example to 3D, more species or new BC types, without changes to the website.
- The converter must track changes to the web options. This is guarded by the VisualPDE test `research_export.test.mjs` and by the fixtures here (ADR 0004).
- While the spec is below 1.0, minor versions may break things.
