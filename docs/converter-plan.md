# Plan: converter changes for spec 0.1.2

What the converter in the VisualPDE website repo needs so that its exports use ADR 0011. None of it is implemented there yet. This repo already reads both 0.1.1 and 0.1.2, and the `features` names stay the same, so the two sides can change at different times.

## In `sim/scripts/RD/research_export.js`

1. **Version.** Set `SPEC_VERSION` to `"0.1.2"`.
2. **Seed.** When a random feature is used and the simulation has a fixed seed (`setSeed`), write `random: {seed: randSeed}`. Seeds must be whole numbers from 1 to 4294967294, so round and clamp. Otherwise leave `random` out, and the seed is 1.
3. **Images.** When an expression uses `I_S` or `I_T`, with or without a channel suffix, write `images.I_S` from `imagePathOne` or `images.I_T` from `imagePathTwo`. The value must be a PNG data URI at the image's own size: draw the loaded image on a canvas and call `toDataURL("image/png")`. Write only the images that are used. Loading an image is asynchronous, so do this in the export button's handler and pass the results to the converter, which stays synchronous and testable in Node.
4. **One-ended periodic sides.** `NavierStokes` and `differentialStiffness` export a side as periodic whose opposite is not. The browser appears to clamp such a side (`clampSpeciesToEdgeShader`), so write zero Neumann, after checking this in the browser.
5. **Warnings.** Drop the warnings that masks' boundary conditions are undefined (ADR 0010 defines them) and that these features aren't portable. Keep those for `initialStateFile` and for `dt`, which the backends refuse.

`interior` and `exterior` need no change: the spec defines them.

## In `sim/scripts/tests/`

- `dump_research_fixtures.mjs`: leave `images` out, as the presets' images come to about 50 MB as PNGs.
- `research_export.test.mjs`: a preset with a fixed seed, one without, an image passed in, an unused image left out, and the two one-ended presets.

## Afterwards, here

Run `scripts/sync_fixtures.sh` and commit the fixture diff, which should show only the version, the seeds, the warnings and the two corrected presets. Then remove the matching entries from `docs/known-gaps.md`.
