#!/usr/bin/env node
/**
 * Steps presets in the browser, and writes the fields for scripts/compare_browser.py to compare:
 *
 *   node scripts/dump_browser.mjs <VisualPDE checkout> <output directory> [--names=a,b] [--steps=N]
 *
 * Each file holds a preset's spec on the browser's own grid, starting from the browser's state
 * just after a click in the middle, and the states after 1 and N steps. The checkout needs sim/scripts/tests/preset-smoke's
 * node_modules (its run.sh installs them), and Jekyll unless BASE_URL is already being served.
 */
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const [checkout, outDir, ...flags] = process.argv.slice(2);
if (!outDir) {
  console.error("Usage: dump_browser.mjs <VisualPDE checkout> <output directory> [--names=a,b] [--steps=N]");
  process.exit(1);
}
const given = Object.fromEntries(flags.map((f) => f.replace(/^--/, "").split("=")));
const steps = Number(given.steps ?? 20);
const load = (file) => import(pathToFileURL(path.resolve(checkout, "sim/scripts", file)));
const { getListOfPresetNames, getResolvedPreset } = await load("RD/presets.js");
const { exportResearchSpec } = await load("RD/research_export.js");
const { ensureServerRunning, BASE_URL } = await load("tests/preset-smoke/server.mjs");
const { newSimContext, decodeFloats, GPU_ARGS } = await load("tests/preset-smoke/browser-helpers.mjs");
const { chromium } = await load("tests/preset-smoke/node_modules/playwright/index.mjs");

const names = given.names?.split(",") ?? getListOfPresetNames().filter((n) => n != "default");
fs.mkdirSync(outDir, { recursive: true });
const stopServer = await ensureServerRunning();
const browser = await chromium.launch({ args: GPU_ARGS });

// Every species' values in base64, as the spec's initialState holds them.
function fields(state, species) {
  const groups = [decodeFloats(state.data), decodeFloats(state.dataGroup1)];
  return Object.fromEntries(
    species.map(({ name }, s) => {
      const values = Float32Array.from(
        { length: state.nX * state.nY },
        (_, n) => groups[s >> 2][4 * n + (s % 4)],
      );
      return [name, Buffer.from(values.buffer).toString("base64")];
    }),
  );
}

async function dump(page, name) {
  const query = `preset=${encodeURIComponent(name)}&testHooks&noop&backend=webgl&runningOnLoad=false`;
  await page.goto(`${BASE_URL}/sim/?${query}`, { waitUntil: "load" });
  await page.waitForFunction(() => window.VisualPDETest, null, { timeout: 30000 });
  const { grid, start, states, message } = await page.evaluate(
    async (n) => {
      const T = window.VisualPDETest;
      await T.reset();
      // Many presets start uniform and wait for a click, so nothing would happen without one.
      await T.brush(0.5, 0.5);
      // The click can break the boundary conditions, which a step restores.
      await T.step(1);
      const start = await T.time();
      const states = [await T.readState()];
      for (const count of [1, n - 1]) {
        await T.step(count);
        states.push(await T.readState());
      }
      return { grid: await T.grid(), start, states, message: await T.errorMessage() };
    },
    steps,
  );
  if (message) throw new Error(message);
  const spec = exportResearchSpec(getResolvedPreset(name));
  const flat = spec.domain.dimension == 1;
  const points = flat ? [grid.nX] : [grid.nX, grid.nY];
  // Half a cell more than the browser's sides, so that rounding can't lose a cell.
  const ends = (low, n) => [low, low + (n + 0.5) * grid.dx];
  spec.domain.bounds = [ends(grid.minX, grid.nX), ends(grid.minY, grid.nY)].slice(0, points.length);
  spec.discretisation = { method: "finiteDifference", spacing: grid.dx, webPoints: points };
  const [values, first, last] = states.map((state) => fields(state, spec.species));
  spec.time.start = start;
  spec.initialState = { points, values };
  return { spec, steps, first, last };
}

const context = await newSimContext(browser, { width: 1000, height: 1000 });
const page = await context.newPage();
for (const name of names) {
  try {
    const file = path.join(outDir, name.replaceAll(/[^\w.-]/g, "_") + ".json");
    fs.writeFileSync(file, JSON.stringify(await dump(page, name)));
    console.log(name);
  } catch (error) {
    console.log(`${name}: ${String(error).split("\n")[0]}`);
  }
}
await browser.close();
stopServer();
