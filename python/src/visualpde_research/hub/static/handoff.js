// Handing models from VisualPDE to the hub: shared by the import page and the hub's page
// (docs/decisions/0006-hub.md).
export const CHANNEL = "visualpde-research-import";
export const WAITING = "visualpde-research-waiting"; // a model kept until a hub tab takes it
export const TOKEN_KEY = "hub-token"; // in this tab's sessionStorage
export const HUB_WINDOW = "visualpdeResearchHub"; // the name by which the website finds the hub's tab
const MAX_AGE = 60 * 60 * 1000; // ms before a model nobody took is dropped
const KEY = "/waiting-model";

// The VisualPDE sites, and a local build of one (Jekyll's default address).
const ORIGINS = [
  "https://visualpde.com",
  "https://canary.visualpde.com",
  "http://localhost:4000",
  "http://127.0.0.1:4000",
];

// Answer VisualPDE's offers, keep each model that it sends, and then call arrived. A model that
// can't be kept goes unanswered, so that the website says what to do instead.
export function receive(arrived, failed) {
  window.addEventListener("message", async ({ source, origin, data }) => {
    if (!ORIGINS.includes(origin)) return;
    if (data?.type === "visualpdeResearchOffer") {
      source.postMessage({ type: "visualpdeResearchReady" }, origin);
    }
    if (
      data?.type !== "visualpdeResearchSpec" ||
      typeof data.spec !== "object" ||
      data.spec === null
    )
      return;
    try {
      await keep(data.spec);
    } catch (error) {
      failed(`This browser couldn't store the model: ${error.message}`);
      return;
    }
    source.postMessage({ type: "visualpdeResearchReceived" }, origin);
    arrived();
  });
}

// The browser's cache holds models with images, which can be too large for localStorage.
async function keep(spec) {
  const cache = await caches.open(WAITING);
  await cache.put(KEY, new Response(JSON.stringify({ spec, savedAt: Date.now() })));
}

// The model waiting, if there is one, which no other tab can then take.
export async function take() {
  const cache = await caches.open(WAITING);
  const kept = await cache.match(KEY);
  if (!kept) return null;
  const { spec, savedAt } = await kept.json();
  await cache.delete(KEY);
  return Date.now() - savedAt > MAX_AGE ? null : spec;
}
