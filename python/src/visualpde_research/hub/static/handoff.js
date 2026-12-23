// Names shared by the import page and the hub's page, which hand models from VisualPDE over.
export const CHANNEL = "visualpde-research-import";
export const WAITING = "visualpde-research-waiting"; // a model kept until a hub tab takes it
const MAX_AGE = 60 * 60 * 1000; // ms before a model nobody took is dropped
const KEY = "/waiting-model";

// The browser's cache holds models with images, which can be too large for localStorage.
export async function keep(spec) {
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
