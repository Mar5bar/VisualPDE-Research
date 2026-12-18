// Receives a model from VisualPDE and passes it to the hub's own tab. This page has no token, so
// it can't use the hub's API itself; the hub's tab, which has, opens the model in the editor and
// runs nothing until the user presses Start (docs/decisions/0006-hub.md).

import { CHANNEL, WAITING } from "./handoff.js";

// The VisualPDE sites, and a local build of one (Jekyll's default address).
const ORIGINS = [
  "https://visualpde.com",
  "https://canary.visualpde.com",
  "http://localhost:4000",
  "http://127.0.0.1:4000",
];

const say = (text) => {
  document.getElementById("message").textContent = text;
};

if (window.opener) {
  // The website listens only to the tab it opened, at the address it opened.
  window.opener.postMessage({ type: "visualpdeResearchReady" }, "*");
} else {
  say(
    "This page receives models from VisualPDE: use Open in hub in its developer tools.",
  );
}

let received = false;
window.addEventListener("message", (event) => {
  if (event.source !== window.opener || received) return;
  if (!ORIGINS.includes(event.origin)) {
    say(`The hub accepts models only from VisualPDE, not ${event.origin}.`);
    return;
  }
  const { type, spec } = event.data ?? {};
  if (
    type !== "visualpdeResearchSpec" ||
    typeof spec !== "object" ||
    spec === null
  )
    return;
  received = true;
  event.source.postMessage({ type: "visualpdeResearchReceived" }, event.origin);
  // One hub tab takes the model from storage (hub.js), so a tab that opens later finds it too.
  localStorage.setItem(WAITING, JSON.stringify({ spec, savedAt: Date.now() }));
  const channel = new BroadcastChannel(CHANNEL);
  const timer = setTimeout(
    () =>
      say(
        "The hub isn't open in this browser. Open it from the address its terminal printed, " +
          "and this model will be waiting in the editor.",
      ),
    1000,
  );
  channel.onmessage = (reply) => {
    if (reply.data?.type !== "taken") return;
    clearTimeout(timer);
    channel.close();
    say(
      reply.data.opened
        ? `${spec.title ?? "The model"} is open in the hub's tab. You can close this one.`
        : "The hub's tab kept the model it had open.",
    );
  };
  channel.postMessage({ type: "waiting" });
});
