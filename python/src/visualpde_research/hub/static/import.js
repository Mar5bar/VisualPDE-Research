// Receives a model from VisualPDE, then becomes the hub. This page opens without a token, which the
// hub needs, so it asks the hub's other tabs for theirs. The model opens in the editor, and nothing
// runs until the user presses Start (docs/decisions/0006-hub.md).

import { CHANNEL, TOKEN_KEY, receive } from "./handoff.js";

const say = (text) => {
  document.getElementById("message").textContent = text;
};

receive(becomeHub, say);
if (window.opener) {
  // The website listens only to the tab it opened, at the address it opened.
  window.opener.postMessage({ type: "visualpdeResearchReady" }, "*");
} else {
  say("This page receives models from VisualPDE: press its Research button, then Open in hub.");
}

function becomeHub() {
  const channel = new BroadcastChannel(CHANNEL);
  channel.onmessage = ({ data }) => data?.type === "token" && enter(data.token);
  channel.postMessage({ type: "wantToken" });
  // A tab opened from the hub starts with a copy of its storage, so may already have the token.
  enter(sessionStorage.getItem(TOKEN_KEY));
  setTimeout(
    () =>
      say(
        "The hub isn't open in this browser. Open VisualPDE Research again, " +
          "and this model will be waiting in the editor.",
      ),
    1000,
  );
}

// A tab left over from an earlier hub offers a token that no longer works.
async function enter(token) {
  if (!token) return;
  const { ok } = await fetch("/api/state", { headers: { "X-Hub-Token": token } });
  if (!ok) return;
  sessionStorage.setItem(TOKEN_KEY, token);
  location.replace("/");
}
