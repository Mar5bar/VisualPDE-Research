// The hub's page: settings, new runs, progress and the results viewer (docs/decisions/0006-hub.md).
import { getColours } from "./colourmaps.js";

// The token arrives in the address's fragment, which browsers never send to a server, and is
// kept for this tab only (docs/decisions/0006-hub.md).
const token =
  new URLSearchParams(location.hash.slice(1)).get("token") ??
  sessionStorage.getItem("hub-token");
if (token) sessionStorage.setItem("hub-token", token);
history.replaceState(null, "", location.pathname);
const $ = (id) => document.getElementById(id);

let state = null; // from /api/state
let spec = null; // the spec chosen for a new run
let current = null; // the name of the run on show
let events = null; // the EventSource for that run

async function api(path, { method = "GET", body } = {}) {
  const response = await fetch(`/api/${path}`, {
    method,
    headers: { "X-Hub-Token": token, "Content-Type": "application/json" },
    body: body === undefined ? undefined : JSON.stringify(body),
  });
  if (!response.ok) {
    const { error } = await response
      .json()
      .catch(() => ({ error: response.statusText }));
    throw new Error(error);
  }
  return response;
}

const getJson = async (path) => (await api(path)).json();

function show(id) {
  for (const section of ["settings", "new-run", "run"])
    $(section).hidden = section !== id;
}

// Settings

async function loadState() {
  state = await getJson("state");
  $("workspace").textContent = state.workspace;
  $("workspace-input").value = state.workspace;
  $("matlab-input").value = state.settings.matlab ?? "";
  const found = Object.entries(state.backends)
    .map(([name, path]) => `${name}: ${path ?? "not found"}`)
    .join("\n");
  $("backends").textContent = found;
  $("backends").style.whiteSpace = "pre-line";
  $("backend").replaceChildren(
    ...Object.entries(state.backends).map(([name, path]) => {
      const option = new Option(path ? name : `${name} (not found)`, name);
      option.disabled = !path;
      return option;
    }),
  );
}

async function saveSettings() {
  $("settings-error").textContent = "";
  try {
    await api("settings", {
      method: "POST",
      body: {
        workspace: $("workspace-input").value,
        matlab: $("matlab-input").value || null,
      },
    });
    await loadState();
    $("settings-intro").hidden = true;
    await refreshRuns();
    show("new-run");
  } catch (error) {
    $("settings-error").textContent = error.message;
  }
}

// New runs

async function chooseSpec(file) {
  $("new-run-error").textContent = "";
  try {
    spec = JSON.parse(await file.text());
  } catch (error) {
    spec = null;
    $("new-run-error").textContent =
      `${file.name} is not JSON: ${error.message}`;
  }
  $("start").disabled = spec === null;
  if (spec === null) return;
  $("spec-title").textContent = spec.title ?? file.name;
  $("t-end").value = spec.time?.end ?? "";
  $("spacing").value = spec.discretisation?.spacing ?? "";
  $("dt").value = spec.provenance?.web?.dt ?? "";
}

async function startRun() {
  $("new-run-error").textContent = "";
  const options = { backend: $("backend").value };
  const numbers = { tEnd: "t-end", spacing: "spacing" };
  if ($("method").value) options.method = $("method").value;
  if (options.method === "forwardEuler") numbers.dt = "dt";
  for (const [key, id] of Object.entries(numbers)) {
    if ($(id).value !== "") options[key] = Number($(id).value);
  }
  try {
    const { name } = await (
      await api("runs", { method: "POST", body: { spec, options } })
    ).json();
    await refreshRuns();
    await openRun(name);
  } catch (error) {
    $("new-run-error").textContent = error.message;
  }
}

// The list of runs

async function refreshRuns() {
  const runs = await getJson("runs");
  $("runs").replaceChildren(
    ...runs.map((run) => {
      const item = document.createElement("li");
      item.dataset.name = run.name;
      item.classList.toggle("selected", run.name === current);
      const title = document.createElement("div");
      title.textContent = run.title;
      const meta = document.createElement("div");
      meta.className = "meta";
      meta.textContent = `${run.backend} · ${describeState(run)} · ${run.name.slice(0, 17)}`;
      item.append(title, meta);
      item.addEventListener("click", () => openRun(run.name));
      return item;
    }),
  );
}

function describeState(run) {
  if (run.state === "running" && run.progress?.fraction != null) {
    return `running, ${Math.round(100 * run.progress.fraction)}%`;
  }
  return run.state;
}

// One run

async function openRun(name) {
  current = name;
  events?.close();
  show("run");
  $("viewer").hidden = true;
  $("log-details").open = false;
  const run = await getJson(`runs/${encodeURIComponent(name)}`);
  if (current !== name) return; // another run was chosen meanwhile
  $("run-title").textContent = run.title;
  const options = Object.entries(run.options)
    .map(([key, value]) => `${key} ${value}`)
    .join(", ");
  $("run-details").textContent = `${run.name} · ${options}`;
  updateRun(run);
  refreshRuns();
  if (run.state === "starting" || run.state === "running") {
    events = new EventSource(
      `/api/runs/${encodeURIComponent(name)}/events?token=${token}`,
    );
    const source = events;
    source.onmessage = (message) => {
      if (current !== name) return source.close();
      const summary = JSON.parse(message.data);
      updateRun(summary);
      refreshRuns();
      if (!["starting", "running"].includes(summary.state)) {
        source.close();
        if (summary.state === "done") showResult(name, run);
      }
    };
  } else if (run.state === "done") {
    await showResult(name, run);
  }
}

function updateRun(run) {
  const fraction = run.state === "done" ? 1 : (run.progress?.fraction ?? 0);
  $("progress-bar").style.width = `${100 * fraction}%`;
  const t = run.progress?.t;
  $("run-state").textContent =
    describeState(run) + (t != null ? ` (t = ${t.toPrecision(4)})` : "");
  $("cancel").hidden = !["starting", "running"].includes(run.state);
  $("run-error").textContent = run.error ?? "";
  if (run.state === "failed" || run.state === "cancelled") loadLog(run.name);
}

async function loadLog(name) {
  $("log").textContent = await (
    await api(`runs/${encodeURIComponent(name)}/log`)
  ).text();
}

// The viewer

const viewer = { name: null, outline: null, frames: new Map(), colours: null };

async function showResult(name, run) {
  stopPlaying();
  const outline = await getJson(`runs/${encodeURIComponent(name)}/result`);
  if (current !== name) return;
  const outputs = run.spec.outputs ?? {};
  Object.assign(viewer, {
    name,
    outline,
    plot: outputs.plot,
    range: run.colourRange,
    frames: new Map(),
    colours: colourTable(outputs.colourmap, outputs.flipColourmap),
  });
  const names = outline.species;
  $("species").replaceChildren(...names.map((n) => new Option(n, n)));
  $("species").value = names.includes(outputs.plot) ? outputs.plot : names[0];
  $("time").max = outline.t.length - 1;
  $("time").value = outline.t.length - 1;
  const { attributes } = outline;
  const used = ["method", "spacing", "rtol", "atol", "dt"]
    .filter((key) => key in attributes)
    .map((key) => `${key} ${[].concat(attributes[key]).join(" × ")}`);
  $("numerics").textContent =
    `Solved by the ${attributes.backend} backend ${attributes.backendVersion} ` +
    `with ${used.join(", ")} in ${attributes.wallTime.toFixed(2)} s.`;
  $("viewer").hidden = false;
  document.querySelector(".colourbar").hidden = outline.axes.length === 1;
  drawColourbar();
  await draw();
}

function colourTable(name, flip) {
  let stops = getColours(name ?? "turbo");
  if (stops.length === 0) stops = getColours("turbo");
  if (flip) stops = stops.reverse().map(([r, g, b, a]) => [r, g, b, 1 - a]);
  // Interpolated as in VisualPDE's display shader.
  const table = new Uint8ClampedArray(256 * 3);
  for (let i = 0; i < 256; i++) {
    const v = i / 255;
    let colour = stops[0];
    if (v > stops[stops.length - 1][3]) colour = stops[stops.length - 1];
    for (let k = 0; k < stops.length - 1; k++) {
      const [lo, hi] = [stops[k], stops[k + 1]];
      if (v > lo[3] && v <= hi[3]) {
        const a = (v - lo[3]) / (hi[3] - lo[3]);
        colour = [0, 1, 2].map((c) => lo[c] + a * (hi[c] - lo[c]));
      }
    }
    for (let c = 0; c < 3; c++) table[3 * i + c] = 255 * colour[c];
  }
  return table;
}

// The spec's range applies to the plotted species. Otherwise the range fits each frame, as the
// web's automatic colour range does.
function colourRange(species, values) {
  if (Array.isArray(viewer.range) && species === viewer.plot)
    return viewer.range;
  let [lo, hi] = [Infinity, -Infinity];
  for (const v of values) {
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  return Number.isFinite(lo) ? [lo, hi] : [0, 1];
}

async function frame(species, index) {
  const { name, frames } = viewer; // a later run must not receive this run's frames
  const key = `${species}/${index}`;
  if (!frames.has(key)) {
    const path =
      `runs/${encodeURIComponent(name)}/frame` +
      `?species=${encodeURIComponent(species)}&index=${index}`;
    frames.set(key, new Float32Array(await (await api(path)).arrayBuffer()));
  }
  return frames.get(key);
}

async function draw() {
  const { name } = viewer;
  const species = $("species").value;
  const index = Number($("time").value);
  const values = await frame(species, index);
  if (viewer.name !== name) return;
  const [lo, hi] = colourRange(species, values);
  $("colour-min").textContent = lo.toPrecision(3);
  $("colour-max").textContent = hi.toPrecision(3);
  $("time-label").textContent = `t = ${viewer.outline.t[index].toPrecision(4)}`;
  if (viewer.outline.axes.length === 1) drawLine(values, lo, hi);
  else drawField(values, lo, hi);
}

function drawField(values, lo, hi) {
  const [x, y] = viewer.outline.axes;
  const canvas = $("plot");
  canvas.width = x.length;
  canvas.height = y.length;
  canvas.style.aspectRatio = `${x.at(-1) - x[0]} / ${y.at(-1) - y[0]}`;
  canvas.style.imageRendering = "auto";
  const context = canvas.getContext("2d");
  const image = context.createImageData(x.length, y.length);
  // As in VisualPDE's shader: a range of zero width shows the middle colour, and min > max
  // reverses the map.
  const scale = hi !== lo ? 255 / (hi - lo) : 0;
  const offset = hi !== lo ? 0 : 127.5;
  for (let j = 0; j < y.length; j++) {
    const row = y.length - 1 - j; // y increases upwards
    for (let i = 0; i < x.length; i++) {
      const value = values[j * x.length + i];
      const pixel = 4 * (row * x.length + i);
      if (!Number.isFinite(value)) {
        image.data[pixel + 3] = 0;
        continue;
      }
      const c =
        3 *
        Math.round(Math.min(255, Math.max(0, offset + (value - lo) * scale)));
      image.data.set(viewer.colours.subarray(c, c + 3), pixel);
      image.data[pixel + 3] = 255;
    }
  }
  context.putImageData(image, 0, 0);
}

function drawLine(values, lo, hi) {
  const [x] = viewer.outline.axes;
  const canvas = $("plot");
  const ratio = window.devicePixelRatio || 1;
  canvas.style.aspectRatio = "2 / 1";
  canvas.width = canvas.clientWidth * ratio;
  canvas.height = (canvas.clientWidth / 2) * ratio;
  const context = canvas.getContext("2d");
  const style = getComputedStyle(document.body);
  const pad = 10 * ratio;
  const px = (v) =>
    pad + ((v - x[0]) / (x.at(-1) - x[0])) * (canvas.width - 2 * pad);
  const span = hi !== lo ? hi - lo : 1;
  const py = (v) =>
    canvas.height - pad - ((v - lo) / span) * (canvas.height - 2 * pad);
  context.clearRect(0, 0, canvas.width, canvas.height);
  context.lineWidth = 2 * ratio;
  context.strokeStyle = style.getPropertyValue("--button-color");
  context.beginPath();
  values.forEach((v, i) =>
    i ? context.lineTo(px(x[i]), py(v)) : context.moveTo(px(x[i]), py(v)),
  );
  context.stroke();
  context.fillStyle = style.getPropertyValue("--soft-text-color");
  context.font = `${12 * ratio}px system-ui, sans-serif`;
  context.fillText(hi.toPrecision(3), pad, pad + 12 * ratio);
  context.fillText(lo.toPrecision(3), pad, canvas.height - pad - 4 * ratio);
}

function drawColourbar() {
  const canvas = $("colourbar");
  canvas.width = 256;
  canvas.height = 1;
  const context = canvas.getContext("2d");
  const image = context.createImageData(256, 1);
  for (let i = 0; i < 256; i++) {
    image.data.set(viewer.colours.subarray(3 * i, 3 * i + 3), 4 * i);
    image.data[4 * i + 3] = 255;
  }
  context.putImageData(image, 0, 0);
}

let playing = false;

function stopPlaying() {
  playing = false;
  $("play").textContent = "Play";
}

async function play() {
  if (Number($("time").value) === viewer.outline.t.length - 1)
    $("time").value = 0;
  playing = true;
  $("play").textContent = "Pause";
  // Each frame is drawn before the next is requested, so frames never arrive out of order.
  while (playing) {
    const next = Number($("time").value) + 1;
    if (next >= viewer.outline.t.length) return stopPlaying();
    $("time").value = next;
    await Promise.all([draw(), new Promise((done) => setTimeout(done, 100))]);
  }
}

// Wiring

$("settings-button").addEventListener("click", () => show("settings"));
$("save-settings").addEventListener("click", saveSettings);
$("new-run-button").addEventListener("click", () => show("new-run"));
$("spec-file").addEventListener(
  "change",
  (e) => e.target.files[0] && chooseSpec(e.target.files[0]),
);
$("method").addEventListener(
  "change",
  () => ($("dt-label").hidden = $("method").value !== "forwardEuler"),
);
$("start").addEventListener("click", startRun);
$("cancel").addEventListener("click", async () => {
  await api(`runs/${encodeURIComponent(current)}/cancel`, { method: "POST" });
  await openRun(current);
});
$("species").addEventListener("change", () => {
  drawColourbar();
  draw();
});
$("time").addEventListener("input", draw);
$("play").addEventListener("click", () => (playing ? stopPlaying() : play()));
$("log-details").addEventListener(
  "toggle",
  () => $("log-details").open && loadLog(current),
);

if (!token) {
  document.querySelector("main").textContent =
    "Open the hub from the address that the visualpde-research hub command printed.";
  throw new Error("No hub token");
}
await loadState();
await refreshRuns();
if (state.needsSetup) {
  $("settings-intro").hidden = false;
  show("settings");
} else {
  show("new-run");
}
