// The hub's page: settings, new runs, progress and the results viewer (docs/decisions/0006-hub.md).
import { getColours } from "./colourmaps.js";
import { marked } from "./marked/marked.esm.js";
import { CHANNEL, MAX_AGE, WAITING } from "./handoff.js";

// The import page always opens at 127.0.0.1, and storage and channels are per origin.
if (location.hostname === "localhost") {
  location.replace(location.href.replace("//localhost:", "//127.0.0.1:"));
  await new Promise(() => {}); // until the page goes
}

// The token arrives in the address's fragment, which browsers never send to a server, and is
// kept for this tab only (docs/decisions/0006-hub.md).
const token =
  new URLSearchParams(location.hash.slice(1)).get("token") ??
  sessionStorage.getItem("hub-token");
if (token) sessionStorage.setItem("hub-token", token);
history.replaceState(null, "", location.pathname);
const $ = (id) => document.getElementById(id);

// The browser's schemes, which take a time step (docs/decisions/0007).
const FIXED_STEP = ["forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4"];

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
  for (const section of ["settings", "new-run", "run", "help"])
    $(section).hidden = section !== id;
}

// Settings

async function loadState() {
  state = await getJson("state");
  $("visualpde-link").href =
    `https://visualpde.com/sim/?research&hubPort=${location.port}`;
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
    return;
  }
  await takeImport();
}

// New runs

async function chooseSpec(file) {
  let source;
  try {
    source = JSON.parse(await file.text());
  } catch (error) {
    resetEditor();
    $("new-run-error").textContent =
      `${file.name} is not JSON: ${error.message}`;
    return;
  }
  await openEditor(source, {});
}

async function startRun() {
  $("new-run-error").textContent = "";
  const options = { backend: $("backend").value };
  const numbers = { tEnd: "t-end", spacing: "spacing" };
  if ($("method").value) options.method = $("method").value;
  if ($("grid-type").value) options.gridType = $("grid-type").value;
  if (FIXED_STEP.includes(options.method)) numbers.dt = "dt";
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

// The editor: a copy of a spec whose values and expressions can change, but not its structure

const SIDES = { 1: ["left", "right"], 2: ["left", "right", "bottom", "top"] };
const BOUNDARY_TYPES = ["periodic", "dirichlet", "neumann", "robin"];
let checking = 0; // the latest check, so that older answers are ignored
let checkTimer = null;

// Clear the editor, and make sure no check still under way can change it.
function resetEditor() {
  clearTimeout(checkTimer);
  checking++;
  spec = null;
  $("editor").hidden = true;
  $("start").disabled = true;
  $("equations").replaceChildren();
  $("spec-error").textContent = "";
  $("new-run-error").textContent = "";
}

async function openEditor(source, options) {
  resetEditor();
  show("new-run");
  try {
    spec = structuredClone(source);
    renderEditor();
  } catch {
    // The file is not a spec the editor can lay out: let the server say why.
    const errors = await postCheck(source).then(
      (result) => result.errors.map((e) => e.message),
      (error) => [error.message],
    );
    spec = null;
    $("new-run-error").textContent =
      errors.join("\n") || "This file is not a VisualPDE Research spec.";
    return;
  }
  $("spec-title").textContent = spec.title ?? "Untitled";
  $("backend").value = options.backend ?? $("backend").value;
  $("t-end").value = options.tEnd ?? spec.time?.end ?? "";
  $("spacing").value = options.spacing ?? spec.discretisation?.spacing ?? "";
  $("method").value = options.method ?? "";
  $("grid-type").value = options.gridType ?? "";
  $("dt").value = options.dt ?? spec.provenance?.web?.dt ?? "";
  $("dt-label").hidden = !FIXED_STEP.includes($("method").value);
  $("editor").hidden = false;
  checkSpec();
}

function renderEditor() {
  const parameters = Object.entries(spec.parameters ?? {});
  $("parameters").replaceChildren(
    ...parameters.map(([name, p]) => parameterField(name, p)),
  );
  if (parameters.length === 0) $("parameters").textContent = "None.";
  const substitutions = Object.entries(spec.substitutions ?? {});
  $("substitutions-part").hidden = substitutions.length === 0;
  $("substitutions").replaceChildren(
    ...substitutions.map(([name]) => field(name, ["substitutions", name])),
  );
  $("species-fields").replaceChildren(...spec.species.map(speciesCard));
  const names = spec.species.map((s) => s.name);
  $("diffusion").style.gridTemplateColumns = `repeat(${names.length}, 1fr)`;
  $("diffusion").replaceChildren(
    ...spec.diffusion.flatMap((row, i) =>
      row.map((entry, j) => {
        const cell = document.createElement("div");
        const label = `${names[i]} from ${names[j]}`;
        const paths = Array.isArray(entry)
          ? entry.map((_, k) => ["diffusion", i, j, k])
          : [["diffusion", i, j]];
        cell.append(
          ...paths.map((path, k) =>
            field(paths.length > 1 ? `${label} (${"xyz"[k]})` : label, path),
          ),
        );
        return cell;
      }),
    ),
  );
}

function parameterField(name, parameter) {
  const row = field(name, ["parameters", name, "value"]);
  const range = parameter.range;
  const numeric = (x) => x != null && Number.isFinite(Number(x));
  // A slider would replace an expression with a number, so only numbers get one.
  if (range && [parameter.value, range.min, range.max].every(numeric)) {
    const slider = document.createElement("input");
    Object.assign(slider, {
      type: "range",
      min: range.min,
      max: range.max,
      step: range.step ?? (range.max - range.min) / 100,
      value: Number(parameter.value),
    });
    const text = row.querySelector("input");
    slider.addEventListener("input", () => {
      text.value = slider.value;
      text.dispatchEvent(new Event("input"));
    });
    text.addEventListener("input", () => {
      if (Number.isFinite(Number(text.value))) slider.value = text.value;
    });
    text.after(slider);
  }
  return row;
}

function speciesCard(species, i) {
  const card = document.createElement("div");
  card.className = "species-card";
  const heading = document.createElement("h4");
  heading.textContent =
    species.kind === "algebraic" ? `${species.name} (algebraic)` : species.name;
  card.append(
    heading,
    field("Reaction", ["species", i, "reaction"]),
    field("Initial condition", ["species", i, "initialCondition"]),
    field("Timescale", ["species", i, "timescale"], "1"),
    ...(SIDES[spec.domain.dimension] ?? []).map((side) =>
      boundaryField(species, i, side),
    ),
  );
  return card;
}

function boundaryField(species, i, side) {
  const path = ["species", i, "boundaryConditions", side, "value"];
  const row = field(`${side[0].toUpperCase()}${side.slice(1)} boundary`, path);
  const condition = species.boundaryConditions[side];
  const kind = document.createElement("select");
  const types = BOUNDARY_TYPES.includes(condition.type)
    ? BOUNDARY_TYPES
    : [...BOUNDARY_TYPES, condition.type];
  kind.append(...types.map((t) => new Option(t, t)));
  kind.value = condition.type;
  const value = row.querySelector("input");
  value.hidden = condition.type === "periodic";
  kind.addEventListener("change", () => {
    condition.type = kind.value;
    value.hidden = kind.value === "periodic";
    if (value.hidden) {
      delete condition.value;
      value.value = "";
    } else if (condition.value == null) {
      condition.value = value.value = "0";
    }
    checkSpec();
  });
  value.before(kind);
  return row;
}

// A labelled text input bound to the spec at path, with a place for its error.
function field(label, path, fallback = "") {
  const row = document.createElement("div");
  row.className = "field";
  const name = document.createElement("span");
  name.textContent = label;
  const input = document.createElement("input");
  input.type = "text";
  input.spellcheck = false;
  input.dataset.path = path.join(".");
  input.value = valueAt(path) ?? fallback;
  input.addEventListener("input", () => {
    setAt(path, input.value);
    checkSpec();
  });
  const error = document.createElement("span");
  error.className = "field-error error";
  error.dataset.for = path.join(".");
  row.append(name, input, error);
  return row;
}

function valueAt(path) {
  return path.reduce((node, key) => node?.[key], spec);
}

function setAt(path, value) {
  const parent = valueAt(path.slice(0, -1));
  parent[path.at(-1)] = value;
}

async function postCheck(source) {
  return (
    await api("check", { method: "POST", body: { spec: source } })
  ).json();
}

function checkSpec() {
  $("start").disabled = true;
  clearTimeout(checkTimer);
  const ticket = ++checking;
  checkTimer = setTimeout(async () => {
    let result;
    try {
      result = await postCheck(spec);
    } catch (error) {
      if (ticket === checking) $("spec-error").textContent = error.message;
      return;
    }
    if (ticket !== checking) return;
    for (const element of document.querySelectorAll("#editor .field-error")) {
      element.textContent = "";
    }
    for (const input of document.querySelectorAll("#editor input.invalid")) {
      input.classList.remove("invalid");
    }
    const general = [];
    for (const { path, message } of result.errors) {
      const place =
        path && document.querySelector(`[data-for="${CSS.escape(path)}"]`);
      if (place) {
        place.textContent = message;
        document
          .querySelector(`[data-path="${path}"]`)
          .classList.add("invalid");
      } else {
        general.push(message);
      }
    }
    $("spec-error").textContent = general.join("\n");
    $("start").disabled = result.errors.length > 0;
    const equation = result.tex ? await typeset(result.tex) : "";
    if (ticket === checking) $("equations").replaceChildren(equation);
  }, 300);
}

// MathJax is loaded on first use, with VisualPDE's macros.
let mathjax = null;

function loadMathJax() {
  window.MathJax = {
    tex: {
      macros: {
        pd: ["\\frac{\\partial #1}{\\partial #2}", 2],
        vnabla: "\\boldsymbol{\\nabla}",
      },
      inlineMath: [["$", "$"]],
    },
    svg: { fontCache: "local" }, // each equation is converted on its own
    startup: { typeset: false },
  };
  const script = document.createElement("script");
  script.src = "/mathjax/tex-svg.js";
  document.head.append(script);
  return new Promise((resolve, reject) => {
    script.onerror = () => reject(new Error("MathJax could not be loaded."));
    script.onload = async () => {
      await window.MathJax.startup.promise;
      // The styles that typesetting a page would add, which hide the copy for screen readers.
      document.head.append(window.MathJax.svgStylesheet());
      resolve();
    };
  });
}

// The typeset equations, or a note saying why there are none.
async function typeset(tex) {
  mathjax ??= loadMathJax();
  try {
    await mathjax;
  } catch (error) {
    mathjax = null; // try again next time
    return error.message;
  }
  return window.MathJax.tex2svgPromise(tex, { display: true });
}

// Help: Markdown pages in /help, which are also readable in the repository.

const HELP = {
  "getting-started": "Getting started",
  backends: "Finding the backends",
  numerics: "Numerical choices",
  troubleshooting: "Troubleshooting",
};

let helpShown = 0; // the latest page asked for, so that older ones are ignored

async function openHelp(page) {
  show("help");
  $("help-pages").replaceChildren(
    ...Object.entries(HELP).map(([name, title]) => {
      const button = document.createElement("button");
      button.textContent = title;
      button.classList.toggle("primary", name === page);
      button.addEventListener("click", () => openHelp(name));
      return button;
    }),
  );
  const ticket = ++helpShown;
  const response = await fetch(`/help/${page}.md`);
  const text = response.ok
    ? await response.text()
    : `There is no help page called ${page}.`;
  if (ticket !== helpShown) return; // another page was chosen meanwhile
  // Markdown would read the underscores and asterisks in maths as emphasis, so set the maths
  // aside, marked by private-use characters that no page contains. Code is left alone.
  const maths = [];
  const markdown = text.replace(/(`+)[\s\S]*?\1|\$[^$\n]+\$/g, (m, code) =>
    code ? m : `\uE000${maths.push(m) - 1}\uE001`,
  );
  const body = $("help-body");
  if (window.MathJax?.typesetClear) window.MathJax.typesetClear([body]);
  // The pages are part of the hub itself, so their HTML is trusted.
  body.innerHTML = marked
    .parse(markdown)
    // Keep punctuation on the same line as the maths before it.
    .replace(
      /\uE000(\d+)\uE001([,.;:)]?)/g,
      (_, i, after) =>
        `<span class="nowrap">${escapeHtml(maths[i])}${after}</span>`,
    );
  for (const link of body.querySelectorAll("a[href]")) {
    const href = link.getAttribute("href");
    if (/^[a-z]+:/i.test(href)) {
      Object.assign(link, { target: "_blank", rel: "noopener" });
    } else if (href.endsWith(".md")) {
      link.addEventListener("click", (event) => {
        event.preventDefault();
        openHelp(href.slice(0, -3));
      });
    }
  }
  window.scrollTo(0, 0);
  mathjax ??= loadMathJax();
  await mathjax.then(
    () => window.MathJax.typesetPromise([body]),
    () => {},
  );
}

function escapeHtml(text) {
  const span = document.createElement("span");
  span.textContent = text;
  return span.innerHTML;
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
  resetConvergence();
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
  // Spacings come from node coordinates, so round away their last digits.
  const shown = (v) => (typeof v === "number" ? Number(v.toPrecision(6)) : v);
  const used = ["method", "gridType", "spacing", "rtol", "atol", "dt"]
    .filter((key) => key in attributes)
    .map(
      (key) =>
        `${key === "gridType" ? "grid" : key} ${[].concat(attributes[key]).map(shown).join(" × ")}`,
    );
  $("numerics").textContent =
    `Solved by the ${attributes.backend} backend ${attributes.backendVersion} ` +
    `with ${used.join(", ")} in ${attributes.wallTime.toFixed(2)} s.`;
  $("viewer").hidden = false;
  showConvergence(name);
  document.querySelector(".colourbar").hidden = outline.axes.length === 1;
  drawColourbar();
  await draw();
}

// Convergence checks (ADR 0007)

let convergenceTimer = null;
let convergenceRequest = 0; // only the latest request may update the page

function resetConvergence() {
  clearTimeout(convergenceTimer);
  convergenceRequest++;
  $("check-convergence").hidden = true;
  $("check-convergence").disabled = false;
  $("convergence-table").hidden = true;
  $("convergence-state").textContent = "";
}

async function showConvergence(name, start = false) {
  resetConvergence();
  const request = convergenceRequest;
  let check;
  try {
    const path = `runs/${encodeURIComponent(name)}/convergence`;
    check = await (await api(path, start ? { method: "POST" } : {})).json();
  } catch (error) {
    if (request !== convergenceRequest) return;
    $("check-convergence").hidden = false;
    $("convergence-state").textContent = error.message;
    return;
  }
  if (request !== convergenceRequest) return;
  const button = $("check-convergence");
  button.textContent = "Check convergence";
  if (!check) {
    button.hidden = false;
    return;
  }
  refreshRuns(); // the check's runs are listed with the others
  const unfinished = check.runs.filter((run) => run.state !== "done");
  const active = (run) => ["starting", "running"].includes(run.state);
  if (check.comparison) {
    $("convergence-table").hidden = false;
    renderConvergence(check.comparison);
  } else if (unfinished.some(active)) {
    $("convergence-state").textContent =
      `Checking convergence: ${unfinished.map(describeState).join("; ")}.`;
    convergenceTimer = setTimeout(() => showConvergence(name), 1000);
  } else {
    // Retrying restarts only the runs that stopped.
    button.textContent = "Retry the convergence check";
    button.hidden = false;
    $("convergence-state").textContent =
      "The convergence check stopped before its runs finished. Open them from the list to see why.";
  }
}

function renderConvergence({ spacings, differences, orders }) {
  const names = Object.keys(differences);
  const cell = (tag, text) => {
    const element = document.createElement(tag);
    element.textContent = text;
    return element;
  };
  const row = (tag, texts) => {
    const tr = document.createElement("tr");
    tr.append(...texts.map((text) => cell(tag, text)));
    return tr;
  };
  const shown = (v, digits) => (v == null ? "–" : v.toPrecision(digits));
  const header = ["Spacing", ...names.flatMap((n) => [`Change in ${n}`, "Order"])];
  const body = spacings.map((h, k) => [
    shown(h, 4),
    ...names.flatMap((n) => [
      k === 0 ? "" : shown(differences[n][k - 1], 3),
      k < 2 ? "" : shown(orders[n][k - 2], 3),
    ]),
  ]);
  $("convergence-table").replaceChildren(
    row("th", header),
    ...body.map((texts) => row("td", texts)),
  );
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
$("help-button").addEventListener("click", () => openHelp("getting-started"));
for (const link of document.querySelectorAll("[data-help]")) {
  link.addEventListener("click", (event) => {
    event.preventDefault();
    openHelp(link.dataset.help);
  });
}
$("save-settings").addEventListener("click", saveSettings);
$("new-run-button").addEventListener("click", () => {
  resetEditor();
  $("spec-file").value = "";
  $("spec-title").textContent =
    "Choose a spec exported from VisualPDE, or edit a run you have made.";
  show("new-run");
});
$("edit-run").addEventListener("click", async () => {
  const run = await getJson(`runs/${encodeURIComponent(current)}`);
  openEditor(run.spec, run.options);
});
$("spec-file").addEventListener(
  "change",
  (e) => e.target.files[0] && chooseSpec(e.target.files[0]),
);
$("method").addEventListener(
  "change",
  () => ($("dt-label").hidden = !FIXED_STEP.includes($("method").value)),
);
$("start").addEventListener("click", startRun);
$("cancel").addEventListener("click", async () => {
  await api(`runs/${encodeURIComponent(current)}/cancel`, { method: "POST" });
  await openRun(current);
});
$("check-convergence").addEventListener("click", () => {
  $("check-convergence").disabled = true;
  showConvergence(current, true);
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

// Models sent from VisualPDE by the import page, which has no token of its own (import.js).
const imports = new BroadcastChannel(CHANNEL);
imports.onmessage = (event) => event.data?.type === "waiting" && takeImport();

// The lock lets only one hub tab take a model, however many are open.
function takeImport() {
  if (state.needsSetup) return;
  return navigator.locks.request(WAITING, async () => {
    const waiting = JSON.parse(localStorage.getItem(WAITING));
    localStorage.removeItem(WAITING);
    if (!waiting || Date.now() - waiting.savedAt > MAX_AGE) return;
    const title = (s) => s.title ?? "the untitled model";
    const opened =
      spec === null ||
      confirm(
        `Open ${title(waiting.spec)} from VisualPDE in place of ${title(spec)}?`,
      );
    imports.postMessage({ type: "taken", opened });
    if (opened) await openEditor(waiting.spec, {});
  });
}
await takeImport();
