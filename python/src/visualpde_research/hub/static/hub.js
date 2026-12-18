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
const fromAddress = new URLSearchParams(location.hash.slice(1)).get("token");
const token = fromAddress ?? sessionStorage.getItem("hub-token");
if (token) sessionStorage.setItem("hub-token", token);
// Otherwise the fragment names the view to open (show), so that reloading keeps it.
const startAt = fromAddress ? "" : location.hash.slice(1);
history.replaceState(null, "", location.pathname);
const $ = (id) => document.getElementById(id);

const BACKEND_NAMES = { python: "Python", matlab: "MATLAB", julia: "Julia" };

// The browser's schemes, which take a time step (docs/decisions/0007).
const FIXED_STEP = ["forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4"];

let state = null; // from /api/state
let spec = null; // the spec chosen for a new run
let carried = {}; // a rerun's options that the editor doesn't show, kept as they were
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

// Each view, and the header link that opens it, if any.
const VIEWS = {
  settings: "settings-button",
  "new-run": "new-run-button",
  help: "help-button",
  run: null,
};

// Show a view, and record it in the address so that Back and reloading return to it. Opening
// the view an address names replaces that address, so that Back never adds to the history.
function show(id, address = id, replace = false) {
  if (location.hash.slice(1) !== address) {
    history[replace ? "replaceState" : "pushState"](null, "", `#${address}`);
  }
  if (id !== "run") {
    current = null;
    events?.close();
    stopPlaying();
    resetConvergence();
    for (const link of $("runs").querySelectorAll(".selected")) {
      link.classList.remove("selected");
    }
  }
  for (const [section, link] of Object.entries(VIEWS)) {
    $(section).hidden = section !== id;
    if (!link) continue;
    if (section === id) $(link).setAttribute("aria-current", "page");
    else $(link).removeAttribute("aria-current");
  }
  window.scrollTo(0, 0);
}

// Settings

async function loadState() {
  state = await getJson("state");
  // The query shows the Simulator's export buttons, and tells it where this hub is.
  const simulator = `https://visualpde.com/sim/?research&hubPort=${location.port}`;
  $("visualpde-link").href = $("simulator-link").href = simulator;
  $("workspace").textContent = state.workspace;
  $("workspace-input").value = state.workspace;
  $("matlab-input").value = state.settings.matlab ?? "";
  $("backends").replaceChildren(
    ...Object.entries(state.backends).map(([name, path]) => {
      const item = document.createElement("li");
      const label = document.createElement("span");
      label.className = "name";
      label.textContent = BACKEND_NAMES[name] ?? name;
      const where = document.createElement("span");
      where.className = path ? "where" : "where missing";
      where.textContent = path ?? "Not found";
      item.append(label, where);
      return item;
    }),
  );
  $("backend").replaceChildren(
    ...Object.entries(state.backends).map(([name, path]) => {
      const label = BACKEND_NAMES[name] ?? name;
      const option = new Option(path ? label : `${label} (not found)`, name);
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

// The run's options, and what is wrong with the numbers given, marking their fields.
function runOptions() {
  const options = { ...carried, backend: $("backend").value };
  if ($("method").value) options.method = $("method").value;
  if ($("grid-type").value) options.gridType = $("grid-type").value;
  const fields = { tEnd: "t-end", spacing: "spacing" };
  if (FIXED_STEP.includes(options.method)) fields.dt = "dt";
  const start = Number(spec.time?.start ?? 0);
  const problems = [];
  for (const [key, id] of Object.entries(fields)) {
    const input = $(id);
    const name = input.closest("label").firstChild.textContent.trim();
    const value = input.value === "" ? null : Number(input.value);
    let problem = null;
    if (input.validity.badInput) problem = `${name} must be a number.`;
    else if (value === null && key === "tEnd" && spec.time?.end == null) {
      problem = "This model runs until stopped in the browser, so give it an end time.";
    } else if (value !== null && key === "tEnd" && !(value > start)) {
      problem = `End time must be after the start time, ${start}.`;
    } else if (value !== null && key !== "tEnd" && !(value > 0)) {
      problem = `${name} must be positive.`;
    }
    input.classList.toggle("invalid", problem !== null);
    if (problem) problems.push(problem);
    else if (value !== null) options[key] = value;
  }
  return { options, problems };
}

async function startRun() {
  const { options, problems } = runOptions();
  $("start-error").textContent = problems.join("\n");
  if (problems.length) return;
  $("start").disabled = true; // until the run is made, so a double click makes one run
  try {
    const { name } = await (
      await api("runs", { method: "POST", body: { spec, options } })
    ).json();
    resetEditor();
    await refreshRuns();
    await openRun(name);
  } catch (error) {
    $("start-error").textContent = error.message;
    $("start").disabled = false;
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
  $("dropzone").classList.remove("compact");
  $("start").disabled = true;
  $("equations").replaceChildren();
  $("spec-error").textContent = "";
  $("start-error").textContent = "";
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
  $("dropzone").classList.add("compact");
  $("backend").value = options.backend ?? $("backend").value;
  $("t-end").value = options.tEnd ?? spec.time?.end ?? "";
  $("t-end").placeholder = spec.time?.end == null ? "Required" : "";
  $("spacing").value = options.spacing ?? spec.discretisation?.spacing ?? "";
  // Without a method, the backends use the spec's hint, then RK45 (docs/decisions/0008).
  const method = spec.solver?.method ?? "RK45";
  $("method-default").textContent = `${method} (default)`;
  choose($("method"), options.method === method ? "" : options.method);
  choose($("grid-type"), options.gridType === "vertex" ? "" : options.gridType);
  $("dt").value = options.dt ?? spec.solver?.dt ?? spec.provenance?.web?.dt ?? "";
  $("dt-label").hidden = !FIXED_STEP.includes($("method").value);
  for (const id of ["t-end", "spacing", "dt"]) $(id).classList.remove("invalid");
  const shown = ["backend", "tEnd", "spacing", "method", "gridType", "dt"];
  carried = Object.fromEntries(Object.entries(options).filter(([k]) => !shown.includes(k)));
  $("editor").hidden = false;
  checkSpec();
}

// Select a value, adding it to the menu if a rerun used one the menu doesn't offer.
function choose(select, value = "") {
  for (const option of select.querySelectorAll("[data-added]")) option.remove();
  if (![...select.options].some((option) => option.value === value)) {
    const option = new Option(value, value);
    option.dataset.added = "";
    select.append(option);
  }
  select.value = value;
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
  $("diffusion").style.gridTemplateColumns = `repeat(${names.length}, minmax(0, 1fr))`;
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
  const boundaries = document.createElement("div");
  boundaries.className = "boundaries";
  const sides = document.createElement("div");
  sides.className = "boundaries-heading";
  sides.textContent = "Boundary conditions";
  boundaries.append(
    sides,
    ...(SIDES[spec.domain.dimension] ?? []).map((side) =>
      boundaryField(species, i, side),
    ),
  );
  card.append(
    heading,
    field("Reaction", ["species", i, "reaction"]),
    field("Initial condition", ["species", i, "initialCondition"]),
    field("Timescale", ["species", i, "timescale"], "1"),
    boundaries,
  );
  return card;
}

function boundaryField(species, i, side) {
  const path = ["species", i, "boundaryConditions", side, "value"];
  const row = field(`${side[0].toUpperCase()}${side.slice(1)}`, path);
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
    const count = result.errors.length;
    $("start").disabled = count > 0;
    const problems = count === 1 ? "problem" : `${count} problems`;
    $("start-error").textContent = count ? `Fix the ${problems} marked above.` : "";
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

async function openHelp(page, replace = false) {
  show("help", `help/${page}`, replace);
  $("help-pages").replaceChildren(
    ...Object.entries(HELP).map(([name, title]) => {
      const button = document.createElement("button");
      button.textContent = title;
      if (name === page) button.setAttribute("aria-current", "page");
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
  // The list is rebuilt during runs, several times a second, so keep the keyboard's place in it.
  const focused = document.activeElement?.closest("#runs a")?.dataset.name;
  $("runs").replaceChildren(
    ...runs.map((run) => {
      const link = document.createElement("a");
      link.href = `#run/${run.name}`;
      link.dataset.name = run.name;
      link.classList.toggle("selected", run.name === current);
      const title = document.createElement("div");
      title.className = "title";
      title.textContent = run.title;
      const meta = document.createElement("div");
      meta.className = "meta";
      const badge = document.createElement("span");
      badge.className = `state state-${run.state}`;
      badge.textContent = describeState(run);
      meta.append(
        badge,
        ` · ${BACKEND_NAMES[run.backend] ?? run.backend} · ${started(run.name)}`,
      );
      link.append(title, meta);
      link.addEventListener("click", (event) => {
        event.preventDefault();
        openRun(run.name);
      });
      const item = document.createElement("li");
      item.append(link);
      return item;
    }),
  );
  if (focused) $("runs").querySelector(`[data-name="${focused}"]`)?.focus();
  $("runs-empty").hidden = runs.length > 0;
}

// When a run started, from its folder's name (Runs.create in runs.py).
function started(name) {
  const [, y, mo, d, h, mi] =
    name.match(/^(\d{4})-(\d\d)-(\d\d)_(\d\d)(\d\d)/) ?? [];
  if (!y) return name;
  const date = new Date(y, mo - 1, d, h, mi);
  const today = new Date().toDateString() === date.toDateString();
  const time = { hour: "2-digit", minute: "2-digit" };
  return today
    ? date.toLocaleTimeString([], time)
    : date.toLocaleString([], { day: "numeric", month: "short", year: "numeric", ...time });
}

// The run options worth showing, in words.
const OPTION_NAMES = {
  method: "method",
  gridType: "grid",
  spacing: "spacing",
  tEnd: "end time",
  dt: "time step",
  rtol: "rtol",
  atol: "atol",
};

const STATE_NAMES = {
  new: "Not started",
  starting: "Starting",
  running: "Running",
  done: "Finished",
  failed: "Failed",
  cancelled: "Cancelled",
};

function describeOption(key, value) {
  if (key === "method") return METHOD_NAMES[value] ?? value;
  if (key === "gridType") return value === "web" ? "the browser's grid" : `${value} grid`;
  return `${OPTION_NAMES[key]} ${value}`;
}

function describeState(run) {
  const fraction = run.progress?.fraction;
  if (run.state !== "running" || fraction == null) return STATE_NAMES[run.state] ?? run.state;
  // Tenths of a percent near the start, so that slow progress still shows.
  return `Running, ${(100 * fraction).toFixed(fraction < 0.1 ? 1 : 0)}%`;
}

// The state, and the time reached.
function describeProgress(run) {
  const t = run.progress?.t;
  return describeState(run) + (t != null ? ` (t = ${t.toPrecision(4)})` : "");
}

// One run

async function openRun(name, replace = false) {
  current = name;
  events?.close();
  stopPlaying();
  resetConvergence();
  show("run", `run/${name}`, replace);
  $("viewer").hidden = true;
  $("log-details").open = false;
  for (const id of ["run-title", "run-details", "run-state", "run-error", "log"]) {
    $(id).textContent = "";
  }
  $("run-state").className = "";
  $("cancel").hidden = true;
  document.querySelector(".progress").hidden = true;
  let run;
  try {
    run = await getJson(`runs/${encodeURIComponent(name)}`);
  } catch (error) {
    if (current !== name) return;
    show("new-run", "new-run", true);
    $("new-run-error").textContent = "That run no longer exists.";
    return;
  }
  if (current !== name) return; // another run was chosen meanwhile
  $("run-title").textContent = run.title;
  const options = Object.entries(run.options)
    .filter(([key]) => key in OPTION_NAMES)
    .map(([key, value]) => describeOption(key, value));
  $("run-details").textContent = [
    BACKEND_NAMES[run.options.backend] ?? run.options.backend,
    `started ${started(name)}`,
    ...options,
  ].join(" · ");
  $("run-details").title = `Folder: ${name}`;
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
  $("run-state").className = `state state-${run.state}`;
  $("run-state").textContent = describeProgress(run);
  const active = ["starting", "running"].includes(run.state);
  $("cancel").hidden = !active;
  document.querySelector(".progress").hidden = !active;
  $("run-error").textContent = run.error ?? "";
  if (run.state === "failed" || run.state === "cancelled") loadLog(run.name);
}

async function loadLog(name) {
  const log = await (await api(`runs/${encodeURIComponent(name)}/log`)).text();
  $("log").textContent = log || "The backend printed nothing.";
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
  $("numerics").textContent = describeNumerics(outline.attributes);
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

// The check's runs after the first, at these fractions of its spacing (REFINEMENTS in runs.py).
const REFINED = ["Half the spacing", "A quarter of the spacing"];

// Polling replaces what is shown only once the answer arrives, so the panel doesn't flicker.
async function showConvergence(name, start = false) {
  clearTimeout(convergenceTimer);
  const request = ++convergenceRequest;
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
  button.disabled = false;
  button.hidden = check !== null;
  $("convergence-table").hidden = !check?.comparison;
  $("convergence-state").textContent = "";
  if (!check) return;
  refreshRuns(); // the check's runs are listed with the others
  const active = (run) => ["starting", "running"].includes(run.state);
  if (check.comparison) {
    renderConvergence(check.comparison);
  } else if (check.runs.some(active)) {
    $("convergence-state").textContent = check.runs
      .slice(1)
      .map((run, i) => `${REFINED[i]}: ${describeProgress(run)}.`)
      .join("\n");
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

// The numerical choices a result records, in words.
function describeNumerics(attributes) {
  // Spacings come from node coordinates, so round away their last digits.
  const shown = (v) => Number(v.toPrecision(6));
  const spacings = [].concat(attributes.spacing ?? []).map(shown);
  const parts = [
    METHOD_NAMES[attributes.method] ?? attributes.method,
    attributes.gridType === "web" ? "the browser's grid" : "a vertex-centred grid",
    spacings.length
      ? `spacing ${new Set(spacings).size === 1 ? spacings[0] : spacings.join(" × ")}`
      : null,
    attributes.dt != null ? `time step ${shown(attributes.dt)}` : null,
    attributes.rtol != null ? `rtol ${attributes.rtol}` : null,
    attributes.atol != null ? `atol ${attributes.atol}` : null,
  ].filter(Boolean);
  const backend = BACKEND_NAMES[attributes.backend] ?? attributes.backend;
  return (
    `Solved in ${attributes.wallTime.toFixed(1)} s by the ${backend} backend ` +
    `${attributes.backendVersion}, with ${parts.join(", ")}.`
  );
}

const METHOD_NAMES = {
  forwardEuler: "forward Euler",
  adamsBashforth2: "Adams–Bashforth 2",
  midpoint: "the midpoint method",
  rungeKutta4: "Runge–Kutta 4",
};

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
  $("viewer").style.setProperty("--aspect", (x.at(-1) - x[0]) / (y.at(-1) - y[0]));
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
  $("viewer").style.setProperty("--aspect", 2);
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
  context.strokeStyle = style.getPropertyValue("--link-color");
  context.beginPath();
  values.forEach((v, i) =>
    i ? context.lineTo(px(x[i]), py(v)) : context.moveTo(px(x[i]), py(v)),
  );
  context.stroke();
  context.fillStyle = style.getPropertyValue("--soft-text-color");
  context.font = `${12 * ratio}px ${style.fontFamily}`;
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
  show("new-run");
});
// The logo opens the editor as it was left, without reloading the page and losing it.
document.querySelector(".site-title").addEventListener("click", (event) => {
  event.preventDefault();
  show("new-run");
});
// A file dropped beside the drop zone would otherwise replace the hub with the file. Text
// can still be dropped into the fields.
for (const type of ["dragover", "drop"]) {
  window.addEventListener(type, (event) => {
    if (event.dataTransfer.types.includes("Files")) event.preventDefault();
  });
}
// Models can be dropped on the drop zone, as well as chosen.
for (const type of ["dragenter", "dragover"]) {
  $("dropzone").addEventListener(type, (event) => {
    event.preventDefault();
    $("dropzone").classList.add("dragging");
  });
}
// Moving onto the drop zone's own text also counts as leaving it.
$("dropzone").addEventListener("dragleave", (event) => {
  if (!$("dropzone").contains(event.relatedTarget)) {
    $("dropzone").classList.remove("dragging");
  }
});
$("dropzone").addEventListener("drop", (event) => {
  event.preventDefault();
  $("dropzone").classList.remove("dragging");
  const file = event.dataTransfer.files[0];
  if (file) chooseSpec(file);
});
$("example-link").addEventListener("click", async (event) => {
  event.preventDefault(); // "#" would change the view
  openEditor(await (await fetch("/examples/gray-scott.json")).json(), {});
});
$("edit-run").addEventListener("click", async () => {
  const run = await getJson(`runs/${encodeURIComponent(current)}`);
  openEditor(run.spec, run.options);
});
$("spec-file").addEventListener("change", (event) => {
  const file = event.target.files[0];
  event.target.value = ""; // so that choosing the same file again is noticed
  if (file) chooseSpec(file);
});
$("method").addEventListener(
  "change",
  () => ($("dt-label").hidden = !FIXED_STEP.includes($("method").value)),
);
$("start").addEventListener("click", startRun);
for (const id of ["t-end", "spacing", "dt"]) {
  $(id).addEventListener("input", () => $(id).classList.remove("invalid"));
}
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
// Open the view an address names: run/<name>, help/<page>, settings or new-run.
function route(address) {
  const [view, ...rest] = address.split("/");
  const detail = rest.join("/");
  if (view === "run" && detail) openRun(detail, true);
  else if (view === "help" && detail in HELP) openHelp(detail, true);
  else if (view === "settings") show("settings", "settings", true);
  else show("new-run", "new-run", true);
}

await loadState();
await refreshRuns();
if (state.needsSetup) {
  $("settings-intro").hidden = false;
  show("settings", "settings", true);
} else {
  route(startAt);
}
window.addEventListener("popstate", () => route(location.hash.slice(1)));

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
