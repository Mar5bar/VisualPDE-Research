// The hub's page: settings, new runs, progress and the results viewer (docs/decisions/0006-hub.md).
import { getColours } from "./colourmaps.js";
import {
  drawConvergence,
  drawDifference,
  drawField,
  drawLine,
  drawLineDifference,
  drawPoints,
  interpolate,
} from "./plots.js";
import { drawFigure, extension, recordFrames } from "./figures.js";
import { marked } from "./marked/marked.esm.js";
import { CHANNEL, HUB_WINDOW, TOKEN_KEY, WAITING, receive, take } from "./handoff.js";
import { describeSweep, sweepPanels } from "./sweeps.js";
import { timePanel } from "./timecheck.js";
import { compareVersions, formatAdvice, latestVersion } from "./updates.js";

// The import page always opens at 127.0.0.1, and storage and channels are per origin.
if (location.hostname === "localhost") {
  location.replace(location.href.replace("//localhost:", "//127.0.0.1:"));
  await new Promise(() => {}); // until the page goes
}

// The token arrives in the address's fragment, which browsers never send to a server, and is
// kept for this tab only (docs/decisions/0006-hub.md).
const fromAddress = new URLSearchParams(location.hash.slice(1)).get("token");
const token = fromAddress ?? sessionStorage.getItem(TOKEN_KEY);
if (token) sessionStorage.setItem(TOKEN_KEY, token);
// Otherwise the fragment names the view to open (show), so that reloading keeps it.
const startAt = fromAddress ? "" : location.hash.slice(1);
history.replaceState(null, "", location.pathname);
const $ = (id) => document.getElementById(id);

const BACKEND_NAMES = { python: "Python", matlab: "MATLAB", julia: "Julia" };

// The browser's schemes, which take a time step (docs/decisions/0007).
const FIXED_STEP = ["forwardEuler", "adamsBashforth2", "midpoint", "rungeKutta4"];

const takesSteps = (method) => FIXED_STEP.includes(method) || method === "symplectic";

// What each method does and when it suits, in brief, with a page to read more.
const WIKIPEDIA = "https://en.wikipedia.org/wiki/";
const SPACES = {
  finiteDifference: {
    name: "Finite differences",
    about:
      "find derivatives from neighbouring grid points. They suit every model, including those with sharp edges or masks. Halving the spacing makes the error about four times smaller.",
    more: "Finite_difference_method",
  },
  spectral: {
    name: "Spectral methods",
    about:
      "write the solution as a sum of waves, whose derivatives are known exactly. For smooth solutions they are far more accurate on the same grid. Avoid them if the solution has sharp edges or fronts.",
    more: "Spectral_method",
  },
};
const METHODS = {
  RK45: {
    name: "RK45",
    about:
      "steps forward using only values it already has, and picks each step's size to meet the tolerances. A good first choice for most models. It slows down on fine grids or with fast diffusion, which force it to take tiny steps.",
    more: "Dormand–Prince_method",
  },
  BDF: {
    name: "BDF",
    about:
      "solves an equation for the solution at the end of each step, so it can take long steps where RK45 can't. Each step costs much more, especially in 2D. Try it if RK45 is very slow.",
    more: "Backward_differentiation_formula",
  },
  ETDRK4: {
    name: "ETDRK4",
    about:
      "solves the diffusion exactly and steps forward only the rest, so fast diffusion doesn't force it to take tiny steps. It picks each step's size to meet the tolerances. Often much the fastest choice when diffusion is fast or the grid is fine.",
    more: "Exponential_integrator",
  },
  symplectic: {
    name: "The symplectic method",
    about:
      "keeps a wave's energy, or a quantum particle's total probability, within a fixed small range however long the run, where other methods let it drift. It takes fixed steps, which it can choose itself. Use it for long runs of models that conserve such a quantity, and check it with Over time below the result.",
    more: "Symplectic_integrator",
  },
  forwardEuler: {
    name: "Forward Euler",
    about:
      "follows the current rate of change for one fixed time step. It is simple but not very accurate, and blows up if the time step is too large. Use it to match the website, or for models with white noise.",
    more: "Euler_method",
  },
  adamsBashforth2: {
    name: "Adams–Bashforth 2",
    about:
      "uses the rates of change at the last two steps, so it is more accurate than forward Euler at about the same cost. It needs a small time step to be stable. Use it to match the website.",
    more: "Linear_multistep_method",
  },
  midpoint: {
    name: "The midpoint method",
    about:
      "takes a trial half step, then uses the rate of change there for the whole step. It is more accurate than forward Euler, at twice the cost. Use it to match the website.",
    more: "Midpoint_method",
  },
  rungeKutta4: {
    name: "Runge–Kutta 4",
    about:
      "combines four estimates of the rate of change in each fixed time step, so it is very accurate while the step is small enough to be stable. Use it to match the website; RK45 is similar, but chooses its own steps.",
    more: "Runge–Kutta_methods",
  },
};

let state = null; // from /api/state
let spec = null; // the spec chosen for a new run
let needs = null; // what the spec needs besides its expressions, from /api/check
let bounds = null; // the ends of each side of the spec's domain, from /api/check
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

const sweeps = sweepPanels({
  api,
  getJson,
  duration,
  colourTable,
  started: async (name) => {
    await refreshRuns();
    await openRun(name);
  },
});

const timeCheck = timePanel({
  api,
  getJson,
  setProse: (element, text) => setProse(element, text), // defined further down
  texNumber,
  duration,
  describeProgress,
  stopped: (run) => stoppedRun(run),
  refreshRuns,
});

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
    sweeps.reset();
  timeCheck.reset();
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
  // The query shows the Simulator's Research button, and tells it where this hub is. The links have
  // rel="opener", so that the Simulator can send models back to this tab.
  const simulator = `https://visualpde.com/sim/?research&hubPort=${location.port}`;
  $("visualpde-link").href = $("simulator-link").href = simulator;
  $("workspace").textContent = state.workspace;
  $("workspace-input").value = state.workspace;
  $("matlab-input").value = state.settings.matlab ?? "";
  $("julia-input").value = state.settings.julia ?? "";
  $("updates-input").checked = state.settings.updates !== "off";
  $("version").textContent = `This is version ${state.version}.`;
  $("update-command").textContent = state.updateCommand;
  $("update-where").textContent =
    `${howToRun(state.updateCommand)} Your runs and settings are kept.`;
  const uninstall = state.uninstallCommand;
  $("uninstall-command").textContent = uninstall;
  $("uninstall-how").hidden = !uninstall;
  $("uninstall-where").textContent = uninstall
    ? `${howToRun(uninstall)} Your runs are kept, in ${state.workspace}.`
    : "The installer didn't make this copy, so remove it by deleting its folder. Check first that nothing you need is in it.";
  showNumba();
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

const howToRun = (command) =>
  `Close the hub, paste this into ${command.startsWith("powershell") ? "PowerShell" : "a terminal"} and press Enter.`;

function showNumba() {
  $("numba-status").textContent = state.numba
    ? "Numba is installed. The Python backend uses it to solve large problems faster."
    : "Numba is optional. It makes solving large problems about twice as fast, and takes about 150 MB.";
  $("install-numba").hidden = state.numba;
}

async function installNumba() {
  $("install-numba").disabled = true;
  $("numba-status").textContent = "Installing Numba. This can take a few minutes.";
  try {
    state = await (await api("numba", { method: "POST" })).json();
    showNumba();
  } catch (error) {
    $("numba-status").textContent = error.message;
  }
  $("install-numba").disabled = false;
}

// Show a message above every view, with how to update if that would help.
function showNotice(message, update, about) {
  $("notice").dataset.about = about;
  $("notice-message").textContent = message;
  $("copy-update").textContent = "Copy the command";
  $("notice-update").hidden = $("copy-update").hidden = !update;
  $("notice").hidden = false;
}

async function lookForUpdate() {
  if (state.needsSetup || state.settings.updates === "off") return;
  const latest = await latestVersion();
  // A notice about the model being opened matters more.
  if (compareVersions(latest, state.version) <= 0 || !$("notice").hidden) return;
  const message = `Version ${latest} of VisualPDE Research is available. You have ${state.version}.`;
  showNotice(message, true, "version");
}

// Say so if a model can't be read because its format is from another version.
async function explainFormat(source) {
  const advice = formatAdvice(source?.specVersion, state.specVersion);
  if (!advice) return;
  const { errors } = await postCheck(source);
  // An image that the user must choose isn't a fault in the model.
  if (errors.some(({ path }) => !path.startsWith("images."))) {
    showNotice(advice.message, advice.update, "model");
  }
}

async function saveSettings() {
  $("settings-error").textContent = "";
  try {
    await api("settings", {
      method: "POST",
      body: {
        workspace: $("workspace-input").value,
        matlab: $("matlab-input").value || null,
        julia: $("julia-input").value || null,
        updates: $("updates-input").checked ? null : "off",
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
  if ($("space").value) options.space = $("space").value;
  const fields = { tEnd: "t-end", spacing: "spacing" };
  if (takesSteps(solvingMethod())) fields.dt = "dt";
  else Object.assign(fields, { rtol: "rtol", atol: "atol" });
  const start = Number(spec.time?.start ?? 0);
  const problems = [];
  if (needs?.methods && !needs.methods.includes(solvingMethod())) {
    problems.push(`This model can't be solved with ${solvingMethod()}: choose another method.`);
  } else {
    for (const choice of [solvingMethod(), $("space").value]) {
      if (unavailable(choice)) problems.push(unavailable(choice));
    }
  }
  for (const [key, id] of Object.entries(fields)) {
    const input = $(id);
    const name = input.closest("label").firstChild.textContent.trim();
    const value = input.value === "" ? null : Number(input.value);
    let problem = null;
    if (input.validity.badInput) problem = `${name} must be a number.`;
    else if (value === null && key === "tEnd" && spec.time?.end == null) {
      problem = "This model runs until stopped in the browser, so give it an end time.";
    } else if (value === null && key === "dt" && !choosesStep() && !defaultStep()) {
      problem = `${name} is needed for this method.`;
    } else if (value !== null && key === "tEnd" && !(value > start)) {
      problem = `End time must be after the start time, ${start}.`;
    } else if (value !== null && key !== "tEnd" && !(value > 0)) {
      problem = `${name} must be positive.`;
    } else if (key === "rtol" && value !== null && !(value >= 1e-13 && value < 1)) {
      // Rounding hides anything smaller, and the solvers would quietly raise it.
      problem = `${name} must be at least 1e-13, and less than 1.`;
    }
    input.classList.toggle("invalid", problem !== null);
    if (problem) problems.push(problem);
    else if (value !== null) options[key] = value;
  }
  return { options, problems };
}

async function startRun() {
  if (restructuring) {
    const problem = await editing; // of a name being changed when the button was pressed
    if (problem) return ($("start-error").textContent = problem);
  }
  const { options, problems } = runOptions();
  $("start-error").textContent = problems.join("\n");
  if (problems.length) return;
  $("start").disabled = true; // until the run is made, so a double click makes one run
  for (const name of Object.keys(spec.images ?? {})) {
    if (!needs.images.includes(name)) delete spec.images[name];
  }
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

// The editor: a copy of a spec, whose structure the server changes (docs/decisions/0014)

const SIDES = { 1: ["left", "right"], 2: ["left", "right", "bottom", "top"] };
const BOUNDARY_TYPES = ["periodic", "dirichlet", "neumann", "robin", "ghost"];
const MASK_BOUNDARY_TYPES = ["dirichlet", "neumann", "robin"];
const NUMBERS = ["t-end", "spacing", "dt", "rtol", "atol"]; // the numerical fields
let checking = 0; // the latest check, so that older answers are ignored
let checkTimer = null;
let undone = []; // the specs that Redo returns to
let past = []; // and those that Undo does
let lastEdited = null; // the field last typed in, whose changes Undo takes together
let edits = 0; // how many changes there have been, to notice one made meanwhile
let editing = Promise.resolve(); // the changes of structure under way
let restructuring = 0; // and how many there are

// The images and saved state are large but never changed in place, so copies share them.
const copyOf = ({ images, initialState, ...rest }) => ({
  ...structuredClone(rest),
  ...(images && { images: { ...images } }),
  ...(initialState && { initialState }),
});

// Note the spec before a change to it, so that Undo can return to it.
function record(edited = null) {
  edits++;
  if (edited === null || edited !== lastEdited) past.push(copyOf(spec));
  lastEdited = edited;
  undone = [];
  spec._edited = true;
  showHistory();
}

function showHistory() {
  $("undo").disabled = past.length === 0;
  $("redo").disabled = undone.length === 0;
}

async function travel(redoing) {
  await editing; // so that a change under way is the one undone
  const [from, to] = redoing ? [undone, past] : [past, undone];
  if (from.length === 0) return;
  edits++;
  to.push(spec);
  spec = from.pop();
  lastEdited = null;
  showHistory();
  renderEditor();
  checkSpec();
}

// Make one change to the model's structure (hub/editing.py). Returns what is wrong with it, if
// anything.
function restructure(change) {
  const target = past; // replaced when another model is opened
  const result = editing.then(async () => {
    let changed;
    let before;
    do {
      before = edits;
      try {
        const response = await api("edit", { method: "POST", body: { spec, change } });
        changed = await response.json();
      } catch (error) {
        return error.message;
      }
      if (past !== target) return null;
    } while (edits !== before); // something was typed meanwhile
    record();
    spec = { ...changed, _edited: true };
    // Renaming keeps the layout, so the field that has the focus is in the same place.
    const fields = () => [...$("editor").querySelectorAll("input, select, button")];
    const focused = fields().indexOf(document.activeElement);
    renderEditor();
    if (change.action === "rename" && focused >= 0) fields()[focused].focus();
    checkSpec();
    return null;
  });
  editing = result;
  restructuring++;
  result.finally(() => restructuring--);
  return result;
}

async function restructureOrSay(change) {
  const problem = await restructure(change);
  if (!problem) return true;
  // The menu that asked for the change goes back to what the model has.
  renderEditor();
  $("spec-error").textContent = problem;
  $("spec-error").scrollIntoView({ block: "center" });
  return false;
}

async function addPart(kind) {
  if (!(await restructureOrSay({ action: "add", kind }))) return;
  const names = document.querySelectorAll(`.name-input[data-kind="${kind}"]`);
  names[names.length - 1].focus();
  names[names.length - 1].select();
}

function saveSpec() {
  const file = new Blob([JSON.stringify(spec, null, 2)], { type: "application/json" });
  download(file, `${fileName(spec.title?.trim() || "model")}.json`);
}

const fileName = (text) => text.replace(/[^\w-]+/g, "-");

function download(file, name) {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(file);
  link.download = name;
  link.click();
  // Some browsers start the download only after this function returns.
  setTimeout(() => URL.revokeObjectURL(link.href), 60000);
}

// Clear the editor, and make sure no check still under way can change it.
function resetEditor() {
  clearTimeout(checkTimer);
  checking++;
  spec = null;
  needs = null;
  bounds = null;
  [past, undone, lastEdited] = [[], [], null];
  showHistory();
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
  if ($("notice").dataset.about === "model") $("notice").hidden = true;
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
    await explainFormat(source);
    return;
  }
  $("dropzone").classList.add("compact");
  $("backend").value = options.backend ?? $("backend").value;
  $("t-end").value = options.tEnd ?? spec.time?.end ?? "";
  $("t-end").placeholder = spec.time?.end == null ? "Required" : "";
  $("spacing").value = options.spacing ?? spec.discretisation?.spacing ?? "";
  choose($("method"), options.method === defaultMethod() ? "" : options.method);
  choose($("grid-type"), options.gridType === "vertex" ? "" : options.gridType);
  choose($("space"), options.space === "finiteDifference" ? "" : options.space);
  $("dt").value = options.dt ?? (choosesStep() ? "" : defaultStep()) ?? "";
  for (const id of ["rtol", "atol"]) $(id).value = options[id] ?? spec.solver?.[id] ?? "";
  showNeeds();
  for (const id of NUMBERS) $(id).classList.remove("invalid");
  const shown = ["backend", "tEnd", "spacing", "method", "gridType", "space", "dt", "rtol", "atol"];
  carried = Object.fromEntries(Object.entries(options).filter(([k]) => !shown.includes(k)));
  $("editor").hidden = false;
  checkSpec();
  await explainFormat(source);
}

// Without a method, the backends use the spec's hint, then RK45 (docs/decisions/0008), or for a
// model that needs fixed steps, forward Euler (docs/decisions/0011) or RK4 if its equations use
// the time step (docs/decisions/0018).
const defaultMethod = () =>
  spec.solver?.method ?? (needs?.methods ? needs.methods[0] : "RK45");
const solvingMethod = () => $("method").value || defaultMethod();
const defaultStep = () => spec.solver?.dt ?? spec.provenance?.web?.dt;
// The symplectic method picks its time step to suit the model, so the website's isn't used.
const choosesStep = () => solvingMethod() === "symplectic";

// Why a method or a space can't solve the model with the other choices made, if it can't.
function unavailable(choice) {
  if (choice === "BDF" && $("space").value === "spectral") {
    return "BDF is too slow with spectral methods.";
  }
  if (choice === "spectral" && $("grid-type").value === "web") {
    return "Spectral methods need the vertex-centred grid.";
  }
  return needs?.unsuitable?.[choice] ?? null;
}

// Offer only the choices that suit the model and each other, and say why not the rest. A choice
// that stops suiting is kept, as a half-typed expression may be why, but a run can't start with it.
function showChoices() {
  const reasons = new Set();
  for (const id of ["space", "method"]) {
    for (const option of $(id).options) {
      const reason = unavailable(option.value);
      const excluded = id === "method" && needs?.methods && option.value;
      option.disabled = Boolean(reason || (excluded && !needs.methods.includes(option.value)));
      if (reason && !needs?.methods) reasons.add(reason);
    }
  }
  $("grid-type").querySelector('[value="web"]').disabled = $("space").value === "spectral";
  $("unsuitable").hidden = reasons.size === 0;
  $("unsuitable-reasons").replaceChildren(
    ...[...reasons].map((reason) => {
      const item = document.createElement("li");
      item.textContent = reason;
      return item;
    }),
  );
  showStepping();
}

// Show the fields for what the spec uses, and offer only the methods that can solve it.
function showNeeds() {
  const methods = needs?.methods;
  $("method-default").textContent = `${defaultMethod()} (default)`;
  showChoices();
  $("method-note").textContent = !methods
    ? ""
    : methods.length === 1
      ? "White noise is drawn afresh at every step, so this model needs forward Euler."
      : needs.usesStep
        ? "This model's equations use the time step, so it needs a fixed-step method. Its solution depends on the step you choose."
        : "This model's domain changes in time, so it needs a fixed-step method.";
  showUniform();
  $("random-part").hidden = !needs?.random;
  const images = needs?.images ?? [];
  $("images-part").hidden = images.length === 0;
  const shown = [...$("images").children].map((row) => row.dataset.image);
  if (images.join() !== shown.join()) $("images").replaceChildren(...images.map(imageField));
}

// Many of the website's models wait for a click before anything happens.
function showUniform() {
  const uniform = needs?.uniform;
  $("uniform").hidden = !uniform;
  if (!uniform) return;
  $("uniform-note").textContent =
    "⚠ This model starts the same everywhere, so " +
    (uniform.changes ? "it will stay the same everywhere. " : "nothing will happen. ") +
    "On VisualPDE you would click to disturb it. Here, change an initial condition.";
  $("add-bump").textContent = `Add a bump to ${spec.species[uniform.species].name}`;
}

function addBump() {
  const { species, value } = needs.uniform;
  const path = ["species", species, "initialCondition"];
  record();
  setAt(path, value);
  document.querySelector(`[data-path="${path.join(".")}"]`).value = value;
  checkSpec();
}

// Fixed-step methods take a time step, and adaptive ones tolerances.
function showStepping() {
  const fixed = takesSteps(solvingMethod());
  $("dt-label").hidden = !fixed;
  $("dt").placeholder = choosesStep() ? "chosen to suit" : "";
  for (const label of document.querySelectorAll(".tolerance")) label.hidden = fixed;
  describeChoice($("space-about"), SPACES, $("space").value || "finiteDifference");
  describeChoice($("method-about"), METHODS, solvingMethod());
  // Worth knowing for a model whose diffusion the exponential method can treat exactly.
  if (solvingMethod() === "RK45" && needs?.unsuitable && !unavailable("ETDRK4")) {
    $("method-about").append(
      " This model also suits ETDRK4: try it if the diffusion is fast or the grid is fine.",
    );
  }
  if (solvingMethod() === "RK45" && needs?.unsuitable && !unavailable("symplectic")) {
    $("method-about").append(
      " This model also suits the symplectic method: try it if the model conserves an energy and the run is long.",
    );
  }
}

// Say what a numerical choice does and when it suits, with a link to read more, or why it can't
// be used.
function describeChoice(element, choices, chosen) {
  const problem = unavailable(chosen);
  element.classList.toggle("error", problem !== null);
  if (problem) return (element.textContent = `${problem} Choose another.`);
  element.replaceChildren();
  const choice = choices[chosen];
  if (!choice) return;
  const name = document.createElement("strong");
  name.textContent = choice.name;
  const more = document.createElement("a");
  Object.assign(more, { href: WIKIPEDIA + choice.more, target: "_blank", rel: "noopener" });
  more.textContent = "Read more on Wikipedia";
  element.append(name, ` ${choice.about} `, more, ".");
}

// The domain in maths, from the ends of its sides: its size, then its coordinates.
function describeDomain(sides, masked) {
  const lengths = sides.map(([lo, hi]) => texNumber(hi - lo, 6));
  const ends = sides.map(
    ([lo, hi], d) => `$${texNumber(lo, 6)} \\le ${"xyz"[d]} \\le ${texNumber(hi, 6)}$`,
  );
  const shape = sides.length === 1 ? "An interval of length" : "A box of size";
  return (
    `${shape} $${lengths.join(" \\times ")}$, with ${ends.join(" and ")}` +
    (masked ? ", solved inside its mask." : ".")
  );
}

// The size of the domain, and of the grid that the chosen spacing gives (Grid in grid.py).
function showDomain() {
  $("domain-size").replaceChildren();
  $("domain-grid").replaceChildren();
  $("spacing").placeholder = "";
  if (!bounds) return;
  setProse($("domain-size"), describeDomain(bounds, spec.domain.shape === "mask"));
  const sides = bounds.map(([lo, hi]) => hi - lo);
  const usual = spec.discretisation?.spacing ?? Math.min(...sides) / 100;
  $("spacing").placeholder = `${Number(usual.toPrecision(4))} (default)`;
  const h = $("spacing").value === "" ? usual : Number($("spacing").value);
  if (!(h > 0)) return;
  const web = $("grid-type").value === "web";
  const points = sides.map((L) =>
    web ? Math.floor(L / h) : Math.max(2, Math.floor(L / h + 0.5)) + 1,
  );
  const total = points.reduce((product, n) => product * n, 1);
  setProse(
    $("domain-grid"),
    `At spacing $${texNumber(h)}$, the grid has $${points.map(texCount).join(" \\times ")}$ points` +
      (points.length > 1 ? `, $${texCount(total)}$ in all.` : "."),
  );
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
  $("spec-title").value = spec.title ?? "Untitled";
  const parameters = Object.entries(spec.parameters ?? {});
  $("parameters").replaceChildren(
    ...parameters.map(([name, p]) => parameterField(name, p)),
  );
  const substitutions = Object.entries(spec.substitutions ?? {});
  $("substitutions-part").hidden = substitutions.length === 0;
  $("substitutions").replaceChildren(
    ...substitutions.map(([name]) =>
      named(field(name, ["substitutions", name]), "substitutions", name),
    ),
  );
  choose($("dimension"), String(spec.domain.dimension));
  $("shape").value = spec.domain.shape;
  $("bounds").replaceChildren(...spec.domain.bounds.map((_, d) => boundsField(d)));
  $("mask-part").hidden = spec.domain.shape !== "mask";
  $("mask").replaceChildren(
    ...(spec.domain.mask ? [field("Inside where positive", ["domain", "mask", "indicator"])] : []),
  );
  $("random").replaceChildren(seedField());
  $("images").replaceChildren();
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

// The two ends of the domain along an axis.
function boundsField(d) {
  const row = field(`${"xyz"[d]} from`, ["domain", "bounds", d, 0]);
  const to = field("to", ["domain", "bounds", d, 1]);
  row.querySelector("input").ariaLabel = `The lower end of ${"xyz"[d]}`;
  to.querySelector("input").ariaLabel = `The upper end of ${"xyz"[d]}`;
  row.className = "field bounds-field";
  row.querySelector("input").after(...[...to.children].slice(0, 2));
  row.append(to.lastChild);
  return row;
}

// Let a row's part of the model be renamed in place of its label, and removed.
function named(row, kind, name) {
  const input = document.createElement("input");
  Object.assign(input, { type: "text", className: "name-input", spellcheck: false, value: name });
  Object.assign(input, { ariaLabel: `The name of ${name}`, title: "Rename" });
  input.dataset.kind = kind;
  input.addEventListener("change", async () => {
    const problem = await restructure({ action: "rename", name, to: input.value.trim() });
    if (!problem) return;
    input.value = name;
    row.querySelector(".field-error").textContent = problem;
  });
  input.addEventListener("keydown", (event) => {
    if (event.key === "Enter") input.blur();
  });
  row.firstChild.replaceWith(input);
  const remove = document.createElement("button");
  Object.assign(remove, { className: "remove", textContent: "×", title: `Remove ${name}` });
  remove.ariaLabel = `Remove ${name}`;
  remove.addEventListener("click", async () => {
    if (await restructureOrSay({ action: "remove", name })) {
      document.querySelector(`.add[data-add="${kind}"]`)?.focus();
    }
  });
  row.querySelector(".field-error").before(remove);
  return row;
}

function parameterField(name, parameter) {
  const row = named(field(name, ["parameters", name, "value"]), "parameters", name);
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
    const text = row.querySelector("[data-path]");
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

function seedField() {
  const row = field("Seed", ["random", "seed"], "1");
  const input = row.querySelector("input");
  Object.assign(input, { type: "number", min: 1, step: 1 });
  const button = document.createElement("button");
  button.textContent = "New seed";
  button.addEventListener("click", () => {
    input.value = 1 + Math.floor(Math.random() * 999999);
    input.dispatchEvent(new Event("input"));
  });
  input.after(button);
  return row;
}

// An image that expressions use, which can be replaced by any the browser can read.
function imageField(name) {
  const path = `images.${name}`;
  const row = document.createElement("div");
  row.className = "field image-field";
  row.dataset.image = name;
  const label = document.createElement("span");
  label.textContent = name;
  const preview = document.createElement("img");
  preview.alt = `The image ${name}`;
  const input = document.createElement("input");
  Object.assign(input, { type: "file", accept: "image/*", ariaLabel: `Choose ${name}` });
  input.dataset.path = path;
  const error = document.createElement("span");
  error.className = "field-error error";
  error.dataset.for = path;
  const showPreview = () => {
    preview.hidden = !spec.images?.[name];
    if (!preview.hidden) preview.src = spec.images[name];
  };
  input.addEventListener("change", async () => {
    const [file] = input.files;
    if (!file) return;
    const target = spec;
    let uri;
    try {
      uri = await pngOf(file);
    } catch {
      error.textContent = `${file.name} isn't an image this browser can read.`;
      return;
    }
    if (spec !== target) return; // another model was opened meanwhile
    record();
    (spec.images ??= {})[name] = uri;
    showPreview();
    checkSpec();
  });
  showPreview();
  row.append(label, preview, input, error);
  return row;
}

// An image file as a PNG data URI, which every backend can read.
async function pngOf(file) {
  const image = new Image();
  image.src = URL.createObjectURL(file);
  try {
    await image.decode();
  } finally {
    URL.revokeObjectURL(image.src);
  }
  const canvas = document.createElement("canvas");
  [canvas.width, canvas.height] = [image.naturalWidth, image.naturalHeight];
  canvas.getContext("2d").drawImage(image, 0, 0);
  return canvas.toDataURL("image/png");
}

function speciesCard(species, i) {
  const card = document.createElement("div");
  card.className = "species-card";
  const heading = document.createElement("div");
  heading.className = "field species-heading";
  const kind = document.createElement("select");
  kind.ariaLabel = `The kind of equation for ${species.name}`;
  kind.append(
    new Option("Evolves in time", "dynamic"),
    new Option("Algebraic: no time derivative", "algebraic"),
  );
  kind.value = species.kind;
  kind.addEventListener("change", () =>
    restructureOrSay({ action: "setKind", name: species.name, kind: kind.value }),
  );
  const problem = document.createElement("span");
  problem.className = "field-error error";
  heading.append(document.createElement("span"), kind, problem);
  named(heading, "species", species.name);
  heading.querySelector(".remove").hidden = spec.species.length === 1;
  const boundaries = document.createElement("div");
  boundaries.className = "boundaries";
  const sides = document.createElement("div");
  sides.className = "boundaries-heading";
  const masked = spec.domain.shape === "mask";
  sides.textContent = masked
    ? "Boundary conditions, on the parts of the mask's edge that face each side. A Dirichlet condition is the same on all of them."
    : "Boundary conditions";
  boundaries.append(sides, ...boundaryGroups(species).map((group) => boundaryField(species, i, group)));
  card.append(
    heading,
    field("Reaction", ["species", i, "reaction"]),
    spec.initialState?.values[species.name]
      ? savedStart(species)
      : field("Initial condition", ["species", i, "initialCondition"]),
    field("Timescale", ["species", i, "timescale"], "1"),
    boundaries,
  );
  return card;
}

// A species that starts from the state saved on VisualPDE, in place of its initial condition.
function savedStart(species) {
  const row = document.createElement("div");
  row.className = "field";
  const label = document.createElement("span");
  label.textContent = "Initial condition";
  const about = document.createElement("span");
  about.textContent = "The state saved on VisualPDE ";
  const replace = document.createElement("button");
  replace.type = "button";
  replace.textContent = "Use an expression instead";
  replace.addEventListener("click", () => {
    record();
    const { [species.name]: _, ...values } = spec.initialState.values;
    if (Object.keys(values).length) spec.initialState = { ...spec.initialState, values };
    else delete spec.initialState;
    row.closest(".species-card").replaceWith(speciesCard(species, spec.species.indexOf(species)));
    checkSpec();
  });
  about.append(replace);
  row.append(label, about);
  return row;
}

// The sides that share a row: all of them for a mask's Dirichlet condition, unless they disagree,
// which the check reports.
function boundaryGroups(species) {
  const sides = SIDES[spec.domain.dimension] ?? [];
  const conditions = sides.map((side) => species.boundaryConditions[side]);
  const shared =
    spec.domain.shape === "mask" &&
    conditions.every((c) => c.type === "dirichlet" && c.value === conditions[0].value);
  return shared ? [sides] : sides.map((side) => [side]);
}

function boundaryField(species, i, group) {
  const [side] = group;
  const path = ["species", i, "boundaryConditions", side, "value"];
  const name = group.length > 1 ? "All sides" : `${side[0].toUpperCase()}${side.slice(1)}`;
  const row = field(name, path);
  const condition = species.boundaryConditions[side];
  const kind = document.createElement("select");
  const masked = spec.domain.shape === "mask";
  const allowed = masked ? MASK_BOUNDARY_TYPES : BOUNDARY_TYPES;
  const types = allowed.includes(condition.type) ? allowed : [...allowed, condition.type];
  kind.append(...types.map((t) => new Option(t, t)));
  kind.value = condition.type;
  const value = row.querySelector("input");
  value.hidden = condition.type === "periodic";
  const copyTo = (sides) => {
    for (const other of sides) species.boundaryConditions[other] = { ...condition };
  };
  value.addEventListener("input", () => copyTo(group.slice(1)));
  kind.addEventListener("change", () => {
    record();
    const wasDirichlet = condition.type === "dirichlet";
    condition.type = kind.value;
    if (masked && (wasDirichlet || kind.value === "dirichlet")) {
      condition.value ??= "0";
      copyTo(SIDES[spec.domain.dimension].filter((other) => other !== side));
      const redrawn = speciesCard(species, i);
      row.closest(".species-card").replaceWith(redrawn);
      redrawn.querySelector(".boundaries select").focus();
      checkSpec();
      return;
    }
    value.hidden = kind.value === "periodic";
    if (value.hidden) {
      delete condition.value;
      value.value = "";
    } else if (condition.value == null) {
      condition.value = value.value = "0";
    }
    checkSpec();
  });
  kind.ariaLabel = `The kind of ${group.length > 1 ? "boundary" : side} condition for ${species.name}`;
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
  input.ariaLabel = path[0] === "species" ? `${label} for ${spec.species[path[1]].name}` : label;
  input.value = valueAt(path) ?? fallback;
  input.addEventListener("input", () => {
    // An empty seed is sent as null, which the check reports.
    const number = input.value === "" ? null : Number(input.value);
    record(input.dataset.path);
    setAt(path, input.type === "number" ? number : input.value);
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
  const parent = path.slice(0, -1).reduce((node, key) => (node[key] ??= {}), spec);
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
    bounds = result.bounds ?? null;
    showDomain();
    if (result.needs) {
      // The methods aren't known while there are errors, so keep those last found.
      needs = { ...needs, ...result.needs };
      spec.features = needs.features;
      showNeeds();
    }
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

let mathsReady = false;

// MathJax, loaded once; a failed load is tried again next time.
function whenMaths() {
  mathjax ??= loadMathJax().then(() => {
    mathsReady = true;
  });
  return mathjax.catch((error) => {
    mathjax = null;
    throw error;
  });
}

// Inline maths, typeset at once if MathJax has loaded, and otherwise shown as TeX until it has.
function maths(tex) {
  const span = document.createElement("span");
  span.className = "maths";
  const typeset = () => span.replaceChildren(window.MathJax.tex2svg(tex, { display: false }));
  if (mathsReady) {
    typeset();
  } else {
    span.textContent = tex;
    whenMaths().then(typeset, () => {});
  }
  return span;
}

// Text with $...$ around its maths, as nodes. Only for text the hub writes: a user's title may
// contain dollars.
const prose = (text) => text.split(/\$([^$]+)\$/).map((part, i) => (i % 2 ? maths(part) : part));
const setProse = (element, text) => element.replaceChildren(...prose(text));

// MathJax's SVG for maths in a plot, or null without MathJax.
const plotMaths = (tex) =>
  mathsReady ? window.MathJax.tex2svg(tex, { display: false }).querySelector("svg") : null;

// A number in TeX: plain if moderate, otherwise in scientific notation. Trailing zeros are
// dropped unless `fixed`, as a table's columns keep them.
function texNumber(v, digits = 4, fixed = false) {
  if (v === 0) return "0";
  const k = Math.floor(Math.log10(Math.abs(v)));
  if (fixed && k >= -3 && k < digits) return v.toPrecision(digits);
  if (k >= -3 && k <= 4) return String(Number(v.toPrecision(digits)));
  const m = Number((v / 10 ** k).toPrecision(digits));
  return m === 1 ? `10^{${k}}` : `${m} \\times 10^{${k}}`;
}

// A count in TeX, with thousands separated by commas.
const texCount = (n) => n.toLocaleString("en-GB").replaceAll(",", "{,}");

// The typeset equations, or a note saying why there are none.
async function typeset(tex) {
  try {
    await whenMaths();
  } catch (error) {
    return error.message;
  }
  return window.MathJax.tex2svgPromise(tex, { display: true });
}

// Help: Markdown pages in /help, which are also readable in the repository.

const HELP = {
  "getting-started": "Getting started",
  backends: "Finding the backends",
  numerics: "Numerical choices",
  sweeps: "Sweeps and sensitivity",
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
  const markdown = text.replace(/(`+)[\s\S]*?\1|\$\$[\s\S]+?\$\$|\$[^$\n]+\$/g, (m, code) =>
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
        maths[i].startsWith("$$")
          ? escapeHtml(maths[i]) + after
          : `<span class="nowrap">${escapeHtml(maths[i])}${after}</span>`,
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
  await whenMaths().then(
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

let listed = []; // the runs last listed

async function refreshRuns() {
  const runs = await getJson("runs");
  listed = runs;
  // The list is rebuilt during runs, several times a second, so keep the keyboard's place in it.
  const focused = document.activeElement?.closest("#runs a")?.dataset.name;
  // The runs that check another are listed under it: its grids, coarsest first, then its time.
  const names = new Set(runs.map((run) => run.name));
  const checked = new Map();
  for (const run of runs.filter((run) => names.has(run.checkOf))) {
    checked.set(run.checkOf, [...(checked.get(run.checkOf) ?? []), run]);
  }
  $("runs").replaceChildren(
    ...runs
      .filter((run) => !names.has(run.checkOf))
      .map((run) => {
        const item = document.createElement("li");
        item.append(runLink(run, [run.title]));
        const check = checked.get(run.name);
        if (check) {
          const list = document.createElement("ul");
          list.className = "check-runs";
          list.setAttribute("aria-label", "Its checks");
          check.sort((a, b) => (a.level ?? Infinity) - (b.level ?? Infinity));
          for (const refined of check) {
            const child = document.createElement("li");
            child.append(runLink(
              refined,
              prose(refined.level === null ? "Error in time" : `Spacing $${levelName(refined.level)}$`),
            ));
            list.append(child);
          }
          item.append(list);
        }
        return item;
      }),
  );
  if (focused) $("runs").querySelector(`[data-name="${focused}"]`)?.focus();
  $("runs-empty").hidden = runs.length > 0;
}

function runLink(run, content) {
  const link = document.createElement("a");
  link.href = `#run/${run.name}`;
  link.dataset.name = run.name;
  link.classList.toggle("selected", run.name === current);
  const title = document.createElement("div");
  title.className = "title";
  title.append(...content);
  const meta = document.createElement("div");
  meta.className = "meta";
  const badge = document.createElement("span");
  badge.className = `state state-${run.state}`;
  badge.textContent = describeState(run);
  meta.append(badge);
  if (run.sweep) meta.append(` · ${describeSweep(run.sweep)}`);
  if (!run.checkOf) {
    meta.append(` · ${BACKEND_NAMES[run.backend] ?? run.backend} · ${started(run.name)}`);
  }
  link.append(title, meta);
  link.addEventListener("click", (event) => {
    event.preventDefault();
    openRun(run.name);
  });
  return link;
}

// A convergence check's spacing as a multiple of the run's own, h: 4h, 2h, h, h/2, ...
function levelName(level) {
  if (level === 0) return "h";
  return level < 0 ? `${2 ** -level}h` : `h/${2 ** level}`;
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

const lowerFirst = (text) => text[0].toLowerCase() + text.slice(1);

// The run options worth showing, in words.
const OPTION_NAMES = {
  method: "method",
  gridType: "grid",
  space: "derivatives",
  spacing: "spacing",
  tEnd: "end time",
  dt: "time step",
  rtol: "relative tolerance",
  atol: "absolute tolerance",
};

const STATE_NAMES = {
  new: "Not started",
  deleted: "Deleted",
  starting: "Starting",
  running: "Running",
  done: "Finished",
  failed: "Failed",
  cancelled: "Cancelled",
};

// An option in words, with $...$ around a number.
function describeOption(key, value) {
  if (key === "method") return METHOD_NAMES[value] ?? value;
  if (key === "gridType") return value === "web" ? "the browser's grid" : `${value} grid`;
  if (key === "space") return SPACES[value]?.name.toLowerCase() ?? value;
  const number = Number(value);
  return `${OPTION_NAMES[key]} ${Number.isFinite(number) ? `$${texNumber(number, 6)}$` : value}`;
}

function describeState(run) {
  const fraction = run.progress?.fraction;
  if (run.state === "done" && run.failed) return `Finished, but ${run.failed} failed`;
  if (run.state !== "running" || fraction == null) return STATE_NAMES[run.state] ?? run.state;
  // Tenths of a percent near the start, so that slow progress still shows.
  return `Running, ${(100 * fraction).toFixed(fraction < 0.1 ? 1 : 0)}%`;
}

// The state, and the time reached, with $...$ around the maths.
function describeProgress(run) {
  const { t, done, total } = run.progress ?? {};
  if (total != null) return `${describeState(run)} ($${texCount(done)}$ of $${texCount(total)}$ runs)`;
  return describeState(run) + (t != null ? ` ($t = ${texNumber(t)}$)` : "");
}

// One run

async function openRun(name, replace = false) {
  current = name;
  events?.close();
  stopPlaying();
  resetConvergence();
  sweeps.reset();
  timeCheck.reset();
  show("run", `run/${name}`, replace);
  $("viewer").hidden = true;
  $("log-details").open = false;
  for (const id of ["run-title", "run-details", "run-domain", "run-state", "run-error", "log"]) {
    $(id).textContent = "";
  }
  $("run-state").className = "";
  $("cancel").hidden = true;
  $("resume").hidden = true;
  $("delete-run").hidden = true;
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
  setProse($("run-details"), [
    BACKEND_NAMES[run.options.backend] ?? run.options.backend,
    ...(run.sweep ? [describeSweep(run.sweep)] : []),
    `started ${started(name)}`,
    ...options,
  ].join(" · "));
  $("run-details").title = `Folder: ${name}`;
  const masked = run.spec.domain.shape === "mask";
  if (run.bounds) setProse($("run-domain"), `Domain: ${lowerFirst(describeDomain(run.bounds, masked))}`);
  $("run-check").hidden = !run.checkOf;
  if (run.checkOf) {
    setProse(
      $("run-check-level"),
      run.level === null
        ? "This run checks the error in time of"
        : `A run at spacing $${levelName(run.level)}$ for the convergence check of`,
    );
    $("run-check-of").href = `#run/${run.checkOf}`;
    $("run-check-of").textContent = `the run started ${started(run.checkOf)}`;
    $("run-check-of").onclick = (event) => {
      event.preventDefault();
      openRun(run.checkOf);
    };
  }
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
        if (summary.state === "done") showOutcome(name, run);
      }
    };
  } else if (run.state === "done") {
    await showOutcome(name, run);
  }
}

const showOutcome = (name, run) => (run.sweep ? sweeps.show(name, run) : showResult(name, run));

function updateRun(run) {
  const fraction = run.state === "done" ? 1 : (run.progress?.fraction ?? 0);
  $("progress-bar").style.width = `${100 * fraction}%`;
  $("run-state").className = `state state-${run.state}`;
  setProse($("run-state"), describeProgress(run));
  const active = ["starting", "running"].includes(run.state);
  $("cancel").hidden = !active;
  $("resume").hidden = !run.sweep || active || (run.state === "done" && !run.failed);
  $("delete-run").hidden = active;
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
    shownRange: null,
    colours: colourTable(outputs.colourmap, outputs.flipColourmap),
  });
  const choices = [...new Set([...outline.species, outputs.plot].filter(Boolean))];
  $("shown").replaceChildren(
    ...choices.map((n) => new Option(n, n)),
    new Option("an expression…", ""),
  );
  $("expression").hidden = true;
  $("expression").value = "";
  $("viewer-error").textContent = "";
  $("time").max = outline.t.length - 1;
  $("time").value = outline.t.length - 1;
  setProse($("numerics"), describeNumerics(outline.attributes));
  setProse($("resolution"), outline.tail === undefined ? "" : describeResolution(outline.tail));
  $("viewer").hidden = false;
  document.querySelector(".colourbar").hidden = outline.axes.length === 1;
  drawColourbar();
  // A model may plot an expression that the hub can't evaluate.
  if (!(outputs.plot && (await showField(outputs.plot))) && current === name) {
    await showField(outline.species[0]);
  }
  if (current === name && !run.checkOf) {
    showConvergence(name);
    timeCheck.setUp(name, outline.attributes);
    sweeps.setUp(name, run, outline.attributes.wallTime, state);
  }
}

// Convergence checks (ADR 0009)

let convergenceTimer = null;
let convergenceRequest = 0; // only the latest request may update the page
let check = null; // the run's check, as /convergence describes it
const snapshotOutlines = new Map(); // each check run's result outline, by run name
const snapshotFrames = new Map(); // and its frames, by run, species and index
let snapshotRequest = 0; // only the latest drawing may finish
let snapshotsShown = null; // what the snapshots last showed, so that polling redraws nothing

function resetConvergence() {
  clearTimeout(convergenceTimer);
  convergenceRequest++;
  check = null;
  snapshotOutlines.clear();
  snapshotFrames.clear();
  $("convergence").hidden = true;
  $("convergence-results").hidden = true;
  $("convergence-state").textContent = "";
  $("convergence-cost").textContent = "";
  $("convergence-snapshots").replaceChildren();
  $("differences").hidden = true;
  snapshotsShown = null;
}

const active = (run) => ["starting", "running"].includes(run.state);
const stoppedRun = (run) => run.state !== "done" && !active(run);

// Polling replaces what is shown only once the answer arrives, so the panel doesn't flicker.
// With levels, starts or extends the check first.
async function showConvergence(name, levels = null) {
  clearTimeout(convergenceTimer);
  const request = ++convergenceRequest;
  const first = check === null;
  let described;
  try {
    const path = `runs/${encodeURIComponent(name)}/convergence`;
    described = await (await api(path, levels ? { method: "POST", body: levels } : {})).json();
  } catch (error) {
    if (request !== convergenceRequest) return;
    $("convergence").hidden = false;
    $("check-convergence").disabled = false;
    $("convergence-state").textContent = error.message;
    return;
  }
  if (request !== convergenceRequest) return;
  check = described;
  $("convergence").hidden = false;
  $("convergence-setup").hidden = Boolean(check.refused);
  if (check.refused) {
    $("convergence-state").textContent = check.refused;
    return;
  }
  if (first || levels) chooseLevels();
  if (check.levels.length) refreshRuns(); // the check's runs are listed with the others
  const running = check.levels.some((level) => active(level.run));
  let state = "";
  if (running) {
    state = check.levels
      .filter((level) => level.level !== 0)
      .map((level) => `Spacing ${levelMaths(level)}: ${describeProgress(level.run)}.`)
      .join("\n");
  } else if (check.levels.some((level) => level.run.state === "deleted")) {
    state = "A run in this check was deleted. Restart the check to make it again.";
  } else if (check.levels.some((level) => stoppedRun(level.run))) {
    state =
      "The check stopped before its runs finished. Open them from the list to see why, or " +
      "restart the check.";
  }
  setProse($("convergence-state"), state);
  $("convergence-results").hidden = !check.comparison;
  if (check.comparison) renderComparison();
  estimateCost();
  drawSnapshots();
  if (running) convergenceTimer = setTimeout(() => showConvergence(name), 1000);
}

// A level's spacing, as maths: $h/2 = 0.25$.
const levelMaths = (level) => `$${levelName(level.level)} = ${texNumber(level.spacing)}$`;

// The level menus, set to the check's levels, or one coarser and one finer grid by default.
function chooseLevels() {
  const fill = (select, most) =>
    select.replaceChildren(...Array.from({ length: most + 1 }, (_, k) => new Option(k, k)));
  fill($("coarser"), check.coarsest);
  fill($("finer"), check.finest);
  const levels = check.levels.map((level) => level.level);
  const coarser = levels.length ? -levels[0] : Math.min(1, check.coarsest);
  $("coarser").value = coarser;
  $("finer").value = levels.length ? levels.at(-1) : 2 - coarser;
}

// Roughly how long the chosen runs not yet done will take, from this run's time: each halving
// multiplies the nodes by 2^d, and an explicit method's steps by 4, as stability requires.
function estimateCost() {
  if (!check || !viewer.outline) return;
  const [coarser, finer] = [Number($("coarser").value), Number($("finer").value)];
  const { attributes, axes } = viewer.outline;
  const done = new Set(check.levels.filter((l) => l.run.state === "done").map((l) => l.level));
  // These methods' steps aren't limited by the stability of diffusion.
  const implicit = ["BDF", "Radau", "ETDRK4"].includes(attributes.method);
  const nodes = 2 ** axes.length;
  let seconds = 0;
  for (let level = -coarser; level <= finer; level++) {
    // Coarser grids keep the run's step, so only their nodes shrink.
    const growth = level > 0 && !implicit ? 4 * nodes : nodes;
    if (!done.has(level)) seconds += attributes.wallTime * growth ** level;
  }
  const enough = coarser + finer >= 2;
  const ranged = check.levels.length
    ? -check.levels[0].level === coarser && check.levels.at(-1).level === finer
    : false;
  const stopped = check.levels.some((l) => stoppedRun(l.run));
  $("check-convergence").disabled = !enough || (ranged && !stopped);
  $("check-convergence").textContent = !check.levels.length
    ? "Check convergence"
    : ranged && stopped
      ? "Restart the check"
      : "Update the check";
  let cost = "";
  if (!enough) {
    cost = "Choose at least three spacings in all, to estimate an order.";
  } else if (seconds > 0 && !$("check-convergence").disabled) {
    const each = implicit
      ? `at least ${nodes} times as long, as it has ${nodes} times the nodes`
      : `about ${4 * nodes} times as long: ${nodes} times the nodes, and 4 times the steps ` +
        "for stability";
    cost =
      `${implicit ? "At least" : "About"} ${duration(seconds)} more, from this run's ` +
      `${duration(attributes.wallTime)}. Each finer grid takes ${each}.`;
  }
  $("convergence-cost").textContent = cost;
}

function duration(seconds) {
  if (seconds < 1) return "under a second";
  if (seconds < 90) return `${Math.round(seconds)} s`;
  if (seconds < 5400) return `${Math.round(seconds / 60)} minutes`;
  return `${(seconds / 3600).toFixed(1)} hours`;
}

const SERIES_COLOURS = ["var(--link-color)", "#e8710a", "#12a4b4", "#d13b8a", "#7a8c00"];

async function renderComparison() {
  const { comparison } = check;
  // The plot's labels are typeset, so wait for MathJax, or its failure.
  await whenMaths().catch(() => {});
  if (check?.comparison !== comparison) return;
  const rms = document.querySelector('input[name="norm"]:checked').value === "rms";
  const differences = rms ? comparison.rmsDifferences : comparison.differences;
  const orders = rms ? comparison.rmsOrders : comparison.orders;
  const names = Object.keys(differences);
  const levels = check.levels.map((level) => level.level);
  const shown = (v, digits) => (v == null ? "–" : `$${texNumber(v, digits, true)}$`);
  const cell = (tag, text) => {
    const element = document.createElement(tag);
    element.append(...prose(text));
    return element;
  };
  const header = document.createElement("tr");
  header.append(
    cell("th", "Spacing $h$"),
    cell("th", "Nodes"),
    ...names.flatMap((n) => [cell("th", `Change $d_h$ in $${n}$`), cell("th", "Order $p$")]),
  );
  const rows = comparison.spacings.map((h, k) => {
    const row = document.createElement("tr");
    row.classList.toggle("this-run", levels[k] === 0);
    row.append(
      cell("td", `$${levelName(levels[k])} = ${texNumber(h)}$`),
      cell("td", `$${texCount(comparison.nodes[k])}$`),
      ...names.flatMap((n) => [
        cell("td", k === 0 ? "" : shown(differences[n][k - 1], 3)),
        cell("td", k < 2 ? "" : shown(orders[n][k - 2], 3)),
      ]),
    );
    return row;
  });
  $("convergence-table").replaceChildren(header, ...rows);
  // Each change is plotted at the coarser of its two spacings.
  drawConvergence(
    $("convergence-plot"),
    comparison.spacings,
    names.map((n, i) => ({ label: n, values: differences[n], colour: SERIES_COLOURS[i % 5] })),
    {
      yLabel: rms
        ? "d_h = \\lVert u_h - u_{h/2} \\rVert_2 / \\sqrt{N}"
        : "d_h = \\lVert u_h - u_{h/2} \\rVert_\\infty",
      maths: plotMaths,
      number: (v) => texNumber(v, 2),
    },
  );
  // Species with the same verdict share a paragraph.
  const verdicts = new Map();
  for (const n of names) {
    const norm = rms ? "_2 / \\sqrt{N}" : "_\\infty";
    const text = verdict(n, differences[n], orders[n], comparison.scales[n], levels, norm);
    verdicts.set(text, [...(verdicts.get(text) ?? []), n]);
  }
  $("convergence-verdict").replaceChildren(
    ...[...verdicts].map(([text, species]) => {
      const p = document.createElement("p");
      const strong = document.createElement("strong");
      strong.append(...prose(`${species.map((n) => `$${n}$`).join(", ")}: `));
      p.append(strong, ...prose(text));
      return p;
    }),
  );
  const explanation = $("convergence-maths");
  if (window.MathJax?.typesetPromise && !explanation.querySelector("mjx-container")) {
    window.MathJax.typesetPromise([explanation, $("convergence-norm")]);
  }
}

// What the changes in one species say, with the conditions that make the estimates sound
// (the explanation under "What these numbers mean").
function verdict(name, d, p, scale, levels, norm) {
  const { rtol, atol } = viewer.outline.attributes;
  // Adaptive methods leave an error in time of about this size, which no grid removes.
  const floor = rtol != null && scale != null ? rtol * scale + (atol ?? 0) : 0;
  const tolerance =
    "the time-stepping tolerance, " +
    `$\\mathrm{rtol} \\max\\lvert ${name} \\rvert + \\mathrm{atol} \\approx ${texNumber(floor, 2)}$`;
  if (d.some((v) => v == null)) return "The changes could not be measured.";
  if (d.every((v) => v <= 1e-12 * Math.max(scale ?? 0, 1))) {
    return "The solutions agree to rounding error, so the discretisation is exact here.";
  }
  const nearFloor = floor > 0 && d.at(-1) < 10 * floor;
  const spectral = viewer.outline.attributes.space === "spectral";
  if (spectral && rtol == null) {
    return (
      "With fixed time steps, the changes include the error in time, so they can't show how " +
      "accurate the spectral derivatives are. Use RK45 or ETDRK4 to check the grid."
    );
  }
  if (spectral && nearFloor) {
    return (
      `Refining the grid changes the solution by only about ${tolerance}, so the finest grids ` +
      "resolve it. Lower the tolerances for more accuracy."
    );
  }
  if (d.some((v, k) => k > 0 && v >= d[k - 1])) {
    if (nearFloor) {
      return (
        `The changes stop shrinking near ${tolerance}, so they show the error of the time ` +
        "stepping, not of the grid. Lower the tolerances to see the grid's error."
      );
    }
    return (
      "The changes don't shrink as the grid is refined, so these grids are not yet in the " +
      "asymptotic regime, and no order or error can be estimated. The grids may be too coarse " +
      "to resolve the solution, or small differences may have grown over time, as they can in " +
      "models that form patterns."
    );
  }
  if (spectral) {
    const k = levels.indexOf(0);
    // How fast the changes fall from this run's spacing, or as near to it as they are known.
    const from = Math.min(k, d.length - 2);
    const factor = d[from] / d[from + 1];
    const text = `Halving the spacing made the change $${texNumber(factor, 2)}$ times smaller.`;
    // Twice the grid is so much more accurate that the change is nearly all this run's error.
    return k < d.length && factor > 8
      ? `${text} That is faster than finite differences would manage, as it should be, and this ` +
          `run's error is about $${texNumber(d[k], 2)}$.`
      : k < d.length
        ? `${text} Spectral methods should do much better, so the solution isn't resolved yet, or ` +
            "isn't smooth."
        : `${text} Add a finer grid to estimate this run's error.`;
  }
  if (p.some((v) => v == null)) return "A change is exactly zero, so no order can be computed.";
  const last = p.at(-1);
  const agree = p.length > 1 && Math.abs(last - p.at(-2)) <= 0.25;
  let text = `The changes shrink with observed order $p = ${last.toFixed(2)}$`;
  if (p.length === 1) {
    text += ", from a single pair of changes. Add a coarser or finer grid to see whether it holds.";
  } else if (agree) {
    text +=
      `, consistent with the order before it, $${p.at(-2).toFixed(2)}$, so the grids appear ` +
      "to be in the asymptotic regime.";
  } else {
    text +=
      `, but the order before it was $${p.at(-2).toFixed(2)}$, so the grids are not yet in ` +
      "the asymptotic regime.";
  }
  if (nearFloor) {
    return (
      text +
      ` The finest change is within ten times ${tolerance}, so it may show the time stepping ` +
      "rather than the grid, and no error is estimated."
    );
  }
  // Richardson extrapolation for this run, from the change to the next finer run if there is one.
  const k0 = levels.indexOf(0);
  const error = k0 < d.length ? d[k0] / (1 - 2 ** -last) : d[k0 - 1] / (2 ** last - 1);
  const share = scale > 0 ? `, or $${texNumber((100 * error) / scale, 2)}\\%$ of $\\max\\lvert ${name} \\rvert$` : "";
  const estimate = `$\\lVert {${name}}_h - ${name} \\rVert${norm} \\approx ${texNumber(error, 2)}$${share}`;
  return agree
    ? `${text} This run's error is about ${estimate}.`
    : `${text} If that order holds, this run's error is about ${estimate}, but treat this as rough.`;
}

// The solution at the shown time and species on every grid in the check, on this run's colour
// scale. Each frame is fetched as needed, so this follows the slider when it is let go.
async function drawSnapshots() {
  const container = $("convergence-snapshots");
  if (!check?.levels.length || !viewer.shownRange) return container.replaceChildren();
  // A long expression wouldn't fit in the captions, so it goes by a letter.
  const symbol = viewer.outline.species.includes(viewer.shown) ? viewer.shown : "f";
  const panel = convergenceRequest; // the panel these snapshots are for
  const species = viewer.shown;
  const t = viewer.outline.t[Number($("time").value)];
  const figures = check.levels.map((level) => {
    let figure = container.querySelector(`[data-level="${level.level}"]`);
    if (!figure) {
      figure = document.createElement("figure");
      figure.dataset.level = level.level;
      const link = document.createElement("a");
      link.append(document.createElement("canvas"));
      figure.append(link, document.createElement("figcaption"));
    }
    figure.classList.toggle("this-run", level.level === 0);
    // A finished level's caption is written once it is drawn, as it may give its difference.
    const caption = figure.querySelector("figcaption");
    if (level.run.state !== "done") setCaption(caption, `${levelMaths(level)}: ${describeState(level.run)}`);
    else if (!caption.dataset.text) setCaption(caption, baseCaption(level));
    // A link to each other run that exists; this run's own is plain.
    const link = figure.querySelector("a");
    const name = level.level === 0 ? null : level.run.name;
    if (name) {
      link.href = `#run/${name}`;
      link.setAttribute("aria-label", `Open the run at spacing ${levelName(level.level)}`);
      link.onclick = (event) => {
        event.preventDefault();
        openRun(name);
      };
    } else {
      link.removeAttribute("href");
      link.removeAttribute("aria-label");
      link.onclick = null;
    }
    return figure;
  });
  container.replaceChildren(...figures);
  const request = ++snapshotRequest;
  const frames = await Promise.all(
    check.levels.map(async (level) => {
      if (level.run.state !== "done") return null;
      const run = level.run.name;
      if (!snapshotOutlines.has(run)) {
        snapshotOutlines.set(run, await getJson(`runs/${encodeURIComponent(run)}/result`));
      }
      const outline = snapshotOutlines.get(run);
      // The frame nearest the shown time, as the runs may save different times.
      const index = outline.t.reduce(
        (best, s, k) => (Math.abs(s - t) < Math.abs(outline.t[best] - t) ? k : best),
        0,
      );
      const key = `${run}/${species}/${index}`;
      if (!snapshotFrames.has(key)) {
        const path =
          `runs/${encodeURIComponent(run)}/frame` +
          `?expression=${encodeURIComponent(species)}&index=${index}`;
        snapshotFrames.set(key, new Float32Array(await (await api(path)).arrayBuffer()));
        // Fine grids' frames are large, so keep only the most recent.
        if (snapshotFrames.size > 40) snapshotFrames.delete(snapshotFrames.keys().next().value);
      }
      return { axes: outline.axes, values: snapshotFrames.get(key), key };
    }),
  );
  if (request !== snapshotRequest || panel !== convergenceRequest) return;
  // Each grid's difference from the finest, at its own nodes, once the finest has finished.
  const finest = frames.at(-1);
  const comparable = finest !== null && frames.some((frame) => frame && frame !== finest);
  $("differences").hidden = !comparable;
  const showing = comparable && $("show-differences").checked;
  const [lo, hi] = viewer.shownRange;
  const shown = [...frames.map((frame) => frame?.key), showing, lo, hi].join("|");
  if (shown === snapshotsShown) return;
  const differences = frames.map((frame) => {
    if (!showing || !frame || frame === finest) return null;
    const reference = interpolate(finest.axes, finest.values, frame.axes);
    return frame.values.map((v, k) => Math.abs(v - reference[k]));
  });
  const largest = Math.max(0, ...differences.flatMap((d) => (d ? [largestValue(d)] : [])));
  const finestName = levelName(check.levels.at(-1).level);
  setProse(
    $("differences-key"),
    showing
      ? `Red shows $\\lvert {${symbol}}_{\\text{grid}} - {${symbol}}_{${finestName}} \\rvert$ at each grid's ` +
          `nodes${symbol === species ? "" : `, where $f$ is ${species}`}, with the finest solution ` +
          "interpolated linearly onto them, on one scale for " +
          `every grid, up to the largest difference, $${texNumber(largest, 2)}$. A ring marks ` +
          "each grid's largest."
      : "",
  );
  snapshotsShown = shown;
  frames.forEach((frame, i) => {
    if (!frame) return;
    const level = check.levels[i];
    const difference = differences[i];
    let caption = baseCaption(level);
    if (showing && frame === finest) caption += ": the reference";
    if (difference) {
      const most = largestValue(difference);
      caption +=
        `: $\\max\\lvert {${symbol}}_{${levelName(level.level)}} - {${symbol}}_{${finestName}} ` +
        `\\rvert = ${Number.isFinite(most) ? texNumber(most, 2) : "\\infty"}$`;
    }
    setCaption(figures[i].querySelector("figcaption"), caption);
    const canvas = figures[i].querySelector("canvas");
    // Polling redraws the panel every second, so a snapshot is drawn only when it changes.
    const drawn = `${frame.key}/${lo}/${hi}/${difference ? largest : "plain"}`;
    if (canvas.dataset.drawn === drawn) return;
    canvas.dataset.drawn = drawn;
    if (difference && frame.axes.length === 1) {
      drawLineDifference(canvas, frame.axes, frame.values, lo, hi, difference, largest);
    } else if (difference) {
      drawDifference(canvas, frame.axes, frame.values, lo, hi, difference, largest);
    } else if (frame.axes.length === 1) {
      drawLine(canvas, frame.axes, frame.values, lo, hi);
    } else {
      drawField(canvas, frame.axes, frame.values, lo, hi, viewer.colours);
    }
  });
}

// The largest finite value, without spreading a large array into Math.max.
function largestValue(values) {
  let most = 0;
  for (const v of values) if (Number.isFinite(v) && v > most) most = v;
  return most;
}

const baseCaption = (level) => levelMaths(level) + (level.level === 0 ? " (this run)" : "");

// Typesets a caption only when its text changes, as polling rewrites them every second.
function setCaption(element, text) {
  if (element.dataset.text === text) return;
  element.dataset.text = text;
  setProse(element, text);
}

// The numerical choices a result records, in words, with $...$ around the numbers.
function describeNumerics(attributes) {
  // Spacings come from node coordinates, so round away their last digits.
  const spacings = [...new Set([].concat(attributes.spacing ?? []).map((v) => texNumber(v, 6)))];
  const parts = [
    METHOD_NAMES[attributes.method] ?? attributes.method,
    SPACES[attributes.space]?.name.toLowerCase(),
    attributes.gridType === "web" ? "the browser's grid" : "a vertex-centred grid",
    spacings.length ? `spacing $${spacings.join(" \\times ")}$` : null,
    attributes.dt != null ? `time step $${texNumber(attributes.dt, 6)}$` : null,
    attributes.rtol != null ? `relative tolerance $${texNumber(attributes.rtol)}$` : null,
    attributes.atol != null ? `absolute tolerance $${texNumber(attributes.atol)}$` : null,
  ].filter(Boolean);
  const backend = BACKEND_NAMES[attributes.backend] ?? attributes.backend;
  return (
    `Solved in ${attributes.wallTime.toFixed(1)} s by the ${backend} backend ` +
    `${attributes.backendVersion}, with ${parts.join(", ")}.`
  );
}

// Whether a spectral solution's finest waves are small, as they are when the grid resolves it.
function describeResolution(tail) {
  const size =
    `At the end time, the finest waves that the grid can hold are $${texNumber(tail, 2)}$ ` +
    "times the size of the largest";
  return tail > 1e-3
    ? `⚠ ${size}, so the grid may be too coarse for this solution. Halve the spacing, or use ` +
        "finite differences if the solution has sharp edges."
    : `${size}, so the grid appears to resolve this solution.`;
}

const METHOD_NAMES = {
  forwardEuler: "forward Euler",
  adamsBashforth2: "Adams–Bashforth 2",
  midpoint: "the midpoint method",
  rungeKutta4: "Runge–Kutta 4",
  symplectic: "the symplectic method",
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
    if (!Number.isFinite(v)) continue;
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  return Number.isFinite(lo) ? [lo, hi] : [0, 1];
}

const MAX_KEPT = 5e7; // values, of 4 bytes each

async function frame(species, index) {
  const { name, frames } = viewer; // a later run must not receive this run's frames
  const key = `${species}/${index}`;
  if (!frames.has(key)) {
    const path =
      `runs/${encodeURIComponent(name)}/frame` +
      `?expression=${encodeURIComponent(species)}&index=${index}`;
    const values = new Float32Array(await (await api(path)).arrayBuffer());
    if (frames.size * values.length > MAX_KEPT) frames.delete(frames.keys().next().value);
    frames.set(key, values);
    return values;
  }
  return frames.get(key);
}

// Show a species, or any expression of the model's. If it can't be evaluated, say why and leave
// the plot as it was. Returns whether it could be, or has been overtaken by a later choice.
let fieldRequest = 0; // only the latest choice may be shown

async function showField(expression) {
  const { name } = viewer;
  const request = ++fieldRequest;
  $("viewer-error").textContent = "";
  try {
    await frame(expression, Number($("time").value));
  } catch (error) {
    if (viewer.name !== name || request !== fieldRequest) return true;
    $("viewer-error").textContent = error.message;
    return false;
  }
  if (viewer.name !== name || request !== fieldRequest) return true;
  viewer.shown = expression;
  if ([...$("shown").options].some((option) => option.value === expression)) {
    $("shown").value = expression;
  }
  drawColourbar();
  await draw();
  drawSnapshots();
  showOverTime();
  return true;
}

function chooseField() {
  const own = $("shown").value === "";
  $("expression").hidden = !own;
  if (!own) return showField($("shown").value);
  if (!$("expression").value) {
    const [first] = viewer.outline.species;
    $("expression").placeholder = `e.g. ${first}^2 or ${first}_x`;
  }
  $("expression").focus();
  showTyped();
}

function showTyped() {
  const expression = $("expression").value.trim();
  if (expression) showField(expression);
}

// The figure for the shown field at one output time.
function figure(index, values, [lo, hi]) {
  const { shown: label, colours, outline } = viewer;
  return { axes: outline.axes, values, t: outline.t[index], label, lo, hi, colours };
}

const resultName = (what) => `${fileName(viewer.name)}-${fileName(what)}`;

async function saveImage() {
  const index = Number($("time").value);
  const { name: run, shown } = viewer;
  const values = await frame(shown, index);
  if (viewer.name !== run || viewer.shown !== shown) return;
  const canvas = document.createElement("canvas");
  drawFigure(canvas, figure(index, values, colourRange(shown, values)));
  const name = resultName(shown);
  canvas.toBlob((image) => download(image, `${name}-t${index}.png`));
}

// Every output time on one colour scale, so that the scale doesn't flicker.
async function saveAnimation() {
  const { name, shown, outline } = viewer;
  const saveAs = resultName(shown);
  const every = [];
  for (let k = 0; k < outline.t.length; k++) {
    if (viewer.name !== name || viewer.shown !== shown) return;
    $("save-animation").textContent = `Loading ${k + 1} of ${outline.t.length}`;
    every.push(await frame(shown, k));
  }
  if (viewer.name !== name || viewer.shown !== shown) return;
  const ranges = every.map((values) => colourRange(shown, values));
  const range = Array.isArray(viewer.range) && shown === viewer.plot
    ? viewer.range
    : [Math.min(...ranges.map(([lo]) => lo)), Math.max(...ranges.map(([, hi]) => hi))];
  const figures = every.map((values, k) => figure(k, values, range));
  $("save-animation").textContent = "Recording: keep this page in view";
  const video = await recordFrames(figures, FRAME_TIME);
  download(video, `${saveAs}.${extension(video)}`);
}

async function saveValues() {
  const index = Number($("time").value);
  const name = `${fileName(viewer.name)}-t${index}.csv`;
  const query = `expression=${encodeURIComponent(viewer.shown)}&index=${index}`;
  const response = await api(`runs/${encodeURIComponent(viewer.name)}/table?${query}`);
  download(await response.blob(), name);
}

// Every output time, as a folder of CSV files in a ZIP archive.
async function saveEveryTime() {
  const name = fileName(viewer.name);
  $("save-all").textContent = "Preparing the files…";
  const query = `expression=${encodeURIComponent(viewer.shown)}`;
  const response = await api(`runs/${encodeURIComponent(viewer.name)}/tables?${query}`);
  download(await response.blob(), `${name}.zip`);
}

// Run one of the buttons that save results, which waits until it has finished.
function saves(id, save) {
  const button = $(id);
  const label = button.textContent.trim();
  button.addEventListener("click", async () => {
    button.disabled = true;
    $("viewer-error").textContent = "";
    try {
      await save();
    } catch (error) {
      $("viewer-error").textContent = error.message;
    } finally {
      button.disabled = false;
      button.textContent = label;
    }
  });
}

// A measure of the shown field at every output time

let historyRequest = 0; // only the latest request may update the plot
let historyShown = null;

async function showOverTime() {
  const request = ++historyRequest;
  const { name, shown } = viewer;
  const reduce = $("history-measure").value;
  const query = `expression=${encodeURIComponent(shown)}&reduce=${reduce}`;
  historyShown = null;
  $("history-plot").replaceChildren();
  $("save-history").disabled = true;
  $("history-note").textContent = "Calculating…";
  let found;
  try {
    found = await getJson(`runs/${encodeURIComponent(name)}/history?${query}`);
  } catch (error) {
    if (request === historyRequest) $("history-note").textContent = error.message;
    return;
  }
  if (request !== historyRequest) return;
  const { values, scale } = found;
  historyShown = { name, shown, reduce, found };
  $("save-history").disabled = false;
  const marks = found.t.map((t, k) => ({
    x: t,
    value: values[k],
    title: `t = ${Number(t.toPrecision(4))}: ${values[k]?.toPrecision(6) ?? "undefined"}`,
    select: async () => {
      stopPlaying();
      $("time").value = k;
      await draw();
      drawSnapshots();
    },
  }));
  const of = shown.length > 20 ? "" : ` of ${shown}`;
  drawPoints($("history-plot"), marks, "t", `${HISTORY_NAMES[reduce]}${of}`, true, 1e-9 * scale);
  setProse($("history-note"), describeHistory(values, scale));
}

const HISTORY_NAMES = {
  mean: "mean",
  integral: "integral",
  max: "maximum",
  min: "minimum",
  std: "standard deviation",
};

// How much a measure changes, as one that should be conserved shouldn't. `scale` is the size of
// what it measures, since a mean of zero is only zero to within rounding of that.
function describeHistory(values, scale) {
  const found = values.filter((v) => v != null);
  if (found.length < values.length) return "It is undefined or infinite at some times.";
  if (found.length === 1) return "There is only one output time.";
  const [lo, hi] = [Math.min(...found), Math.max(...found)];
  if (lo === hi) return "It stays exactly the same.";
  const change = (hi - lo) / scale;
  if (change < 1e-3) {
    const rounding = change < 1e-12 ? ", which is no more than rounding error" : "";
    return `It is nearly constant: it changes by at most $${texNumber(change, 2)}$ times the size of what is shown${rounding}.`;
  }
  return (
    `It starts at $${texNumber(values[0])}$, ends at $${texNumber(values.at(-1))}$, and ranges from ` +
    `$${texNumber(lo)}$ to $${texNumber(hi)}$. Choose a point to see the solution then.`
  );
}

// The measure of every species, and of the shown expression if it isn't one.
async function saveHistory() {
  if (!historyShown) return;
  const { name, shown, reduce, found } = historyShown;
  const columns = [...new Set([...viewer.outline.species, shown])];
  $("save-history").textContent = "Preparing the file…";
  const measured = await Promise.all(
    columns.map(async (column) => {
      if (column === shown) return found.values;
      const query = `expression=${encodeURIComponent(column)}&reduce=${reduce}`;
      return (await getJson(`runs/${encodeURIComponent(name)}/history?${query}`)).values;
    }),
  );
  const heading = ["t", ...columns.map((c) => `"${reduce}(${c.replaceAll('"', '""')})"`)];
  const rows = found.t.map((t, k) => [t, ...measured.map((values) => values[k] ?? "nan")]);
  const text = [heading, ...rows, ""].map(String).join("\n");
  download(new Blob([text], { type: "text/csv" }), `${fileName(name)}-${reduce}.csv`);
}

let drawRequest = 0; // only the latest frame asked for may be drawn

async function draw() {
  const { name } = viewer;
  const request = ++drawRequest;
  const species = viewer.shown;
  const index = Number($("time").value);
  const values = await frame(species, index);
  if (viewer.name !== name || request !== drawRequest) return;
  const [lo, hi] = colourRange(species, values);
  setProse($("colour-min"), `$${texNumber(lo, 3)}$`);
  setProse($("colour-max"), `$${texNumber(hi, 3)}$`);
  setProse($("time-label"), `$t = ${texNumber(viewer.outline.t[index])}$`);
  viewer.shownRange = [lo, hi];
  const { axes } = viewer.outline;
  const [x, y] = axes;
  const aspect = axes.length === 1 ? 2 : (x.at(-1) - x[0]) / (y.at(-1) - y[0]);
  $("viewer").style.setProperty("--aspect", aspect);
  if (axes.length === 1) drawLine($("plot"), axes, values, lo, hi);
  else drawField($("plot"), axes, values, lo, hi, viewer.colours);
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

const FRAME_TIME = 100; // milliseconds
let playing = null; // identifies the latest press of Play, so that an earlier one stops

function stopPlaying() {
  if (playing) drawSnapshots();
  playing = null;
  $("play").textContent = "Play";
}

async function play() {
  if (Number($("time").value) === viewer.outline.t.length - 1)
    $("time").value = 0;
  const press = (playing = {});
  $("play").textContent = "Pause";
  // Each frame is drawn before the next is requested, so frames never arrive out of order.
  while (playing === press) {
    const next = Number($("time").value) + 1;
    if (next >= viewer.outline.t.length) return stopPlaying();
    $("time").value = next;
    await Promise.all([draw(), new Promise((done) => setTimeout(done, FRAME_TIME))]);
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
$("install-numba").addEventListener("click", installNumba);
$("copy-update").addEventListener("click", async () => {
  await navigator.clipboard.writeText(state.updateCommand);
  $("copy-update").textContent = "Copied";
});
$("copy-uninstall").addEventListener("click", async () => {
  await navigator.clipboard.writeText(state.uninstallCommand);
  $("copy-uninstall").textContent = "Copied";
});
$("dismiss-notice").addEventListener("click", () => ($("notice").hidden = true));
$("workspace").addEventListener("click", (event) => {
  event.preventDefault();
  // Without a file manager (on a server, say), the path is still there to copy.
  $("workspace-error").textContent = "";
  api("workspace/show", { method: "POST" }).catch((error) => {
    $("workspace-error").textContent = error.message;
  });
});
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
$("blank-link").addEventListener("click", async (event) => {
  event.preventDefault();
  openEditor(await getJson("blank"), {});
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
for (const id of ["space", "method", "grid-type"]) $(id).addEventListener("change", showChoices);
$("method").addEventListener("change", () => {
  const usual = String(defaultStep() ?? "");
  if (choosesStep() && $("dt").value === usual) $("dt").value = "";
  else if (!choosesStep() && $("dt").value === "") $("dt").value = usual;
});
$("start").addEventListener("click", startRun);
$("add-bump").addEventListener("click", addBump);
$("undo").addEventListener("click", () => travel(false));
$("redo").addEventListener("click", () => travel(true));
$("save-spec").addEventListener("click", saveSpec);
$("spec-title").addEventListener("input", () => {
  record("title");
  spec.title = $("spec-title").value;
});
for (const button of document.querySelectorAll("[data-add]")) {
  button.addEventListener("click", () => addPart(button.dataset.add));
}
$("dimension").addEventListener("change", () =>
  restructureOrSay({ action: "setDimension", dimension: Number($("dimension").value) }),
);
$("shape").addEventListener("change", () =>
  restructureOrSay({ action: "setMask", masked: $("shape").value === "mask" }),
);
for (const id of ["spacing", "grid-type"]) $(id).addEventListener("input", showDomain);
for (const id of NUMBERS) {
  $(id).addEventListener("input", () => $(id).classList.remove("invalid"));
}
$("delete-run").addEventListener("click", () => {
  const checks = listed.filter((run) => run.checkOf === current).length;
  const name = current;
  const ofCheck = listed.find((run) => run.name === name)?.checkOf;
  $("delete-message").textContent =
    `This deletes its folder, ${name}, with its results and log` +
    (checks === 1 ? ", and the run made to check it" : "") +
    (checks > 1 ? `, and the ${checks} runs made to check it` : "") +
    ". This can't be undone." +
    (ofCheck ? " The run it checks will lose this part of its check, which you can restart there." : "");
  $("delete-error").textContent = "";
  $("delete-dialog").returnValue = "";
  $("delete-dialog").onclose = async () => {
    if ($("delete-dialog").returnValue !== "delete") return;
    try {
      await api(`runs/${encodeURIComponent(name)}/delete`, { method: "POST" });
    } catch (error) {
      $("delete-error").textContent = error.message;
      return $("delete-dialog").showModal();
    }
    await refreshRuns();
    if (current === name) {
      resetEditor();
      show("new-run", "new-run", true);
    } else if (current) {
      openRun(current, true); // one of its checks may have lost a run
    }
  };
  $("delete-dialog").showModal();
});
$("cancel").addEventListener("click", async () => {
  await api(`runs/${encodeURIComponent(current)}/cancel`, { method: "POST" });
  await openRun(current);
});
$("resume").addEventListener("click", async () => {
  const name = current;
  try {
    await api(`runs/${encodeURIComponent(name)}/resume`, { method: "POST" });
  } catch (error) {
    $("run-error").textContent = error.message;
    return;
  }
  if (current === name) await openRun(name, true);
});
$("check-convergence").addEventListener("click", () => {
  $("check-convergence").disabled = true;
  const levels = { coarser: Number($("coarser").value), finer: Number($("finer").value) };
  showConvergence(current, levels);
});
for (const id of ["coarser", "finer"]) $(id).addEventListener("change", estimateCost);
$("convergence-norm").addEventListener("change", () => check?.comparison && renderComparison());
$("show-differences").addEventListener("change", drawSnapshots);
$("shown").addEventListener("change", chooseField);
$("expression").addEventListener("change", showTyped);
$("history-measure").addEventListener("change", showOverTime);
saves("save-image", saveImage);
saves("save-animation", saveAnimation);
saves("save-values", saveValues);
saves("save-all", saveEveryTime);
saves("save-history", saveHistory);
$("time").addEventListener("input", draw);
$("time").addEventListener("change", async () => {
  await draw();
  drawSnapshots();
});
$("play").addEventListener("click", () => (playing ? stopPlaying() : play()));
$("log-details").addEventListener(
  "toggle",
  () => $("log-details").open && loadLog(current),
);

if (!token) {
  document.querySelector("main").textContent =
    "Open VisualPDE Research again to use the hub, or use the address that its terminal printed.";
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

// Loaded at once, as the page typesets numbers throughout.
whenMaths().catch(() => {});
await loadState();
await refreshRuns();
if (state.needsSetup) {
  $("settings-intro").hidden = false;
  show("settings", "settings", true);
} else {
  route(startAt);
}
window.addEventListener("popstate", () => route(location.hash.slice(1)));

// Models from VisualPDE arrive here if the website is linked to this tab, or else at the import
// page, which needs a token to become a hub itself (import.js).
window.name = HUB_WINDOW;
receive(
  async () => {
    try {
      await api("state");
    } catch {
      window.name = ""; // so that the website stops sending models to this tab
      showNotice(
        "This hub has stopped. Open VisualPDE Research again, and the model you sent will be waiting there.",
        false,
        "stopped",
      );
      return;
    }
    await takeImport();
  },
  (message) => showNotice(message, false, "model"),
);
const siblings = new BroadcastChannel(CHANNEL);
siblings.onmessage = ({ data }) =>
  data?.type === "wantToken" && siblings.postMessage({ type: "token", token });

// The lock lets only one hub tab take a model, however many are open.
function takeImport() {
  if (state.needsSetup) return;
  return navigator.locks.request(WAITING, async () => {
    const waiting = await take();
    if (!waiting) return;
    const title = (s) => s.title ?? "the untitled model";
    if (
      spec === null ||
      confirm(`Open ${title(waiting)} from VisualPDE in place of ${title(spec)}?`)
    )
      await openEditor(waiting, {});
  });
}
await takeImport();
lookForUpdate();
