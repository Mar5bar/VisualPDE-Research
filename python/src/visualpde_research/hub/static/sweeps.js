// Parameter sweeps and sensitivity analysis (docs/decisions/0012-parameter-sweeps.md): setting
// one up from a finished run, and comparing its runs by a measure of the user's choosing.
import { drawField, drawIndices, drawLine, drawMap, drawPoints } from "./plots.js";

const $ = (id) => document.getElementById(id);
const REDUCTIONS = {
  mean: "mean",
  max: "largest value",
  min: "smallest value",
  std: "standard deviation",
  integral: "integral",
};
const WHENS = {
  end: "at the end",
  mean: "averaged over time",
  max: "largest over time",
  min: "smallest over time",
};
const SEED = "random.seed";
// The base numbers of samples. Sobol's method needs powers of 2, and eFAST odd numbers.
const SIZES = { sobol: [64, 128, 256, 512, 1024, 2048], efast: [129, 257, 513, 1025, 2049] };
const DESIGNS = { grid: "Sweep", list: "Sweep", sobol: "Sobol sensitivity", efast: "eFAST sensitivity" };

const plain = (v, digits = 4) => (v == null ? "none" : String(Number(v.toPrecision(digits))));
const numeric = (x) => x != null && x !== "" && Number.isFinite(Number(x));

export const describeSweep = ({ design, parameters }) =>
  `${DESIGNS[design] ?? design} of ${parameters.join(", ")}`;

function element(tag, properties = {}, ...children) {
  const made = Object.assign(document.createElement(tag), properties);
  made.append(...children);
  return made;
}

// The page's own functions, passed in: api, getJson, duration, colourTable, and started, which
// is called with the name of a new sweep.
export function sweepPanels({ api, getJson, duration, colourTable, started }) {
  let source = null; // the finished run being set up: { name, run, wallTime, state }
  let shown = null; // the sweep on show: { name, run, sweep, answer }
  let request = 0; // only the latest request may update the page
  let sampleRequest = 0;

  function reset() {
    source = shown = null;
    request++;
    sampleRequest++;
    $("sweep-setup").hidden = true;
    $("sweep-results").hidden = true;
  }

  // Setting up

  function setUp(name, run, wallTime, state) {
    source = { name, run, wallTime, state };
    const parameters = Object.entries(run.spec.parameters ?? {});
    const features = run.spec.features ?? [];
    const random = ["whiteNoise", "randomInInitialCondition"].some((f) => features.includes(f));
    $("sweep-setup").hidden = parameters.length === 0 && !random;
    $("sweep-type").value = "grid";
    for (const option of $("sweep-type").options) {
      option.disabled = option.value !== "grid" && (!state.sensitivity || parameters.length < 2);
    }
    $("sweep-unavailable").textContent = !state.sensitivity
      ? "Sensitivity analysis needs SALib, which isn't installed: see the help page."
      : parameters.length < 2
        ? "Sensitivity analysis needs a model with two or more parameters."
        : "";
    $("sweep-parameters").tBodies[0].replaceChildren(
      ...parameters.map(([p, { value, range }]) => parameterRow(p, value, range)),
      ...(random ? [parameterRow(SEED, run.spec.random?.seed ?? 1, { min: 1, max: 5 })] : []),
    );
    $("sweep-measures").replaceChildren();
    $("sweep-error").textContent = "";
    $("start-sweep").disabled = false;
    $("sweep-noise").hidden = !features.includes("whiteNoise");
    changeType();
  }

  function parameterRow(name, value, range) {
    let [lo, hi] = [range?.min, range?.max];
    if (!numeric(lo) || !numeric(hi)) {
      const v = numeric(value) ? Number(value) : 0;
      [lo, hi] = v === 0 ? [0, 1] : [0.5 * v, 1.5 * v].sort((a, b) => a - b);
    }
    const number = (key, start, label) =>
      element("input", { type: "number", step: "any", value: plain(Number(start), 6), ariaLabel: `${label} of ${name}`, className: key });
    const vary = element("input", { type: "checkbox", className: "vary" });
    const row = element(
      "tr",
      {},
      element("td", {}, element("label", {}, vary, name === SEED ? "random seed" : name)),
      element("td", {}, String(value)),
      element("td", {}, number("from", lo, "Lowest value")),
      element("td", {}, number("to", hi, "Highest value")),
      element("td", { className: "count-cell" }, number("count", 5, "Number of values")),
    );
    row.dataset.parameter = name;
    // Giving a range means that the parameter should vary.
    for (const input of row.querySelectorAll("input[type=number]")) {
      input.addEventListener("input", () => (vary.checked = true));
    }
    return row;
  }

  function measureRow() {
    const taken = new Set([...$("sweep-measures").querySelectorAll(".name")].map((i) => i.value));
    let k = 1;
    while (taken.has(`measure${k}`)) k++;
    const input = (className, value, label) =>
      element("input", { type: "text", spellcheck: false, className, value, ariaLabel: label });
    const reduce = element("select", { className: "reduce", ariaLabel: "How to reduce it" });
    reduce.append(...Object.entries(REDUCTIONS).map(([v, text]) => new Option(text, v)));
    const remove = element("button", { textContent: "Remove" });
    const row = element(
      "div",
      { className: "measure-row" },
      input("name", `measure${k}`, "Name of the measure"),
      element("span", {}, "is the"),
      reduce,
      element("span", {}, "of"),
      input("expression", source.run.spec.species.map((s) => s.name).join(" + "), "Expression"),
      element("span", {}, "over the domain"),
      remove,
    );
    remove.addEventListener("click", () => row.remove());
    return row;
  }

  function changeType() {
    const type = $("sweep-type").value;
    const sensitivity = type !== "grid";
    $("sweep-n-label").hidden = !sensitivity;
    if (sensitivity) {
      const sizes = SIZES[type];
      $("sweep-n").replaceChildren(...sizes.map((n) => new Option(n, n)));
      $("sweep-n").value = sizes[2];
    }
    $("sweep-parameters").classList.toggle("no-counts", sensitivity);
    for (const row of $("sweep-parameters").tBodies[0].rows) {
      row.hidden = sensitivity && row.dataset.parameter === SEED;
    }
    estimate();
  }

  // The design to send, the number of runs it takes, and what is wrong with it.
  function design() {
    const type = $("sweep-type").value;
    const [ranges, counts, problems] = [{}, {}, []];
    for (const row of $("sweep-parameters").tBodies[0].rows) {
      if (row.hidden || !row.querySelector(".vary").checked) continue;
      const name = row.dataset.parameter;
      const [lo, hi, count] = ["from", "to", "count"].map((c) => row.querySelector(`.${c}`).value);
      const n = type === "grid" ? Number(count) : 2;
      if (!numeric(lo) || !numeric(hi)) problems.push(`Give a range for ${name}.`);
      else if (n > 1 && !(Number(lo) < Number(hi))) problems.push(`The range of ${name} must increase.`);
      if (!Number.isInteger(n) || n < 1) problems.push(`Give a whole number of values for ${name}.`);
      ranges[name] = [Number(lo), Number(hi)];
      counts[name] = n;
    }
    const d = Object.keys(ranges).length;
    if (type === "grid" && d === 0) problems.push("Choose a parameter to vary.");
    if (type !== "grid" && d < 2) problems.push("Choose two or more parameters to compare.");
    if (type === "grid") {
      const runs = Object.values(counts).reduce((product, n) => product * n, 1);
      return { design: { type, ranges, counts }, runs, problems };
    }
    const n = Number($("sweep-n").value);
    return { design: { type, ranges, n }, runs: n * (type === "sobol" ? d + 2 : d), problems };
  }

  function estimate() {
    const { runs, problems } = design();
    if (problems.length) {
      $("sweep-cost").textContent = problems.join(" ");
      return;
    }
    const { run, wallTime, state } = source;
    const matlab = run.options.backend === "matlab";
    const workers = matlab ? 1 : Math.min(runs, Math.max(1, state.processors - 1));
    const count = `${runs.toLocaleString("en-GB")} ${runs === 1 ? "run" : "runs"}`;
    const seconds = (runs * wallTime) / workers;
    $("sweep-cost").textContent =
      `${count}: ${seconds < 1 ? "" : "about "}${duration(seconds)}, from this run's ${duration(wallTime)}` +
      (matlab
        ? ", one after another. MATLAB is quicker with the Parallel Computing Toolbox."
        : workers > 1 ? `, solving ${workers} at once.` : ".") +
      " Other parameter values may take longer.";
  }

  async function start() {
    const { design: chosen, problems } = design();
    const measures = {};
    for (const row of $("sweep-measures").children) {
      const [name, expression, reduce] = ["name", "expression", "reduce"].map(
        (c) => row.querySelector(`.${c}`).value.trim(),
      );
      if (name in measures) problems.push(`Two measures are called ${name}.`);
      measures[name] = { expression, reduce };
    }
    $("sweep-error").textContent = problems.join("\n");
    if (problems.length) return;
    $("start-sweep").disabled = true; // so that a double click makes one sweep
    const from = source;
    try {
      const body = { run: from.name, design: chosen, measures };
      const { name } = await (await api("sweeps", { method: "POST", body })).json();
      await started(name);
    } catch (error) {
      if (source === from) $("sweep-error").textContent = error.message;
    } finally {
      $("start-sweep").disabled = false;
    }
  }

  // Results

  const path = (rest) => `runs/${encodeURIComponent(shown.name)}/${rest}`;
  const isGrid = () => shown.sweep.design.type === "grid";

  async function show(name, run) {
    const ticket = ++request;
    const sweep = await getJson(`runs/${encodeURIComponent(name)}/sweep`);
    if (ticket !== request) return;
    shown = { name, run, sweep, answer: null };
    // The user's own measures first, as they were asked for.
    const standard = new Set(
      run.spec.species.flatMap((s) => ["mean", "max", "min", "std"].map((r) => `${r}_${s.name}`)),
    );
    const names = Object.keys(sweep.quantities).sort((a, b) => standard.has(a) - standard.has(b));
    $("measure").replaceChildren(
      ...names.map((n) => {
        const { expression, reduce } = sweep.quantities[n];
        const text = `${REDUCTIONS[reduce] ?? reduce} of ${expression}`;
        return new Option(standard.has(n) ? text : `${n} (${text})`, n);
      }),
    );
    const times = element("optgroup", { label: "At one time" });
    times.append(...sweep.t.map((t, k) => new Option(`t = ${plain(t)}`, k)));
    $("measure-when").replaceChildren(
      ...Object.entries(WHENS).map(([value, text]) => new Option(text, value)),
      times,
    );
    const varying = sweep.parameters.map((p, j) => new Option(p, j));
    $("sweep-x").replaceChildren(...varying);
    $("sweep-y").replaceChildren(...varying.map((option) => option.cloneNode(true)));
    $("sweep-y").value = Math.min(1, varying.length - 1);
    $("sweep-y-label").hidden = !isGrid() || varying.length < 2;
    renderFixed();
    const failed = Object.keys(sweep.errors).length;
    $("sweep-failures").textContent = failed
      ? `${failed} of ${sweep.samples.length} runs failed, and are left out. The first said: ` +
        `${Object.values(sweep.errors)[0]} Resume tries them again.`
      : "";
    $("sample-species").replaceChildren(...run.spec.species.map((s) => new Option(s.name, s.name)));
    const plotted = run.spec.outputs?.plot;
    if (run.spec.species.some((s) => s.name === plotted)) $("sample-species").value = plotted;
    $("samples-details").open = false;
    $("sweep-results").hidden = false;
    await measure();
    if (ticket === request - 1) selectSample(sweep.samples.findIndex((_, i) => !(i in sweep.errors)));
  }

  // A menu for each parameter on neither axis of a grid's plot, to choose its value.
  function renderFixed() {
    const { sweep } = shown;
    const axes = [Number($("sweep-x").value), Number($("sweep-y").value)];
    const others = isGrid() ? sweep.parameters.map((_, j) => j).filter((j) => !axes.includes(j)) : [];
    $("sweep-fixed").replaceChildren(
      ...others.map((j) => {
        const select = element("select");
        select.dataset.parameter = j;
        const values = valuesOf(j);
        select.append(...values.map((v) => new Option(plain(v), v)));
        select.value = values[Math.floor(values.length / 2)];
        return element("label", {}, `${sweep.parameters[j]} = `, select);
      }),
    );
  }

  const valuesOf = (j) => [...new Set(shown.sweep.samples.map((row) => row[j]))].sort((a, b) => a - b);

  async function measure() {
    const ticket = ++request;
    const query = new URLSearchParams({ quantity: $("measure").value, when: $("measure-when").value });
    let answer;
    try {
      answer = await getJson(path(`measure?${query}`));
    } catch (error) {
      if (ticket === request) $("sweep-problem").textContent = error.message;
      return;
    }
    if (ticket !== request) return;
    shown.answer = answer;
    render();
  }

  const shortened = (text) => (text.length > 44 ? `${text.slice(0, 43)}…` : text);

  const measureName = () =>
    `${$("measure").selectedOptions[0].text}, ${$("measure-when").selectedOptions[0].text}`;

  function render() {
    const { sweep, answer } = shown;
    $("sweep-problem").textContent = answer.problem ?? "";
    $("indices").hidden = !answer.indices;
    if (answer.indices) renderIndices();
    const x = Number($("sweep-x").value);
    const y = Number($("sweep-y").value);
    const fixed = [...$("sweep-fixed").querySelectorAll("select")];
    const rows = sweep.samples
      .map((sample, i) => ({ sample, i, value: answer.values[i] }))
      .filter(({ sample }) =>
        fixed.every((s) => sample[Number(s.dataset.parameter)] === Number(s.value)),
      );
    const describe = ({ sample, value }) => `${describeSample(sample)}: ${plain(value)}`;
    const marks = rows.map((row) => ({
      x: row.sample[x],
      y: row.sample[y],
      value: row.value,
      title: describe(row),
      select: () => selectSample(row.i),
    }));
    const map = isGrid() && sweep.parameters.length > 1;
    const name = sweep.parameters[x];
    const subject = `The ${measureName()}`;
    // Long expressions would run off the axis, and the caption gives them in full.
    const label = shortened(measureName());
    $("sweep-caption").textContent = map
      ? `${subject}, for each pair of values of ${name} and ${sweep.parameters[y]}: the ` +
        "stronger the colour, the larger the value, as the bar shows. " +
        (marks.some((m) => m.value == null) ? "Dashed cells failed or have no value. " : "") +
        "Choose a cell to see its solution."
      : isGrid()
        ? `${subject}, for each value of ${name}. Choose a point to see its solution.`
        : `${subject}, in every run, against ${name}. The other parameters vary too, which ` +
          `scatters the points: a clear trend shows that ${name} matters by itself, and a ` +
          "shapeless cloud that it doesn't. Choose a point to see its solution.";
    if (map) {
      drawMap($("sweep-plot"), marks, name, sweep.parameters[y], label);
    } else {
      drawPoints($("sweep-plot"), marks, name, label, isGrid());
    }
    if ($("samples-details").open) renderSamples();
  }

  function renderIndices() {
    const { sweep, answer } = shown;
    const { first, total, first_error, total_error } = answer.indices;
    drawIndices($("indices-plot"), sweep.parameters, [
      { label: "By itself (first-order)", values: first, errors: first_error, colour: "var(--link-color)" },
      { label: "With interactions (total)", values: total, errors: total_error, colour: "#e8710a" },
    ]);
    const cell = (value, error) =>
      element("td", {}, value.toFixed(3) + (error == null ? "" : ` ± ${error.toFixed(3)}`));
    $("indices-table").tBodies[0].replaceChildren(
      ...sweep.parameters.map((p, j) =>
        element(
          "tr",
          {},
          element("td", {}, p),
          cell(first[j], first_error[j]),
          cell(total[j], total_error[j]),
        ),
      ),
    );
    $("indices-verdict").textContent = verdict(answer.indices);
    const spread = Math.max(...total_error.map((e) => e ?? 0));
    const ranges = sweep.parameters
      .map((p, j) => `${p} from ${sweep.design.ranges[j].map((v) => plain(v)).join(" to ")}`)
      .join(", ");
    $("indices-note").textContent =
      `Each parameter was drawn uniformly from its range: ${ranges}. ` +
      (      sweep.design.type === "efast"
        ? "eFAST gives no confidence intervals: repeat it with more samples to see how far the indices move."
        : spread > 0.1
          ? "Some 95% confidence intervals are wide, so use more samples before relying on the order."
          : "Lines through the points show 95% confidence intervals.");
  }

  // What the indices say, in words.
  function verdict({ first, total, first_error, total_error }) {
    const { parameters } = shown.sweep;
    const error = (errors, j) => errors[j] ?? 0;
    const percent = (v) => `${Math.round(100 * Math.min(1, Math.max(0, v)))}%`;
    const order = parameters.map((_, j) => j).sort((a, b) => total[b] - total[a]);
    const [most, next] = order;
    // eFAST gives no intervals, so ask for a margin as well.
    const clear =
      total[most] - error(total_error, most) > total[next] + error(total_error, next) + 0.05;
    const said = [
      clear
        ? `Over these ranges, ${parameters[most]} matters most: it is involved in about ` +
          `${percent(total[most])} of the variance of the ${measureName()}.`
        : `${parameters[most]} and ${parameters[next]} have the largest effects on the ` +
          `${measureName()}, but these estimates don't clearly separate them.`,
    ];
    const minor = order.filter((j) => total[j] + error(total_error, j) < 0.05);
    if (minor.length) {
      const names = minor.map((j) => parameters[j]).join(", ");
      said.push(`${names} hardly ${minor.length > 1 ? "matter" : "matters"} (under 5%).`);
    }
    const joint = order.filter(
      (j) => total[j] - first[j] > 0.1 + error(first_error, j) + error(total_error, j),
    );
    if (joint.length) {
      const names = joint.map((j) => parameters[j]).join(", ");
      said.push(`Much of the effect of ${names} depends on the values of the other parameters.`);
    }
    return said.join(" ");
  }

  const describeSample = (sample) =>
    shown.sweep.parameters.map((p, j) => `${p} = ${plain(sample[j])}`).join(", ");

  // Every run in a table, made only when it is opened as it can be long.
  function renderSamples() {
    const { sweep, answer } = shown;
    const heading = (text) => element("th", {}, text);
    $("samples-table").tHead.replaceChildren(
      element("tr", {}, ...["Run", ...sweep.parameters, measureName()].map(heading)),
    );
    $("samples-table").tBodies[0].replaceChildren(
      ...sweep.samples.map((sample, i) => {
        const button = element("button", { textContent: i + 1, ariaLabel: `Show run ${i + 1}` });
        button.addEventListener("click", () => selectSample(i));
        const value = i in sweep.errors ? "failed" : plain(answer.values[i], 6);
        return element(
          "tr",
          { title: sweep.errors[i] ?? "" },
          element("td", {}, button),
          ...[...sample.map((v) => plain(v, 6)), value].map((text) => element("td", {}, text)),
        );
      }),
    );
  }

  // The final state of one run.
  async function selectSample(index) {
    const { sweep, run } = shown;
    const ticket = ++sampleRequest;
    shown.selected = index;
    const where = describeSample(sweep.samples[index]);
    const failed = sweep.errors[index];
    $("sample-caption").textContent = `Run ${index + 1}: ${where}${failed ? `. It failed: ${failed}` : ""}`;
    $("sample-plot").hidden = Boolean(failed);
    $("sample-range").textContent = "";
    if (failed) return;
    const species = $("sample-species").value;
    const [outline, values] = await Promise.all([
      getJson(path(`samples/${index}/result`)),
      api(path(`samples/${index}/frame?species=${encodeURIComponent(species)}&index=0`))
        .then((response) => response.arrayBuffer())
        .then((buffer) => new Float32Array(buffer)),
    ]);
    if (ticket !== sampleRequest) return;
    const { axes } = outline;
    let [lo, hi] = [Infinity, -Infinity];
    for (const v of values) {
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
    const outputs = run.spec.outputs ?? {};
    if (Array.isArray(run.colourRange) && species === outputs.plot) [lo, hi] = run.colourRange;
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) [lo, hi] = [0, 1];
    $("sample-range").textContent =
      `At t = ${plain(outline.t[0])}, ${axes.length === 1 ? "drawn" : "coloured"} from ${plain(lo, 3)} to ${plain(hi, 3)}.`;
    const [x, y] = axes;
    const aspect = axes.length === 1 ? 2 : (x.at(-1) - x[0]) / (y.at(-1) - y[0]);
    $("sample-plot").style.setProperty("--aspect", aspect);
    if (axes.length === 1) drawLine($("sample-plot"), axes, values, lo, hi);
    else {
      const colours = colourTable(outputs.colourmap, outputs.flipColourmap);
      drawField($("sample-plot"), axes, values, lo, hi, colours);
    }
  }

  // Wiring

  $("sweep-type").addEventListener("change", changeType);
  $("sweep-n").addEventListener("change", estimate);
  $("sweep-parameters").addEventListener("input", estimate);
  $("add-measure").addEventListener("click", () => $("sweep-measures").append(measureRow()));
  $("start-sweep").addEventListener("click", start);
  for (const id of ["measure", "measure-when"]) $(id).addEventListener("change", measure);
  $("sweep-fixed").addEventListener("change", render);
  for (const [id, other] of [["sweep-x", "sweep-y"], ["sweep-y", "sweep-x"]]) {
    $(id).addEventListener("change", () => {
      // The axes show different parameters, so choosing the other's moves it on.
      const n = shown.sweep.parameters.length;
      if (n > 1 && $(id).value === $(other).value) $(other).value = (Number($(id).value) + 1) % n;
      renderFixed();
      if (shown.answer) render();
    });
  }
  $("sample-species").addEventListener("change", () => selectSample(shown.selected));
  $("samples-details").addEventListener("toggle", () => {
    if ($("samples-details").open && shown?.answer) renderSamples();
  });

  return { reset, setUp, show };
}
