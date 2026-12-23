// Drawing solutions on canvases, and convergence and sweep plots in SVG.

// A 2D field, a pixel per node, coloured as VisualPDE's display shader colours it: a range of
// zero width shows the middle colour, and lo > hi reverses the map.
export function drawField(canvas, [x, y], values, lo, hi, colours) {
  canvas.width = x.length;
  canvas.height = y.length;
  const context = canvas.getContext("2d");
  const image = context.createImageData(x.length, y.length);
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
      const c = 3 * Math.round(Math.min(255, Math.max(0, offset + (value - lo) * scale)));
      image.data.set(colours.subarray(c, c + 3), pixel);
      image.data[pixel + 3] = 255;
    }
  }
  context.putImageData(image, 0, 0);
}

// A 1D solution as a line with axes, at the canvas's displayed size. Returns the axes' scales.
export function drawLine(canvas, [x], values, lo, hi) {
  const ratio = window.devicePixelRatio || 1;
  canvas.width = canvas.clientWidth * ratio;
  canvas.height = (canvas.clientWidth / 2) * ratio;
  const context = canvas.getContext("2d");
  const style = getComputedStyle(document.body);
  const box = {
    left: 52 * ratio,
    right: canvas.width - 14 * ratio,
    top: 10 * ratio,
    bottom: canvas.height - 26 * ratio,
  };
  const top = hi !== lo ? hi : lo + 1;
  const scales = drawAxes(context, box, [x[0], x.at(-1)], [lo, top], {
    size: 12 * ratio,
    ink: style.getPropertyValue("--soft-text-color"),
    font: style.fontFamily,
  });
  const ink = style.getPropertyValue("--link-color");
  drawCurve(context, x, values, scales, { width: 2 * ratio, ink });
  return scales;
}

// A frame with ticks and their numbers. Returns functions from values to positions.
export function drawAxes(context, box, [x0, x1], [y0, y1], { size, ink, font }) {
  const { left, right, top, bottom } = box;
  const px = (v) => left + ((v - x0) / (x1 - x0)) * (right - left);
  const py = (v) => bottom - ((v - y0) / (y1 - y0)) * (bottom - top);
  Object.assign(context, { strokeStyle: ink, fillStyle: ink, lineWidth: size / 12 });
  context.font = `${size}px ${font}`;
  context.strokeRect(left, top, right - left, bottom - top);
  // Small plots have room for fewer numbers.
  const ticks = (a, b, length, room) =>
    linearTicks(Math.min(a, b), Math.max(a, b), Math.min(5, Math.max(1, length / room)));
  const [xText, yText] = [numberFor(x0, x1), numberFor(Math.min(y0, y1), Math.max(y0, y1))];
  context.beginPath();
  context.textAlign = "center";
  for (const x of ticks(x0, x1, right - left, 5 * size)) {
    context.moveTo(px(x), bottom);
    context.lineTo(px(x), bottom + size / 3);
    context.fillText(xText(x), px(x), bottom + 1.4 * size);
  }
  context.textAlign = "right";
  for (const y of ticks(y0, y1, bottom - top, 2 * size)) {
    context.moveTo(left, py(y));
    context.lineTo(left - size / 3, py(y));
    context.fillText(yText(y), left - size / 2, py(y) + size / 3, left - size / 2);
  }
  context.stroke();
  context.textAlign = "left";
  return { px, py };
}

export function drawCurve(context, x, values, { px, py }, { width, ink }) {
  Object.assign(context, { strokeStyle: ink, lineWidth: width });
  context.beginPath();
  let drawing = false;
  values.forEach((v, i) => {
    const defined = Number.isFinite(v);
    if (defined && drawing) context.lineTo(px(x[i]), py(v));
    else if (defined) context.moveTo(px(x[i]), py(v));
    drawing = defined; // undefined values leave a gap
  });
  context.stroke();
}

const SVG = "http://www.w3.org/2000/svg";

function svg(tag, attributes = {}, text = null) {
  const element = document.createElementNS(SVG, tag);
  for (const [key, value] of Object.entries(attributes)) element.setAttribute(key, value);
  if (text !== null) element.textContent = text;
  return element;
}

// Changes against spacing on log–log axes, with lines of slope 1 and 2 through the finest point
// of the first series for comparison. Each series has a value per spacing but the last: the
// change from that spacing to the next. Labels are TeX: `maths` turns TeX into MathJax's SVG (or
// null, for plain text instead), and `number` turns a number into TeX.
export function drawConvergence(target, spacings, series, { yLabel, maths, number }) {
  const [width, height] = [400, 270];
  const margin = { left: 58, right: 86, top: 12, bottom: 44 };
  const xs = spacings.slice(0, -1);
  const points = series.map((s) =>
    s.values.map((v, k) => [xs[k], v]).filter(([, v]) => v != null && v > 0),
  );
  const all = points.flat();
  target.replaceChildren();
  target.setAttribute("viewBox", `0 0 ${width} ${height}`);
  if (all.length === 0) return;
  const log = Math.log10;
  // A quarter of a halving beyond the data along x, and a little beyond it along y.
  const [x0, x1] = [log(Math.min(...xs)) - 0.075, log(Math.max(...xs)) + 0.075];
  let [y0, y1] = [log(Math.min(...all.map(([, v]) => v))), log(Math.max(...all.map(([, v]) => v)))];
  const padY = Math.max(0.15, 0.08 * (y1 - y0));
  [y0, y1] = [y0 - padY, y1 + padY];
  const plotWidth = width - margin.left - margin.right;
  const plotHeight = height - margin.top - margin.bottom;
  const px = (h) => margin.left + ((log(h) - x0) / (x1 - x0)) * plotWidth;
  const py = (v) => margin.top + (1 - (log(v) - y0) / (y1 - y0)) * plotHeight;
  const bottom = margin.top + plotHeight;

  // Maths with its baseline at (x, y), aligned as SVG text's text-anchor aligns.
  const label = (tex, x, y, anchor = "start") => {
    const element = maths(tex);
    if (!element) return svg("text", { x, y, "text-anchor": anchor }, tex);
    const ex = 6; // half the font size, as MathJax assumes
    const size = (attribute) => parseFloat(element.getAttribute(attribute)) * ex;
    const [w, h] = [size("width"), size("height")];
    const depth = -parseFloat(element.style.verticalAlign || "0") * ex;
    const shift = { start: 0, middle: w / 2, end: w }[anchor];
    element.removeAttribute("style");
    for (const [key, value] of Object.entries({ x: x - shift, y: y - h + depth, width: w, height: h })) {
      element.setAttribute(key, value);
    }
    return element;
  };

  const clip = svg("clipPath", { id: "convergence-clip" });
  clip.append(svg("rect", { x: margin.left, y: margin.top, width: plotWidth, height: plotHeight }));
  const frame = { x: margin.left, y: margin.top, width: plotWidth, height: plotHeight };
  target.append(clip, svg("rect", { ...frame, class: "frame" }));

  for (const h of xs) {
    target.append(
      svg("line", { x1: px(h), x2: px(h), y1: bottom, y2: bottom + 4, class: "tick" }),
      label(number(h), px(h), bottom + 18, "middle"),
    );
  }
  // Powers of ten, with multiples of them when the axis spans few decades.
  const ticks = [];
  const mantissas = y1 - y0 < 1 ? [1, 2, 3, 5] : y1 - y0 < 2 ? [1, 2, 5] : [1];
  for (let k = Math.floor(y0); k <= Math.ceil(y1); k++) {
    for (const m of mantissas) {
      if (log(m * 10 ** k) >= y0 && log(m * 10 ** k) <= y1) ticks.push(m * 10 ** k);
    }
  }
  for (const v of ticks) {
    const y = py(v);
    target.append(
      svg("line", { x1: margin.left, x2: margin.left + plotWidth, y1: y, y2: y, class: "grid" }),
      label(number(v), margin.left - 6, y + 4, "end"),
    );
  }
  const middle = margin.top + plotHeight / 2;
  const yAxis = svg("g", { transform: `rotate(-90 16 ${middle})` });
  yAxis.append(label(yLabel, 16, middle, "middle"));
  target.append(
    label("\\text{grid spacing } h", margin.left + plotWidth / 2, height - 6, "middle"),
    yAxis,
  );

  // Reference slopes through the finest point of the first series with any.
  const anchor = points.find((p) => p.length).at(-1);
  const ends = [10 ** x0, 10 ** x1];
  const references = [1, 2].map((p) => ({
    p,
    ys: ends.map((h) => anchor[1] * (h / anchor[0]) ** p),
  }));
  for (const { p, ys } of references) {
    target.append(
      svg("line", {
        x1: px(ends[0]),
        x2: px(ends[1]),
        y1: py(ys[0]),
        y2: py(ys[1]),
        class: `reference reference-${p}`,
        "clip-path": "url(#convergence-clip)",
      }),
    );
  }

  series.forEach((s, i) => {
    const line = points[i].map(([h, v]) => `${px(h)},${py(v)}`).join(" ");
    target.append(svg("polyline", { points: line, class: "series", stroke: s.colour }));
    for (const [h, v] of points[i]) {
      const dot = svg("circle", { cx: px(h), cy: py(v), r: 4, fill: s.colour, class: "point" });
      const where = `${s.label}: h = ${Number(h.toPrecision(4))}, change ${v.toPrecision(3)}`;
      dot.append(svg("title", {}, where));
      target.append(dot);
    }
  });

  // The legend, to the right of the plot.
  const legendX = margin.left + plotWidth + 12;
  const entries = [
    ...series.map((s) => ({ tex: s.label, colour: s.colour })),
    ...references.map(({ p }) => ({ tex: p === 1 ? "\\propto h" : `\\propto h^${p}`, reference: p })),
  ];
  entries.forEach((entry, i) => {
    const y = margin.top + 10 + 20 * i;
    target.append(
      entry.reference
        ? svg("line", {
            x1: legendX,
            x2: legendX + 18,
            y1: y,
            y2: y,
            class: `reference reference-${entry.reference}`,
          })
        : svg("circle", { cx: legendX + 9, cy: y, r: 4, fill: entry.colour }),
      label(entry.tex, legendX + 24, y + 4),
    );
  });
}

// Values on one rectilinear grid, interpolated linearly onto another's nodes. Nodes beyond the
// first grid take its value at the nearest edge.
export function interpolate(fromAxes, values, toAxes) {
  const cells = fromAxes.map((from, d) => toAxes[d].map((x) => bracket(from, x)));
  const out = new Float32Array(toAxes.reduce((n, axis) => n * axis.length, 1));
  if (toAxes.length === 1) {
    cells[0].forEach(([i, w], k) => {
      out[k] = between(values[i], values[i + 1], w);
    });
    return out;
  }
  const [nx, tx] = [fromAxes[0].length, toAxes[0].length];
  const at = (i, j) => values[j * nx + i];
  cells[1].forEach(([j, wy], l) => {
    cells[0].forEach(([i, wx], k) => {
      const below = between(at(i, j), at(i + 1, j), wx);
      const above = between(at(i, j + 1), at(i + 1, j + 1), wx);
      out[l * tx + k] = between(below, above, wy);
    });
  });
  return out;
}

// At a node, its neighbour doesn't matter, even if it is undefined.
const between = (a, b, w) => (w === 0 ? a : w === 1 ? b : (1 - w) * a + w * b);

// The cell of an increasing axis that holds x, and how far across it x lies, from 0 to 1.
function bracket(axis, x) {
  let [lo, hi] = [0, axis.length - 1];
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (axis[mid] <= x) lo = mid;
    else hi = mid;
  }
  return [lo, Math.min(1, Math.max(0, (x - axis[lo]) / (axis[lo + 1] - axis[lo])))];
}

const RED = [226, 32, 64];

// The index of the largest finite value.
function largestAt(values) {
  let best = -1;
  values.forEach((v, k) => {
    if (Number.isFinite(v) && (best < 0 || v > values[best])) best = k;
  });
  return best;
}

// A 2D field in grey, with red laid over it in proportion to `difference / largest`, and a ring
// around the largest difference.
export function drawDifference(canvas, [x, y], values, lo, hi, difference, largest) {
  const [nx, ny] = [x.length, y.length];
  canvas.width = nx;
  canvas.height = ny;
  const context = canvas.getContext("2d");
  const image = context.createImageData(nx, ny);
  const span = hi !== lo ? hi - lo : 1;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      const pixel = 4 * ((ny - 1 - j) * nx + i); // y increases upwards
      if (!Number.isFinite(values[k])) continue; // transparent, as in drawField
      const grey = 50 + 150 * Math.min(1, Math.max(0, (values[k] - lo) / span));
      const e = difference[k];
      const a = largest > 0 && Number.isFinite(e) ? Math.min(1, e / largest) : 0;
      for (let c = 0; c < 3; c++) image.data[pixel + c] = (1 - a) * grey + a * RED[c];
      image.data[pixel + 3] = 255;
    }
  }
  context.putImageData(image, 0, 0);
  const peak = largestAt(difference);
  if (peak < 0 || !(difference[peak] > 0)) return;
  const radius = Math.max(3, 0.06 * Math.max(nx, ny));
  context.lineWidth = Math.max(1, radius / 3);
  context.strokeStyle = "#fff";
  context.beginPath();
  context.arc((peak % nx) + 0.5, ny - Math.floor(peak / nx) - 0.5, radius, 0, 2 * Math.PI);
  context.stroke();
}

// A 1D solution, with the difference as a red line beneath it, scaled so that `largest` reaches
// the top, and a dot at its largest value.
export function drawLineDifference(canvas, axes, values, lo, hi, difference, largest) {
  const scales = drawLine(canvas, axes, values, lo, hi);
  const [x] = axes;
  const ratio = window.devicePixelRatio || 1;
  const context = canvas.getContext("2d");
  const { px } = scales;
  const span = hi !== lo ? hi - lo : 1;
  const py = (e) => scales.py(lo + (largest > 0 ? e / largest : 0) * span);
  context.strokeStyle = `rgb(${RED})`;
  context.fillStyle = `rgb(${RED})`;
  context.lineWidth = 1.5 * ratio;
  context.beginPath();
  difference.forEach((e, i) => (i ? context.lineTo(px(x[i]), py(e)) : context.moveTo(px(x[i]), py(e))));
  context.stroke();
  const peak = largestAt(difference);
  if (peak < 0 || !(difference[peak] > 0)) return;
  context.beginPath();
  context.arc(px(x[peak]), py(difference[peak]), 3 * ratio, 0, 2 * Math.PI);
  context.fill();
}

// Plots of a sweep. Their labels are plain text, as users name the parameters.

const [WIDTH, HEIGHT] = [460, 300];
const MARGIN = { left: 76, right: 16, top: 12, bottom: 44 };

// Whether values differ only by rounding, so that plotting their range would show noise.
const same = (lo, hi) => hi - lo <= 1e-9 * Math.max(Math.abs(lo), Math.abs(hi));

// Writes numbers with enough digits to tell apart those within a range.
function numberFor(lo, hi) {
  const size = Math.max(Math.abs(lo), Math.abs(hi));
  const digits = same(lo, hi) ? 4 : Math.ceil(Math.log10(size / (hi - lo))) + 2;
  return (v) => String(Number(v.toPrecision(Math.min(15, Math.max(3, digits)))));
}

// Round numbers within a range, up to about `count` of them.
function linearTicks(lo, hi, count = 5) {
  const rough = (hi - lo) / count;
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = power * [1, 2, 5, 10].find((m) => m * power >= rough);
  const ticks = [];
  // Counted in whole steps, so that rounding doesn't build up.
  for (let k = Math.ceil(lo / step); k * step <= hi; k++) ticks.push(k * step);
  return ticks;
}

// A range a little wider than the data, or about a single value.
function padded(values) {
  const [lo, hi] = [Math.min(...values), Math.max(...values)];
  const pad = same(lo, hi) ? Math.abs(lo) / 10 || 1 : 0.05 * (hi - lo);
  return [lo - pad, hi + pad];
}

// Clear a plot and draw its frame and axis labels; return the frame's edges.
function startPlot(target, xLabel, yLabel, margin = MARGIN, height = HEIGHT) {
  target.replaceChildren();
  target.setAttribute("viewBox", `0 0 ${WIDTH} ${height}`);
  const [left, right] = [margin.left, WIDTH - margin.right];
  const [top, bottom] = [margin.top, height - margin.bottom];
  target.append(
    svg("rect", { x: left, y: top, width: right - left, height: bottom - top, class: "frame" }),
    svg("text", { x: (left + right) / 2, y: height - 6, "text-anchor": "middle" }, xLabel),
  );
  const middle = (top + bottom) / 2;
  const turned = { x: 14, y: middle, "text-anchor": "middle", transform: `rotate(-90 14 ${middle})` };
  if (yLabel) target.append(svg("text", turned, yLabel));
  return { left, right, top, bottom };
}

function selectable(mark, { title, select }) {
  mark.append(svg("title", {}, title));
  mark.addEventListener("click", select);
  return mark;
}

// A measure against one parameter, for marks { x, value, title, select }. The measure's axis
// spans at least `least`, so that rounding errors look as small as they are.
export function drawPoints(target, marks, xLabel, yLabel, joined, least = 0) {
  const found = marks.filter((m) => m.value != null);
  const { left, right, top, bottom } = startPlot(target, xLabel, yLabel);
  if (!found.length) return;
  const [x0, x1] = padded(marks.map((m) => m.x));
  let [y0, y1] = padded(found.map((m) => m.value));
  if (y1 - y0 < least) [y0, y1] = [(y0 + y1 - least) / 2, (y0 + y1 + least) / 2];
  const [xText, yText] = [numberFor(x0, x1), numberFor(y0, y1)];
  const px = (x) => left + ((x - x0) / (x1 - x0)) * (right - left);
  const py = (y) => bottom - ((y - y0) / (y1 - y0)) * (bottom - top);
  for (const x of linearTicks(x0, x1)) {
    target.append(
      svg("line", { x1: px(x), x2: px(x), y1: bottom, y2: bottom + 4, class: "tick" }),
      svg("text", { x: px(x), y: bottom + 18, "text-anchor": "middle" }, xText(x)),
    );
  }
  for (const y of linearTicks(y0, y1)) {
    target.append(
      svg("line", { x1: left, x2: right, y1: py(y), y2: py(y), class: "grid" }),
      svg("text", { x: left - 6, y: py(y) + 4, "text-anchor": "end" }, yText(y)),
    );
  }
  if (joined) {
    const line = found.map((m) => `${px(m.x)},${py(m.value)}`).join(" ");
    target.append(svg("polyline", { points: line, class: "series" }));
  }
  const r = found.length > 60 ? 2 : 4;
  for (const m of found) {
    const at = { cx: px(m.x), cy: py(m.value) };
    const mark = svg("g", { class: "mark" });
    // An unseen larger circle makes a point easier to hit.
    mark.append(svg("circle", { ...at, r: r + 5, class: "target" }), svg("circle", { ...at, r }));
    target.append(selectable(mark, m));
  }
}

// A measure over a grid of two parameters, as cells coloured more strongly the larger it is, for marks
// { x, y, value, title, select }. The colour bar carries the measure's name.
export function drawMap(target, marks, xLabel, yLabel, valueLabel) {
  const margin = { ...MARGIN, right: 104 };
  const { left, right, top, bottom } = startPlot(target, xLabel, yLabel, margin);
  const sorted = (key) => [...new Set(marks.map((m) => m[key]))].sort((a, b) => a - b);
  const [xs, ys] = [sorted("x"), sorted("y")];
  const [w, h] = [(right - left) / xs.length, (bottom - top) / ys.length];
  const values = marks.map((m) => m.value).filter((v) => v != null);
  const [lo, hi] = [Math.min(...values), Math.max(...values)];
  const flat = !values.length || same(lo, hi);
  const text = numberFor(lo, hi);
  const [xText, yText] = [numberFor(xs[0], xs.at(-1)), numberFor(ys[0], ys.at(-1))];
  const shade = (f) => `color-mix(in oklab, var(--link-color) ${12 + 88 * f}%, var(--panel-background-color))`;
  const gap = Math.min(w, h) > 8 ? 1 : 0;
  for (const m of marks) {
    const cell = svg("rect", {
      x: left + xs.indexOf(m.x) * w + gap,
      y: bottom - (ys.indexOf(m.y) + 1) * h + gap,
      width: w - 2 * gap,
      height: h - 2 * gap,
      class: m.value == null ? "mark missing" : "mark",
    });
    if (m.value != null) cell.style.fill = shade(flat ? 0.5 : (m.value - lo) / (hi - lo));
    target.append(selectable(cell, m));
  }
  // As many labels as fit.
  const everyX = Math.ceil(48 / w);
  const everyY = Math.ceil(16 / h);
  xs.forEach((x, i) => {
    if (i % everyX) return;
    const at = { x: left + (i + 0.5) * w, y: bottom + 18, "text-anchor": "middle" };
    target.append(svg("text", at, xText(x)));
  });
  ys.forEach((y, j) => {
    if (j % everyY) return;
    const at = { x: left - 6, y: bottom - (j + 0.5) * h + 4, "text-anchor": "end" };
    target.append(svg("text", at, yText(y)));
  });
  if (!values.length) return;
  const steps = flat ? 1 : 24;
  const tall = (bottom - top) / steps;
  for (let k = 0; k < steps; k++) {
    const y = bottom - (k + 1) * tall;
    const step = svg("rect", { x: right + 14, y, width: 12, height: tall + 0.5 });
    step.style.fill = shade(steps > 1 ? k / (steps - 1) : 0.5);
    target.append(step);
  }
  target.append(svg("text", { x: right + 30, y: bottom }, text(lo)));
  if (!flat) target.append(svg("text", { x: right + 30, y: top + 10 }, text(hi)));
  const [x, y] = [WIDTH - 8, (top + bottom) / 2];
  const turned = { x, y, "text-anchor": "middle", transform: `rotate(-90 ${x} ${y})` };
  target.append(svg("text", turned, valueLabel));
}

// Sensitivity indices, a row per parameter, for series { label, values, errors, colour }.
export function drawIndices(target, names, series) {
  const row = 44;
  const longest = Math.max(...names.map((name) => name.length));
  const margin = { left: Math.min(160, 20 + 7 * longest), right: 16, top: 30, bottom: 44 };
  const height = margin.top + margin.bottom + row * names.length;
  const { left, right, top, bottom } = startPlot(target, "share of the measure's variance (1 = all of it)", "", margin, height);
  const ends = series.flatMap((s) =>
    s.values.flatMap((v, i) => [v - (s.errors[i] ?? 0), v + (s.errors[i] ?? 0)]),
  );
  // Estimates can fall a little outside 0 to 1.
  const [x0, x1] = [Math.min(0, ...ends) - 0.02, Math.max(1, ...ends) + 0.02];
  const px = (x) => left + ((x - x0) / (x1 - x0)) * (right - left);
  for (const x of linearTicks(x0, x1)) {
    target.append(
      svg("line", { x1: px(x), x2: px(x), y1: top, y2: bottom, class: "grid" }),
      svg("text", { x: px(x), y: bottom + 18, "text-anchor": "middle" }, String(Number(x.toPrecision(3)))),
    );
  }
  names.forEach((name, i) => {
    const y = top + (i + 0.5) * row;
    target.append(svg("text", { x: left - 8, y: y + 4, "text-anchor": "end" }, name));
    series.forEach((s, k) => {
      const at = y + (k - (series.length - 1) / 2) * 14;
      const [value, error] = [s.values[i], s.errors[i]];
      const mark = svg("g", { class: "index" });
      if (error != null) {
        const span = { x1: px(value - error), x2: px(value + error), y1: at, y2: at };
        mark.append(svg("line", { ...span, stroke: s.colour, "stroke-width": 2 }));
      }
      const interval = error == null ? "" : ` ± ${error.toFixed(3)}`;
      mark.append(
        svg("circle", { cx: px(value), cy: at, r: 5, fill: s.colour }),
        svg("title", {}, `${s.label} index of ${name}: ${value.toFixed(3)}${interval}`),
      );
      target.append(mark);
    });
  });
  series.forEach((s, k) => {
    const x = 14 + 190 * k;
    target.append(
      svg("circle", { cx: x, cy: 14, r: 5, fill: s.colour }),
      svg("text", { x: x + 10, y: 18 }, s.label),
    );
  });
}
