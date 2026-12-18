// Drawing solutions on canvases, and convergence plots in SVG.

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

// A 1D solution as a line, with its range labelled, at the canvas's displayed size.
export function drawLine(canvas, [x], values, lo, hi) {
  const ratio = window.devicePixelRatio || 1;
  canvas.width = canvas.clientWidth * ratio;
  canvas.height = (canvas.clientWidth / 2) * ratio;
  const context = canvas.getContext("2d");
  const style = getComputedStyle(document.body);
  const pad = 10 * ratio;
  const px = (v) => pad + ((v - x[0]) / (x.at(-1) - x[0])) * (canvas.width - 2 * pad);
  const span = hi !== lo ? hi - lo : 1;
  const py = (v) => canvas.height - pad - ((v - lo) / span) * (canvas.height - 2 * pad);
  context.clearRect(0, 0, canvas.width, canvas.height);
  context.lineWidth = 2 * ratio;
  context.strokeStyle = style.getPropertyValue("--link-color");
  context.beginPath();
  values.forEach((v, i) => (i ? context.lineTo(px(x[i]), py(v)) : context.moveTo(px(x[i]), py(v))));
  context.stroke();
  context.fillStyle = style.getPropertyValue("--soft-text-color");
  context.font = `${12 * ratio}px ${style.fontFamily}`;
  context.fillText(hi.toPrecision(3), pad, pad + 12 * ratio);
  context.fillText(lo.toPrecision(3), pad, canvas.height - pad - 4 * ratio);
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
      out[k] = (1 - w) * values[i] + w * values[i + 1];
    });
    return out;
  }
  const [nx, tx] = [fromAxes[0].length, toAxes[0].length];
  const at = (i, j) => values[j * nx + i];
  cells[1].forEach(([j, wy], l) => {
    cells[0].forEach(([i, wx], k) => {
      const below = (1 - wx) * at(i, j) + wx * at(i + 1, j);
      const above = (1 - wx) * at(i, j + 1) + wx * at(i + 1, j + 1);
      out[l * tx + k] = (1 - wy) * below + wy * above;
    });
  });
  return out;
}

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
  drawLine(canvas, axes, values, lo, hi);
  const [x] = axes;
  const ratio = window.devicePixelRatio || 1;
  const pad = 10 * ratio;
  const context = canvas.getContext("2d");
  const px = (v) => pad + ((v - x[0]) / (x.at(-1) - x[0])) * (canvas.width - 2 * pad);
  const py = (e) => canvas.height - pad - (largest > 0 ? e / largest : 0) * (canvas.height - 2 * pad);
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
