// Figures and animations of a solution, to save and use elsewhere. They are always drawn on
// white, whatever the page's theme.
import { drawAxes, drawCurve, drawField } from "./plots.js";

const INK = "#222";
const FONT = "Helvetica, Arial, sans-serif";
const plain = (v) => String(Number(v.toPrecision(4)));

// Draw a frame with its axes, title and colour scale, for { axes, values, t, label, lo, hi, colours }.
export function drawFigure(canvas, { axes, values, t, label, lo, hi, colours }) {
  const [x, y] = axes;
  const aspect = y ? (x.at(-1) - x[0]) / (y.at(-1) - y[0]) : 1.8;
  const [width, height] = aspect >= 1 ? [1000, 1000 / aspect] : [1000 * aspect, 1000];
  const box = { left: 130, top: 70, right: 130 + width, bottom: 70 + height };
  // Video encoders need even sizes.
  canvas.width = 2 * Math.ceil((box.right + (y ? 190 : 40)) / 2);
  canvas.height = 2 * Math.ceil((box.bottom + 100) / 2);
  const context = canvas.getContext("2d");
  context.fillStyle = "#fff";
  context.fillRect(0, 0, canvas.width, canvas.height);
  if (y) {
    const field = document.createElement("canvas");
    drawField(field, axes, values, lo, hi, colours);
    context.imageSmoothingEnabled = false;
    context.drawImage(field, box.left, box.top, width, height);
  }
  const range = y ? [y[0], y.at(-1)] : [lo, hi !== lo ? hi : lo + 1];
  const style = { size: 26, ink: INK, font: FONT };
  const scales = drawAxes(context, box, [x[0], x.at(-1)], range, style);
  if (!y) drawCurve(context, x, values, scales, { width: 4, ink: "#1f5fa8" });
  context.fillStyle = INK;
  context.textAlign = "center";
  context.fillText("x", (box.left + box.right) / 2, box.bottom + 80);
  context.textAlign = "left";
  if (y) context.fillText("y", 16, (box.top + box.bottom) / 2);
  context.fillText(`${label} at t = ${plain(t)}`, box.left, 44, canvas.width - box.left - 10);
  if (!y) return;
  const left = box.right + 30;
  for (let i = 0; i < 256; i++) {
    context.fillStyle = `rgb(${colours.subarray(3 * i, 3 * i + 3).join()})`;
    const tall = height / 256;
    context.fillRect(left, box.bottom - (i + 1) * tall, 30, tall + 1);
  }
  context.fillStyle = INK;
  context.fillText(plain(hi), left + 40, box.top + 22);
  context.fillText(plain(lo), left + 40, box.bottom);
}

const VIDEO = ["video/mp4", "video/webm"];

// Record frames, drawn one every `interval` milliseconds, as a video.
export async function recordFrames(frames, interval) {
  const type = VIDEO.find((name) => globalThis.MediaRecorder?.isTypeSupported(name));
  if (!type) throw new Error("This browser can't record animations.");
  const canvas = document.createElement("canvas");
  drawFigure(canvas, frames[0]);
  const recorder = new MediaRecorder(canvas.captureStream(), {
    mimeType: type,
    videoBitsPerSecond: 8e6,
  });
  const parts = [];
  recorder.ondataavailable = (event) => parts.push(event.data);
  const stopped = new Promise((resolve, reject) => {
    recorder.onstop = resolve;
    recorder.onerror = () => reject(new Error("The browser couldn't record the animation."));
  });
  recorder.start();
  for (const frame of frames) {
    drawFigure(canvas, frame);
    await new Promise((done) => setTimeout(done, interval));
  }
  recorder.stop();
  await stopped;
  return new Blob(parts, { type });
}

export const extension = (video) => (video.type.startsWith("video/mp4") ? "mp4" : "webm");
