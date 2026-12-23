// The check of a run's error in time (docs/decisions/0015-time-checks.md): solving it once more
// on the same grid with a finer time stepping, and comparing the two at the end time.

const $ = (id) => document.getElementById(id);

// The page's own functions, passed in: api, getJson, setProse, texNumber, duration,
// describeProgress, stopped and refreshRuns.
export function timePanel({
  api, getJson, setProse, texNumber, duration, describeProgress, stopped, refreshRuns,
}) {
  let timer = null;
  let request = 0; // only the latest request may update the panel
  let shown = null; // the run it is for: { name, wallTime }

  function reset() {
    clearTimeout(timer);
    request++;
    shown = null;
    $("time-check").hidden = true;
  }

  function setUp(name, wallTime) {
    shown = { name, wallTime };
    return show();
  }

  // Show the check, starting it first if asked to.
  async function show(start = false) {
    clearTimeout(timer);
    const ticket = ++request;
    const path = `runs/${encodeURIComponent(shown.name)}/time-check`;
    $("check-time").disabled = true;
    let check;
    try {
      check = await (start ? (await api(path, { method: "POST", body: {} })).json() : getJson(path));
    } catch (error) {
      if (ticket !== request) return;
      check = { refused: error.message };
    }
    if (ticket !== request) return;
    render(check);
    if (check.run) refreshRuns(); // the check's run is listed with the others
    if (check.run && !check.comparison && !stopped(check.run)) timer = setTimeout(show, 1000);
  }

  function render({ refused, finer, run, comparison }) {
    $("time-check").hidden = false;
    $("time-check-setup").hidden = Boolean(refused);
    $("time-check-results").replaceChildren();
    if (refused) return ($("time-check-state").textContent = refused);
    const waiting = !run || stopped(run);
    $("check-time").hidden = !waiting;
    $("check-time").disabled = !waiting;
    $("check-time").textContent = run ? "Restart the check" : "Check the error in time";
    const change = finer.dt
      ? `steps at most half as long, of up to $${texNumber(finer.dt)}$`
      : `relative tolerance $${texNumber(finer.rtol)}$ and absolute tolerance $${texNumber(finer.atol)}$`;
    if (comparison) {
      setProse($("time-check-state"), `Compared with ${change}, at the end time:`);
      $("time-check-results").replaceChildren(
        ...Object.keys(comparison.errors).map((name) => {
          const item = document.createElement("li");
          setProse(item, describe(name, comparison));
          return item;
        }),
      );
    } else if (run && !waiting) {
      setProse($("time-check-state"), `Solving with ${change}: ${describeProgress(run)}.`);
    } else {
      const cost = finer.dt
        ? "about twice as long as"
        : "at least as long as, and maybe several times longer than,";
      const failed = run ? "The check's run didn't finish. Open it from the list to see why. " : "";
      setProse($("time-check-state"), `${failed}Solves again with ${change}. ` +
          `That takes ${cost} this run, which took ${duration(shown.wallTime)}.`);
    }
  }

  function describe(name, { errors, rmsErrors, scales, peaks }) {
    const [error, rms, scale, peak] = [errors, rmsErrors, scales, peaks].map((found) => found[name]);
    if (error == null || !scale) {
      return error === 0 ? `$${name}$: no error, as it stays at zero.` : `$${name}$: the difference could not be measured.`;
    }
    const share = error / scale;
    if (share < 1e-12) {
      return (
        `$${name}$: the two solutions agree to rounding error. Either the error is that small, or ` +
        "both took the same steps, which this check can't tell apart."
      );
    }
    if (error < 1e-8 * peak) {
      return (
        `$${name}$: the largest error in time is about $${texNumber(error, 2)}$. That is negligible ` +
        `beside the largest $\\lvert ${name} \\rvert$ during the run, $${texNumber(peak, 2)}$.`
      );
    }
    const size =
      `$${name}$: the largest error in time is about $${texNumber(error, 2)}$, which is ` +
      `$${texNumber(100 * share, 2)}\\%$ of $\\max\\lvert ${name} \\rvert$. Its root mean square is ` +
      `about $${texNumber(rms, 2)}$. `;
    if (share < 1e-3) return `${size}That is small enough for most purposes.`;
    if (share < 0.05) {
      return `${size}If you need better, make the tolerances or the time step smaller.`;
    }
    return (
      `⚠ ${size}That is large: don't rely on this solution's details. Make the tolerances or the ` +
      "time step smaller, and check again. If that doesn't help, the model may amplify tiny " +
      "differences over time, as those that form patterns can."
    );
  }

  $("check-time").addEventListener("click", () => show(true));
  return { reset, setUp };
}
