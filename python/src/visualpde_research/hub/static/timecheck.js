// The check of a run's error in time (docs/decisions/0015-time-checks.md): solving it once more
// on the same grid with a finer time stepping, and comparing the two at the end time.

const $ = (id) => document.getElementById(id);

// A smaller relative difference than this is only rounding error.
const SAME = 1e-12;
// The answer to whether the run was accurate enough, from the best to the worst.
const [GOOD, FAIR, UNKNOWN, POOR] = [0, 1, 2, 3];
const VERDICTS = {
  [GOOD]:
    "✓ Yes, this run's time stepping was accurate enough for most purposes: solving more " +
    "carefully barely changed the answer.",
  [FAIR]:
    "This run's time stepping was fairly accurate, but solving more carefully did change the " +
    "answer a little. If you need better, make the tolerances or the time step smaller.",
  [UNKNOWN]: "This check can't say whether this run's time stepping was accurate enough.",
  [POOR]:
    "⚠ No, this run's time stepping wasn't accurate enough: solving more carefully changed the " +
    "answer a lot, so don't rely on this solution's details. Make the tolerances or the time step " +
    "smaller, and check again. If that doesn't help, the model may amplify tiny differences over " +
    "time, as those that form patterns can.",
};

// The page's own functions, passed in: api, getJson, setProse, texNumber, duration,
// describeProgress, stopped and refreshRuns.
export function timePanel({
  api, getJson, setProse, texNumber, duration, describeProgress, stopped, refreshRuns,
}) {
  let timer = null;
  let request = 0; // only the latest request may update the panel
  let shown = null; // the run it is for: { name, attributes }

  function reset() {
    clearTimeout(timer);
    request++;
    shown = null;
    $("time-check").hidden = true;
  }

  function setUp(name, attributes) {
    shown = { name, attributes };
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
    const change = settings(finer);
    if (comparison) {
      const names = Object.keys(comparison.errors);
      const worst = Math.max(...names.map((name) => grade(name, comparison)));
      setProse(
        $("time-check-state"),
        `${VERDICTS[worst]} This run used ${settings(shown.attributes)}. The check used ${change}. ` +
          "At the end time, this run's error from its time stepping is:",
      );
      $("time-check-results").replaceChildren(
        ...names.map((name) => {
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
          `That takes ${cost} this run, which took ${duration(shown.attributes.wallTime)}.`);
    }
  }

  function settings({ dt, rtol, atol }) {
    return dt
      ? `time steps of up to $${texNumber(dt)}$`
      : `relative tolerance $${texNumber(rtol)}$ and absolute tolerance $${texNumber(atol)}$`;
  }

  // How far this run can be trusted for one species, as an index into VERDICTS.
  function grade(name, { errors, scales, peaks }) {
    const [error, scale, peak] = [errors, scales, peaks].map((found) => found[name]);
    if (error === 0 && !scale) return GOOD;
    if (error == null || !scale || error / scale < SAME) return UNKNOWN;
    if (error < 1e-8 * peak || error / scale < 1e-3) return GOOD;
    return error / scale < 0.05 ? FAIR : POOR;
  }

  function describe(name, { errors, rmsErrors, scales, peaks }) {
    const [error, rms, scale, peak] = [errors, rmsErrors, scales, peaks].map((found) => found[name]);
    if (error == null || !scale) {
      return error === 0 ? `$${name}$: none, as it stays at zero.` : `$${name}$: it could not be measured.`;
    }
    const share = error / scale;
    if (share < SAME) {
      return (
        `$${name}$: no difference beyond rounding error. Either the error is that small, or ` +
        "both took the same steps, which this check can't tell apart."
      );
    }
    if (error < 1e-8 * peak) {
      return (
        `$${name}$: at most about $${texNumber(error, 2)}$. That is negligible ` +
        `beside the largest $\\lvert ${name} \\rvert$ during the run, $${texNumber(peak, 2)}$.`
      );
    }
    return (
      `$${name}$: at most about $${texNumber(error, 2)}$, which is $${texNumber(100 * share, 2)}\\%$ ` +
      `of $\\max\\lvert ${name} \\rvert$ (root mean square: about $${texNumber(rms, 2)}$).`
    );
  }

  $("check-time").addEventListener("click", () => show(true));
  return { reset, setUp };
}
