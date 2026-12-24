// Telling the user when to update, and how (docs/decisions/0021-updates.md).

const LATEST =
  "https://raw.githubusercontent.com/Mar5bar/VisualPDE-Research/main/python/src/visualpde_research/version.py";

const numbers = (version) => /^\d+\.\d+\.\d+$/.test(version) && version.split(".").map(Number);

// Positive if a is newer than b, negative if it is older, and 0 if they match or aren't versions.
export function compareVersions(a, b) {
  const [x, y] = [numbers(a), numbers(b)];
  if (!x || !y) return 0;
  const i = x.findIndex((n, k) => n !== y[k]);
  return i < 0 ? 0 : x[i] - y[i];
}

// The version on GitHub, or null if it can't be found, as the hub must also work offline.
export async function latestVersion() {
  try {
    const response = await fetch(LATEST, { referrerPolicy: "no-referrer", credentials: "omit" });
    return response.ok ? (await response.text()).match(/__version__ = "(.*)"/)[1] : null;
  } catch {
    return null;
  }
}

// What to tell the user about a model that the hub can't read, given the version of its format
// and the hub's, or null if the versions aren't to blame.
export function formatAdvice(model, hub) {
  const order = compareVersions(model, hub);
  if (order > 0) {
    return {
      message:
        "This model comes from a newer version of VisualPDE, and your hub can't read all of it. Update your hub, then open the model again.",
      update: true,
    };
  }
  if (order < 0) {
    return {
      message:
        "This model was exported by an older version of VisualPDE, and your hub can't read all of it. Export it from VisualPDE again.",
      update: false,
    };
  }
  return null;
}
