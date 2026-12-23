"""Global sensitivity analysis of a sweep's quantities, using SALib."""

from __future__ import annotations

import warnings
from collections.abc import Mapping
from typing import Any

import numpy as np

from .sweeps import SEED, Sweep

METHODS = ("sobol", "efast")
HARMONICS = 4  # eFAST's interference factor, M


def sensitivity_samples(
    ranges: Mapping[str, tuple[float, float]], method: str = "sobol", n: int = 256, seed: int = 1
) -> dict[str, Any]:
    """Choose the samples of a sweep from which sensitivity indices can be estimated.

    Each parameter is taken to be uniform on its range, and independent of the others.

    Parameters
    ----------
    ranges : dict
        The lowest and highest value of each parameter, by name.
    method : {"sobol", "efast"}, default "sobol"
        ``"sobol"`` needs ``n * (d + 2)`` runs for ``d`` parameters, and ``"efast"`` ``n * d``.
    n : int, default 256
        The base number of samples: a power of 2 for Sobol, and at least 65 for eFAST.
    seed : int, default 1
        Seeds the choice of samples.

    Returns
    -------
    dict
        The ``parameters``, ``samples`` and ``design`` for `write_sweep`.

    Raises
    ------
    ValueError
        If the method, ranges or ``n`` aren't valid.
    ImportError
        If SALib isn't installed (``pip install "visualpde-research[sensitivity]"``).
    """
    from SALib.sample import fast_sampler, sobol

    if method not in METHODS:
        raise ValueError(f"The method must be one of {METHODS}, not {method!r}")
    if len(ranges) < 2:
        raise ValueError("Sensitivity analysis compares two or more parameters")
    if SEED in ranges:
        raise ValueError("A random seed has no sensitivity index: its values aren't ordered")
    for name, (lo, hi) in ranges.items():
        if not lo < hi:
            raise ValueError(f"The range of {name} must increase, not [{lo}, {hi}]")
    design = {
        "type": method,
        "ranges": [[float(lo), float(hi)] for lo, hi in ranges.values()],
        "n": n,
        "seed": seed,
    }
    problem = _problem(list(ranges), design)
    if method == "sobol":
        if n < 2 or n & (n - 1):
            raise ValueError(f"Sobol's method needs n to be a power of 2, not {n}")
        samples = sobol.sample(problem, n, calc_second_order=False, seed=seed)
    else:
        if n <= 4 * HARMONICS**2:
            raise ValueError(f"eFAST needs n to be more than {4 * HARMONICS**2}, not {n}")
        samples = fast_sampler.sample(problem, n, M=HARMONICS, seed=seed)
    return {"parameters": list(ranges), "samples": samples.tolist(), "design": design}


def sensitivity_indices(sweep: Sweep, measure: str | np.ndarray) -> dict[str, Any]:
    """Estimate how much of a measure's variance each parameter explains.

    Parameters
    ----------
    sweep : Sweep
        The results of a sweep whose samples came from `sensitivity_samples`.
    measure : str or numpy.ndarray
        What to judge the sensitivity of: the name of a quantity, for its value at the end, or
        any number for each run, such as the output of `Sweep.measure` or your own calculation.

    Returns
    -------
    dict
        ``first``, the share of the variance due to each parameter alone, and ``total``, the
        share that involves it, including through interactions with others. ``first_error`` and
        ``total_error`` are the half-widths of their 95% confidence intervals, or NaN for eFAST,
        which has no reliable ones. Each is an array in the order of ``sweep.parameters``.

    Raises
    ------
    ValueError
        If the samples weren't chosen for this, a run failed, or the measure never varies.
    ImportError
        If SALib isn't installed.
    """
    from SALib.analyze import fast, sobol

    design = sweep.design
    if design["type"] not in METHODS:
        raise ValueError(f"These samples are a {design['type']}, not chosen for sensitivity")
    name = measure if isinstance(measure, str) else "the measure"
    values = sweep.measure(measure) if isinstance(measure, str) else np.asarray(measure, float)
    if values.shape != (len(sweep.samples),):
        raise ValueError(f"The measure needs a value for each of {len(sweep.samples)} runs")
    if missing := int(np.sum(~np.isfinite(values))):
        raise ValueError(
            f"{missing} of {len(values)} runs have no value of {name}, and the indices need "
            "every one: solve the sweep again, or narrow the ranges"
        )
    if np.ptp(values) <= 1e-9 * np.max(np.abs(values)):
        raise ValueError(
            f"{name[0].upper()}{name[1:]} is the same in every run, so it has no sensitivities"
        )
    problem = _problem(sweep.parameters, design)
    if design["type"] == "sobol":
        found = sobol.analyze(problem, values, calc_second_order=False, seed=design["seed"])
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # about the intervals, which aren't used
            found = fast.analyze(problem, values, M=HARMONICS, seed=design["seed"])
        unknown = np.full(len(sweep.parameters), np.nan)
        found = dict(found) | {"S1_conf": unknown, "ST_conf": unknown}
    keys = {"first": "S1", "first_error": "S1_conf", "total": "ST", "total_error": "ST_conf"}
    return {key: np.asarray(found[name], dtype=float) for key, name in keys.items()}


def _problem(parameters: list[str], design: dict[str, Any]) -> dict[str, Any]:
    return {"num_vars": len(parameters), "names": parameters, "bounds": design["ranges"]}
