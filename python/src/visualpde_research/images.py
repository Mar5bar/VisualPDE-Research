"""The images in a spec (``I_S`` and ``I_T``), sampled as the web does."""

from __future__ import annotations

import base64
import io

import numpy as np
from PIL import Image

PREFIX = "data:image/png;base64,"
CHANNELS = "RGBA"


def decode_image(uri: str) -> np.ndarray:
    """Return an image's channels from 0 to 1, with shape (rows, columns, 4), bottom row first."""
    with Image.open(io.BytesIO(base64.b64decode(uri.removeprefix(PREFIX)))) as image:
        return np.asarray(image.convert("RGBA"), dtype=float)[::-1] / 255


def sample(image: np.ndarray, channel: str, across: np.ndarray, up: np.ndarray) -> np.ndarray:
    """Read the nearest pixel at fractions ``across`` and ``up`` the image, held at its edges.

    ``channel`` is one of ``"RGBA"``, or empty for the mean of red, green and blue. An undefined
    fraction gives an undefined value.
    """
    rows, columns, _ = image.shape
    undefined = np.isnan(across) | np.isnan(up)
    across, up = np.where(undefined, 0, across), np.where(undefined, 0, up)
    column = np.clip(np.floor(across * columns), 0, columns - 1).astype(int)
    row = np.clip(np.floor(up * rows), 0, rows - 1).astype(int)
    pixels = image[row, column]
    values = pixels[..., CHANNELS.index(channel)] if channel else pixels[..., :3].mean(axis=-1)
    return np.where(undefined, np.nan, values)
