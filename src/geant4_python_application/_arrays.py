"""Helpers for awkward arrays."""

from __future__ import annotations

import awkward as ak
import numpy as np


def from_numpy(values: np.ndarray) -> ak.Array:
    """``values`` as an awkward array, also if they are no strings at all.

    With NumPy 1, awkward cannot take an array of strings that is empty.
    """
    if values.dtype.kind == "U" and len(values) == 0:
        return ak.Array([""])[:0]
    return ak.Array(values)
