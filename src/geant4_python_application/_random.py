"""Random numbers of the functions that take a seed."""

from __future__ import annotations

import numpy as np

from geant4_python_application.transport import _checks

# one number per use
BROADEN, EVENT_TIMES, ADD_TIMES, ISOTROPIC, MUONS, DECAY_SOURCE = range(1, 7)


def generator(seed, use: int) -> np.random.Generator:
    """The same seed must not give the same random numbers to the times and the
    directions of the same particles."""
    if seed is None or isinstance(seed, np.random.Generator):
        return np.random.default_rng(seed)
    return np.random.default_rng([use, _checks.count(seed, "the seed", 0)])
