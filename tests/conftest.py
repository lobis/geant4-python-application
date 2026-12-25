from __future__ import annotations

import os
import time

import pytest
import requests

COMPLEX_GDML = "https://raw.githubusercontent.com/rest-for-physics/restG4/dc3a8f42cea4978206a13325261fa85ec1b26261/examples/13.IAXO/geometry/setup.gdml"


@pytest.fixture(scope="module")
def tests_directory() -> str:
    return os.path.dirname(os.path.realpath(__file__))


@pytest.fixture(scope="session")
def complex_gdml() -> str:
    """The IAXO geometry of restG4; an error page of the server is not taken for it."""
    for wait in (2, 5, 15, 30, None):
        try:
            response = requests.get(COMPLEX_GDML, timeout=30)
            response.raise_for_status()
            if "<gdml" in response.text:
                return response.text
            error = RuntimeError(f"no GDML at {COMPLEX_GDML}")
        except requests.RequestException as e:
            error = e
        if wait is not None:
            time.sleep(wait)
    raise error
