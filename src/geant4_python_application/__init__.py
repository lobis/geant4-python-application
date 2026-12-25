from __future__ import annotations

import importlib.util

from geant4_python_application import transport as transport
from geant4_python_application._version import version, version_tuple

__version__ = version
__version__tuple__ = version_tuple

__all__ = ["__version__", "__version__tuple__", "transport", "version"]

if importlib.util.find_spec("geant4_python_application._geant4_application"):
    from geant4_python_application import activation as activation
    from geant4_python_application import cad as cad
    from geant4_python_application import cosmic as cosmic
    from geant4_python_application import cross_sections as cross_sections
    from geant4_python_application import distributed as distributed
    from geant4_python_application import endf as endf
    from geant4_python_application import fields as fields
    from geant4_python_application import geometry as geometry
    from geant4_python_application import io as io
    from geant4_python_application import motion as motion
    from geant4_python_application import optical as optical
    from geant4_python_application import response as response
    from geant4_python_application import sources as sources
    from geant4_python_application._geant4_application import (
        awkward_version,
        geant4_version,
        pybind11_version,
    )
    from geant4_python_application.application import Application
    from geant4_python_application.detector import Detector
    from geant4_python_application.files.datasets import (
        application_data_directory as data_directory,
    )
    from geant4_python_application.files.datasets import install_datasets
    from geant4_python_application.files.directories import application_directory
    from geant4_python_application.gdml import basic_gdml
    from geant4_python_application.generator import Generator
    from geant4_python_application.scoring import NativeScoringMesh, Scoring
    from geant4_python_application.tallies import Tallies, TallyResult

    __all__ += [
        "Application",
        "Detector",
        "Generator",
        "NativeScoringMesh",
        "Scoring",
        "Tallies",
        "TallyResult",
        "activation",
        "application_directory",
        "awkward_version",
        "basic_gdml",
        "cad",
        "cosmic",
        "cross_sections",
        "data_directory",
        "distributed",
        "endf",
        "fields",
        "geant4_version",
        "geometry",
        "install_datasets",
        "io",
        "motion",
        "optical",
        "pybind11_version",
        "response",
        "sources",
    ]
else:

    def __getattr__(name: str):
        message = f"module {__name__!r} has no attribute {name!r}"
        if not name.startswith("_"):
            message += (
                "; this installation was built without Geant4 and only provides "
                "the native engine, geant4_python_application.transport"
            )
        raise AttributeError(message)
