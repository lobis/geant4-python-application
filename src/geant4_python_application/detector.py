from __future__ import annotations

import numpy as np

from geant4_python_application import Application
from geant4_python_application.application import Message
from geant4_python_application.fields import FieldMap, rotation_matrix


class Detector:
    def __init__(self, application: Application):
        self._application = application

    def check_overlaps(self, points: int = 1000) -> bool:
        """Whether volumes overlap, as far as ``points`` random points of each tell.

        Small overlaps can be missed; more points find smaller ones.
        """
        return self._application._send_and_recv(
            Message("detector", "check_overlaps", (int(points),), {})
        )

    @property
    def gdml(self) -> str:
        return self._application._send_and_recv(Message("detector", "get_gdml", (), {}))

    @property
    def logical_volumes(self):
        return self._application._send_and_recv(
            Message("detector", "get_logical_volumes", (), {})
        )

    @property
    def physical_volumes(self):
        return self._application._send_and_recv(
            Message("detector", "get_physical_volumes", (), {})
        )

    @property
    def materials(self):
        return self._application._send_and_recv(
            Message("detector", "get_materials", (), {})
        )

    @property
    def sensitive_volumes(self):
        return self._application._send_and_recv(
            Message("detector", "get_sensitive_volumes", (), {})
        )

    @sensitive_volumes.setter
    def sensitive_volumes(self, volumes):
        self._application._send_and_recv(
            Message("detector", "set_sensitive_volumes", (volumes,), {})
        )

    @property
    def magnetic_field(self) -> tuple[float, float, float]:
        """Uniform global magnetic field vector in tesla."""
        return tuple(
            self._application._send_and_recv(
                Message("detector", "get_magnetic_field", (), {})
            )
        )

    @magnetic_field.setter
    def magnetic_field(self, field_tesla: tuple[float, float, float]):
        self._application._send_and_recv(
            Message("detector", "set_magnetic_field", (field_tesla,), {})
        )

    @property
    def electric_field(self) -> tuple[float, float, float]:
        """Uniform global electric field vector in kV/cm."""
        return tuple(
            self._application._send_and_recv(
                Message("detector", "get_electric_field", (), {})
            )
        )

    @electric_field.setter
    def electric_field(self, field_kv_per_cm: tuple[float, float, float]):
        self._application._send_and_recv(
            Message("detector", "set_electric_field", (field_kv_per_cm,), {})
        )

    def set_field_maps(self, *maps: FieldMap) -> Detector:
        """Use fields from ``fields.read_map`` or ``fields.FieldMap``.

        They add up where they overlap, also with ``magnetic_field`` and
        ``electric_field``. Set them before the first run.
        """
        for item in maps:
            if not isinstance(item, FieldMap):
                message = f"expected a FieldMap, not {type(item).__name__}"
                raise TypeError(message)
        self._application._call(
            "detector", "set_field_maps", [item._native() for item in maps]
        )
        return self

    def placement(self, volume: str) -> tuple[np.ndarray, np.ndarray]:
        """Position in cm and rotation matrix of a physical volume in its mother."""
        self._application._call("", "prepare")
        position, rotation = self._application._call(
            "detector", "get_placement", volume
        )
        return 0.1 * np.array(position), np.array(rotation)

    def move(self, volume: str, position=None, rotation=None, *, check: bool = True):
        """Move a physical volume to another place in its mother, between runs.

        ``position`` is in cm, and ``rotation`` a matrix that turns the volume around its
        own origin, see ``motion.rotation``; both replace the previous ones, and ``None``
        keeps them. Everything inside moves along. After an error nothing has moved. This initializes the application, so
        everything that has to be set before the first run has to be set before.
        ``check`` raises an error if the volume overlaps with others then, which
        costs some milliseconds and does not find very small overlaps.
        """
        previous = self.placement(volume)
        if position is None:
            position = previous[0]
        position = np.asarray(position, dtype=float)
        if position.shape != (3,) or not np.all(np.isfinite(position)):
            message = "position must be three numbers"
            raise ValueError(message)
        matrix = None if rotation is None else rotation_matrix(rotation).tolist()
        free = self._application._call(
            "detector", "move_volume", volume, (10 * position).tolist(), matrix
        )
        if check and not free:
            back = previous[1].tolist()
            self._application._call(
                "detector", "move_volume", volume, (10 * previous[0]).tolist(), back
            )
            message = (
                f"volume '{volume}' overlaps with others at {position.tolist()} cm"
            )
            raise RuntimeError(message)

    def material_from_volume(self, volume: str) -> str:
        return self._application._send_and_recv(
            Message("detector", "get_material_from_volume", (volume,), {})
        )

    def logical_volume_from_physical(self, physical: str) -> str:
        return self._application._send_and_recv(
            Message(
                "detector", "get_logical_volume_from_physical_volume", (physical,), {}
            )
        )

    def physical_volumes_from_logical(self, logical: str) -> set[str]:
        return self._application._send_and_recv(
            Message(
                "detector", "get_physical_volumes_from_logical_volume", (logical,), {}
            )
        )
