"""CAD import: triangle meshes to tessellated solids in GDML.

A typical use reads one file per component, moves the parts and builds the world::

    parts = cad.read_mesh("housing.stl") + cad.read_mesh("crystals.obj", unit="cm")
    parts[0] = parts[0].moved(position=(0, 0, 50), rotation=(0, 90, 0))
    gdml = cad.assembly_gdml(
        parts,
        {"housing": "G4_Al", "crystal": {"formula": "NaI", "density": 3.67}},
    )
    with Application(gdml=gdml) as app: ...

STL, OBJ and PLY need nothing but numpy. STEP needs the optional package gmsh.

Geant4 only prints a warning for a tessellated solid that is open or inside out, and
then gives wrong results. ``assembly_gdml`` therefore repairs what can be repaired and
refuses the rest. ``check_mesh`` shows what is wrong with a part.

The time Geant4 needs to build a tessellated solid grows with the square of the number
of facets: a sphere of 50 000 facets took 5 s, one of 200 000 facets 45 s. Export
large models with a coarser tolerance.
"""

from __future__ import annotations

import codecs

import re
import struct
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from xml.sax.saxutils import quoteattr

import numpy as np

from geant4_python_application.transport._isotopes import SYMBOLS

_UNITS_MM = {
    "um": 1e-3,
    "mm": 1.0,
    "cm": 10.0,
    "m": 1000.0,
    "in": 25.4,
    "ft": 304.8,
}

# Geant4 drops facets that are lower than its surface tolerance of 1e-9 mm.
_MIN_FACET_HEIGHT_MM = 2e-9

# Files store vertices in single precision or with about 7 digits, so the same corner
# may differ slightly between two facets.
_WELD_TOLERANCE = 1e-6


def mesh_to_gdml(
    vertices: list[tuple[float, float, float]],
    faces: list[tuple[int, int, int]],
    *,
    name: str = "cad_solid",
    material: str = "G4_WATER",
    world_size_mm: float = 1000.0,
    unit: str = "mm",
) -> str:
    """Return the GDML of one mesh in a world, exactly as given.

    Nothing is checked or repaired: a mesh that is open or inside out gives wrong
    results. ``assembly_gdml`` does check. ``world_size_mm`` is in units of ``unit``.
    """
    if len(vertices) == 0 or len(faces) == 0:
        msg = "vertices and faces must be non-empty"
        raise ValueError(msg)
    pos_lines = []
    for i, (x, y, z) in enumerate(vertices):
        pos_lines.append(
            f'  <position name="v{i}" unit="{unit}" x="{x}" y="{y}" z="{z}" />'
        )
    tri_lines = []
    for a, b, c in faces:
        if min(a, b, c) < 0 or max(a, b, c) >= len(vertices):
            msg = f"face index out of range: {(a, b, c)}"
            raise ValueError(msg)
        tri_lines.append(
            f'   <triangular vertex1="v{a}" vertex2="v{b}" vertex3="v{c}" />'
        )
    positions = "\n".join(pos_lines)
    triangles = "\n".join(tri_lines)
    return f"""<?xml version="1.0" encoding="UTF-8" ?>
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">
 <define>
{positions}
  <position name="cadpos" unit="{unit}" x="0" y="0" z="0" />
 </define>
 <materials>
  <element Z="1" formula="H" name="H"><atom value="1.0"/></element>
 </materials>
 <solids>
  <box lunit="{unit}" name="world" x="{world_size_mm}" y="{world_size_mm}" z="{world_size_mm}" />
  <tessellated aunit="degree" lunit="{unit}" name="{name}">
{triangles}
  </tessellated>
 </solids>
 <structure>
  <volume name="CadVolume">
   <materialref ref="{material}"/>
   <solidref ref="{name}"/>
  </volume>
  <volume name="World">
   <materialref ref="G4_AIR"/>
   <solidref ref="world"/>
   <physvol name="cad">
    <volumeref ref="CadVolume"/>
    <positionref ref="cadpos"/>
   </physvol>
  </volume>
 </structure>
 <setup name="Default" version="1.0"><world ref="World"/></setup>
</gdml>
"""


def cube_mesh(size_mm: float = 100.0) -> tuple[list, list]:
    """Return (vertices, faces) for an axis-aligned cube centred at origin."""
    h = size_mm / 2.0
    v = [
        (-h, -h, -h),
        (h, -h, -h),
        (h, h, -h),
        (-h, h, -h),
        (-h, -h, h),
        (h, -h, h),
        (h, h, h),
        (-h, h, h),
    ]
    f = [
        (0, 2, 1),
        (0, 3, 2),  # -z
        (4, 5, 6),
        (4, 6, 7),  # +z
        (0, 5, 4),
        (0, 1, 5),  # -y
        (3, 6, 2),
        (3, 7, 6),  # +y
        (0, 7, 3),
        (0, 4, 7),  # -x
        (1, 6, 5),
        (1, 2, 6),  # +x
    ]
    return v, f


def stl_ascii_to_gdml(stl_text: str, **kwargs) -> str:
    """Parse minimal ASCII STL (facet normal/vertex lines) into GDML."""
    verts: list[tuple[float, float, float]] = []
    index: dict[tuple[float, float, float], int] = {}
    faces: list[tuple[int, int, int]] = []
    cur: list[int] = []
    for line in stl_text.splitlines():
        s = line.strip().split()
        if len(s) >= 4 and s[0] == "vertex":
            p = (float(s[1]), float(s[2]), float(s[3]))
            if p not in index:
                index[p] = len(verts)
                verts.append(p)
            cur.append(index[p])
            if len(cur) == 3:
                faces.append((cur[0], cur[1], cur[2]))
                cur = []
    if not faces:
        msg = "no facets parsed from STL text"
        raise ValueError(msg)
    return mesh_to_gdml(verts, faces, **kwargs)


@dataclass
class Part:
    """A triangle mesh with a name. Lengths are in mm.

    ``faces`` holds three vertex indices per facet, counterclockwise seen from
    outside. ``material`` is the material name found in the file, if there is one.
    """

    name: str
    vertices: np.ndarray
    faces: np.ndarray
    material: str | None = None

    def __post_init__(self):
        self.vertices = np.asarray(self.vertices, dtype=float)
        self.faces = np.asarray(self.faces)
        if self.vertices.ndim != 2 or self.vertices.shape[1] != 3:
            msg = f"part {self.name!r}: vertices must have the shape (n, 3)"
            raise ValueError(msg)
        if self.faces.ndim != 2 or self.faces.shape[1] != 3 or len(self.faces) == 0:
            msg = f"part {self.name!r}: faces must have the shape (n, 3) with n > 0"
            raise ValueError(msg)
        if not np.issubdtype(self.faces.dtype, np.integer):
            msg = f"part {self.name!r}: faces must hold integers"
            raise ValueError(msg)
        self.faces = self.faces.astype(np.int64)
        if self.faces.min() < 0 or self.faces.max() >= len(self.vertices):
            msg = f"part {self.name!r}: a face refers to a vertex that does not exist"
            raise ValueError(msg)
        if not np.isfinite(self.vertices).all():
            msg = f"part {self.name!r}: vertices must be finite numbers"
            raise ValueError(msg)

    @property
    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        """Lowest and highest x, y, z of the facets in mm."""
        used = self.vertices[self.faces]
        return used.min(axis=(0, 1)), used.max(axis=(0, 1))

    @property
    def volume(self) -> float:
        """Enclosed volume in mm3, negative for a mesh that is inside out."""
        return float(_signed_volumes(self.vertices, self.faces).sum())

    def moved(
        self,
        position: Sequence[float] = (0.0, 0.0, 0.0),
        rotation: Sequence[float] = (0.0, 0.0, 0.0),
        *,
        scale: float = 1.0,
        name: str | None = None,
    ) -> Part:
        """Return a copy that is scaled, then rotated, then shifted.

        ``rotation`` holds the angles in degrees by which the part turns about the
        fixed x, then y, then z axis (right-handed). Scaling and rotation are about
        the origin of the file's coordinates, which need not be the centre of the
        part. ``position`` is the shift in mm. Give a new ``name`` to place the same
        part more than once.
        """
        if not (np.isfinite(scale) and scale > 0):
            msg = f"scale must be positive, not {scale}"
            raise ValueError(msg)
        shift = _three_numbers(position, "position")
        x, y, z = np.radians(_three_numbers(rotation, "rotation"))
        about_x = [[1, 0, 0], [0, np.cos(x), -np.sin(x)], [0, np.sin(x), np.cos(x)]]
        about_y = [[np.cos(y), 0, np.sin(y)], [0, 1, 0], [-np.sin(y), 0, np.cos(y)]]
        about_z = [[np.cos(z), -np.sin(z), 0], [np.sin(z), np.cos(z), 0], [0, 0, 1]]
        matrix = np.array(about_z) @ np.array(about_y) @ np.array(about_x)
        return replace(
            self,
            name=self.name if name is None else name,
            vertices=scale * self.vertices @ matrix.T + shift,
            faces=self.faces.copy(),
        )


@dataclass(frozen=True)
class MeshReport:
    """What ``check_mesh`` found in a part.

    ``flipped_facets``, ``degenerate_facets`` and ``duplicate_facets`` count what
    ``repair_mesh`` turns around or removes. ``shells`` is the number of separate
    closed surfaces. ``volume`` (mm3) and ``bounds`` (mm) are those of the repaired
    mesh. ``problems`` lists in words what cannot be repaired; it is empty for a
    usable part.
    """

    facets: int
    shells: int
    flipped_facets: int
    degenerate_facets: int
    duplicate_facets: int
    open_edges: int
    volume: float
    bounds: tuple[np.ndarray, np.ndarray]
    problems: tuple[str, ...]

    @property
    def watertight(self) -> bool:
        """Whether every edge is shared by an even number of facets."""
        return self.open_edges == 0


def read_mesh(path: str | Path, unit: str = "mm", *, split: bool = True) -> list[Part]:
    """Read an STL, OBJ or PLY file into a list of parts, in mm.

    These formats do not store a unit reliably, so ``unit`` says what the numbers in
    the file mean: "um", "mm", "cm", "m", "in" or "ft".

    A part is one ``solid`` of an ASCII STL file, or one object (``o``) of an OBJ
    file, or one group (``g``) if the OBJ file has no objects. Binary STL and PLY
    files hold a single part. Several parts get their names from the file, and
    repeated names are numbered. A file with one part gives the part the name of the
    file, because exporters often write a comment in place of a name. ``split=False``
    joins everything into one part; use it if the file has one solid or group per
    surface patch, which would leave every part open.

    Polygons are cut into triangles and equal vertices are merged. Facets are left as
    they are in the file; see ``check_mesh`` and ``repair_mesh``. Colours, texture
    coordinates and normals are ignored. An OBJ material name (``usemtl``) is kept if
    the part uses just one.
    """
    path = Path(path)
    if unit not in _UNITS_MM:
        msg = f"unknown unit {unit!r}, use one of {', '.join(_UNITS_MM)}"
        raise ValueError(msg)
    readers = {".stl": _read_stl, ".obj": _read_obj, ".ply": _read_ply}
    suffix = path.suffix.lower()
    if suffix in {".step", ".stp"}:
        msg = "read_mesh reads triangle meshes; use read_step for STEP files"
        raise ValueError(msg)
    if suffix not in readers:
        msg = f"cannot read {path.name!r}: the file must end in .stl, .obj or .ply"
        raise ValueError(msg)
    try:
        pieces = readers[suffix](path.read_bytes())
    except ValueError as error:
        msg = f"cannot read {path.name!r}: {error}"
        raise ValueError(msg) from error
    if not pieces:
        msg = f"cannot read {path.name!r}: it has no facets"
        raise ValueError(msg)
    if not split and len(pieces) > 1:
        offsets = np.cumsum([0] + [len(vertices) for _, vertices, _, _ in pieces])
        materials = {material for *_, material in pieces}
        joined = (
            "",
            np.concatenate([vertices for _, vertices, _, _ in pieces]),
            np.concatenate([faces + n for (_, _, faces, _), n in zip(pieces, offsets)]),
            materials.pop() if len(materials) == 1 else None,
        )
        pieces = [joined]
    if len(pieces) == 1:
        names = _unique_names([path.stem], path.stem)
    else:
        names = _unique_names([piece[0] for piece in pieces], path.stem)
    parts = []
    for name, (_, vertices, faces, material) in zip(names, pieces):
        part = Part(name, vertices * _UNITS_MM[unit], faces, material)
        part.vertices, part.faces = _merge_equal(part.vertices, part.faces)
        parts.append(part)
    return parts


def read_step(path: str | Path, tolerance: float = 0.1) -> list[Part]:
    """Read a STEP file through the optional package gmsh, one part per solid, in mm.

    ``tolerance`` is the wanted largest distance in mm between a curved surface and
    its facets. It sets the element sizes of gmsh and is an estimate, not a
    guarantee; compare ``Part.volume`` for two tolerances. Small values give many
    facets, on flat faces too.

    A part has the name of its solid in the file (the last component of the assembly
    path), or the name of the file followed by a number. Materials are not read.

    This function was written from the gmsh documentation and tested with a stand-in
    for gmsh only, never with the real package.
    """
    try:
        import gmsh
    except ImportError as error:
        msg = (
            "reading STEP files needs gmsh: pip install gmsh. Or export the parts as "
            "STL from the CAD program and use read_mesh"
        )
        raise ImportError(msg) from error
    path = Path(path)
    if not path.is_file():
        msg = f"no such file: {path}"
        raise FileNotFoundError(msg)
    if not (np.isfinite(tolerance) and tolerance > 0):
        msg = f"tolerance must be positive, not {tolerance}"
        raise ValueError(msg)
    if gmsh.isInitialized():
        msg = "gmsh is already in use; call gmsh.finalize() before read_step"
        raise RuntimeError(msg)

    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Geometry.OCCImportLabels", 1)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.add("step")
        gmsh.model.occ.importShapes(str(path))
        gmsh.model.occ.synchronize()
        solids = gmsh.model.getEntities(3)
        if not solids:
            msg = f"{path.name!r} has no solids, only surfaces or curves"
            raise ValueError(msg)

        box = np.array(gmsh.model.getBoundingBox(-1, -1))
        size = float(np.linalg.norm(box[3:] - box[:3]))
        # A chord of length c on a circle of radius r is c^2 / (8 r) away from it. A
        # number of elements per turn covers r < size / 2, the largest element size
        # covers the flatter arcs.
        radius = size / 2
        turn = np.pi / np.arccos(1 - min(tolerance / radius, 0.5))
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", int(np.ceil(turn)))
        gmsh.option.setNumber("Mesh.MeshSizeMax", 2 * np.sqrt(size * tolerance))
        gmsh.model.mesh.generate(2)

        node_tags, coordinates, _ = gmsh.model.mesh.getNodes(
            returnParametricCoord=False
        )
        order = np.argsort(node_tags)
        node_tags = np.asarray(node_tags)[order]
        vertices = np.asarray(coordinates, dtype=float).reshape(-1, 3)[order]
        labels, meshes = [], []
        for dimension, tag in solids:
            labels.append(gmsh.model.getEntityName(dimension, tag).split("/")[-1])
            surfaces = gmsh.model.getBoundary(
                [(dimension, tag)], combined=True, oriented=False
            )
            triangle = 2
            corners = [
                gmsh.model.mesh.getElementsByType(triangle, surface)[1]
                for _, surface in surfaces
            ]
            faces = np.concatenate(corners) if corners else np.zeros(0, dtype=int)
            if len(faces) == 0:
                msg = f"gmsh made no facets for solid {tag} of {path.name!r}"
                raise ValueError(msg)
            meshes.append(np.searchsorted(node_tags, faces).reshape(-1, 3))
    finally:
        gmsh.finalize()
    return [
        Part(name, *_merge_equal(vertices, faces))
        for name, faces in zip(_unique_names(labels, path.stem), meshes)
    ]


def check_mesh(part: Part) -> MeshReport:
    """Say whether a part can be used as a solid, and what ``repair_mesh`` would do.

    Not detected in general: a surface that cuts through itself. Shells that cut
    through each other are found only if one of the sampled facets shows it.
    """
    return _repair(part)[1]


def repair_mesh(part: Part, *, allow_defects: bool = False) -> Part:
    """Return a clean copy of a part that Geant4 can use as a tessellated solid.

    Merges vertices that differ by rounding only, removes facets without area and
    duplicate facets, turns facets around that disagree with their neighbours, and
    turns shells around so that the outside is outside and cavities are cavities.
    Anything else raises a ValueError. With ``allow_defects=True`` it is a warning
    instead: Geant4 will run, but particles that meet the defect are tracked wrongly,
    and cavities are not told from solids in a part with holes.
    """
    repaired, report = _repair(part)
    if report.problems:
        msg = f"part {part.name!r} is not a usable solid: {'; '.join(report.problems)}"
        if not allow_defects or report.volume <= 0 or len(repaired.faces) == 0:
            raise ValueError(msg)
        warnings.warn(msg, stacklevel=2)
    return repaired


def assembly_gdml(
    parts: Sequence[Part],
    materials: Mapping[str, str | Mapping] | None = None,
    *,
    default_material: str | Mapping | None = None,
    world_material: str | Mapping = "G4_AIR",
    margin_mm: float = 100.0,
    world_size_mm: float | Sequence[float] | None = None,
    allow_defects: bool = False,
) -> str:
    """Build the GDML of a world that contains all parts, for ``Application(gdml=)``.

    ``materials`` maps the name of a part, or a material name found in the file
    (``Part.material``), to the material to use; the part's name comes first. A
    material is a Geant4 name such as "G4_Al", or a compound given as
    ``{"formula": "NaI", "density": 3.67}`` with the density in g/cm3 and whole
    numbers of atoms; "name" is optional. Parts not listed get ``default_material``,
    and without a default they are an error.

    The physical volume of a part has the name of the part, which is what
    ``events.track.step.volume`` and ``Scoring`` use. Its logical volume is called
    ``<name>_volume``. Geant4 may print "some facets have wrong orientation" for a part
    with two shells that touch along an edge; the results are still right.

    The world is a box centred on the origin that leaves ``margin_mm`` on every side
    of the parts, or has the full side length(s) ``world_size_mm``. Particle sources
    have to be inside it. Every part goes through ``repair_mesh``.

    All parts are placed side by side in the world, so they must not overlap, and a
    part cannot be embedded in the material of another one: cut the hole in the CAD
    program first. Overlapping bounding boxes are fine. After ``app.initialize()``,
    ``app.detector.check_overlaps()`` looks for overlaps at random points, so it can
    miss small ones (more ``points`` find smaller ones), and
    ``app.command("/geometry/test/run")`` prints which ones and where.
    """
    parts = list(parts)
    if not parts:
        msg = "an assembly needs at least one part"
        raise ValueError(msg)
    materials = dict(materials or {})
    seen: set[str] = set()
    for part in parts:
        _check_name(part.name)
        if part.name in seen:
            msg = (
                f"two parts are called {part.name!r}; volumes are scored by name, so "
                "rename one, for example with part.moved(name=...)"
            )
            raise ValueError(msg)
        seen.add(part.name)
    unknown = set(materials) - seen - {part.material for part in parts}
    if unknown:
        msg = (
            f"no part or file material is called {', '.join(sorted(unknown))}; "
            f"the parts are {', '.join(sorted(seen))}"
        )
        raise ValueError(msg)

    definitions: dict[str, str] = {}
    chosen = []
    for part in parts:
        if part.name in materials:
            choice = materials[part.name]
        elif part.material in materials:
            choice = materials[part.material]
        else:
            choice = default_material
        if choice is None:
            msg = (
                f"part {part.name!r} has no material; list it in materials or give a "
                "default_material"
            )
            raise ValueError(msg)
        chosen.append(_material_name(choice, definitions))
    world_name = _material_name(world_material, definitions)

    parts = [repair_mesh(part, allow_defects=allow_defects) for part in parts]
    reach = np.max([np.abs(part.bounds).max(axis=0) for part in parts], axis=0)
    if world_size_mm is None:
        if not (np.isfinite(margin_mm) and margin_mm > 0):
            msg = f"margin_mm must be positive, not {margin_mm}"
            raise ValueError(msg)
        world = 2 * (reach + margin_mm)
    else:
        world = np.broadcast_to(np.asarray(world_size_mm, dtype=float), 3)
        if not (np.isfinite(world).all() and (world > 2 * reach).all()):
            needed = ", ".join(f"{2 * r:g}" for r in reach)
            msg = f"the parts need a world larger than ({needed}) mm around the origin"
            raise ValueError(msg)

    positions, solids, volumes, placements = [], [], [], []
    for i, (part, material) in enumerate(zip(parts, chosen)):
        volume = quoteattr(f"{part.name}_volume")
        solid = quoteattr(f"{part.name}_solid")
        positions += [
            f'<position name="p{i}v{j}" unit="mm" x="{x!r}" y="{y!r}" z="{z!r}"/>'
            for j, (x, y, z) in enumerate(part.vertices.tolist())
        ]
        solids += [f'<tessellated aunit="deg" lunit="mm" name={solid}>']
        solids += [
            f'<triangular vertex1="p{i}v{a}" vertex2="p{i}v{b}" vertex3="p{i}v{c}"/>'
            for a, b, c in part.faces.tolist()
        ]
        solids += ["</tessellated>"]
        volumes += [
            f"<volume name={volume}>",
            f"<materialref ref={quoteattr(material)}/>",
            f"<solidref ref={solid}/>",
            "</volume>",
        ]
        placements += [
            f"<physvol name={quoteattr(part.name)}><volumeref ref={volume}/></physvol>"
        ]
    x, y, z = world.tolist()
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        "<gdml>",
        "<define>",
        *positions,
        "</define>",
        "<materials>",
        *definitions.values(),
        "</materials>",
        "<solids>",
        f'<box lunit="mm" name="World_solid" x="{x!r}" y="{y!r}" z="{z!r}"/>',
        *solids,
        "</solids>",
        "<structure>",
        *volumes,
        '<volume name="World">',
        f"<materialref ref={quoteattr(world_name)}/>",
        '<solidref ref="World_solid"/>',
        *placements,
        "</volume>",
        "</structure>",
        '<setup name="Default" version="1.0"><world ref="World"/></setup>',
        "</gdml>",
        "",
    ]
    return "\n".join(lines)


def _three_numbers(values: Sequence[float], what: str) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    if array.shape != (3,) or not np.isfinite(array).all():
        msg = f"{what} must be three finite numbers, not {values!r}"
        raise ValueError(msg)
    return array


# Names and materials


def _unique_names(names: list[str], fallback: str) -> list[str]:
    """Make names that GDML accepts, and number the repeated ones."""
    result: list[str] = []
    for raw in names:
        # The GDML reader evaluates [ ] and cuts names at "0x".
        name = " ".join(raw.replace("[", "(").replace("]", ")").split())
        name = name.replace("0x", "0X") or fallback
        candidate, number = name, 1
        while candidate in result:
            number += 1
            candidate = f"{name}_{number}"
        result.append(candidate)
    return result


def _check_name(name: str) -> None:
    if not name or name != " ".join(name.split()):
        msg = f"part name {name!r} is empty or has unusual spaces"
        raise ValueError(msg)
    if any(text in name for text in ("[", "]", "0x")):
        msg = f"part name {name!r}: Geant4 changes names with [, ] or 0x"
        raise ValueError(msg)
    if name in {"World", "World_PV"}:
        msg = f"part name {name!r} is taken by the world volume"
        raise ValueError(msg)


def _material_name(choice: str | Mapping, definitions: dict[str, str]) -> str:
    """Return the name of a material and add its GDML to ``definitions``."""
    if isinstance(choice, str):
        if not choice.startswith("G4_"):
            msg = (
                f"unknown material {choice!r}: use a Geant4 name such as 'G4_Al' or "
                "{'formula': 'NaI', 'density': 3.67}"
            )
            raise ValueError(msg)
        return choice
    if not {"formula", "density"} <= set(choice) <= {"formula", "density", "name"}:
        msg = f"a material needs 'formula' and 'density' (g/cm3), not {dict(choice)}"
        raise ValueError(msg)
    density = float(choice["density"])
    if not (np.isfinite(density) and density > 0):
        msg = f"density must be positive, not {density}"
        raise ValueError(msg)
    name = choice.get("name", f"{choice['formula']}_{density:g}")
    _check_name(name)
    if name.startswith("G4_"):
        msg = f"material name {name!r}: names with G4_ belong to Geant4"
        raise ValueError(msg)
    atoms = "".join(
        f'<composite n="{count}" ref="{symbol}"/>'
        for symbol, count in _parse_formula(choice["formula"]).items()
    )
    text = (
        f"<material name={quoteattr(name)}>"
        f'<D unit="g/cm3" value="{density!r}"/>{atoms}</material>'
    )
    if definitions.setdefault(name, text) != text:
        msg = f"material {name!r} is defined in two different ways"
        raise ValueError(msg)
    return name


def _parse_formula(formula: str) -> dict[str, int]:
    """Count the atoms in a formula such as "Ca(OH)2"."""
    tokens = re.findall(r"([A-Z][a-z]?|\(|\))(\d*)", formula)
    if not tokens or "".join(a + b for a, b in tokens) != formula:
        msg = (
            f"cannot read the formula {formula!r}: write element symbols with whole "
            "numbers of atoms, such as 'Lu2SiO5'"
        )
        raise ValueError(msg)
    levels: list[dict[str, int]] = [{}]
    for symbol, digits in tokens:
        count = int(digits or 1)
        if symbol == "(" and not digits:
            levels.append({})
            continue
        if count == 0 or symbol == "(" or (symbol == ")" and len(levels) == 1):
            msg = f"cannot read the formula {formula!r}"
            raise ValueError(msg)
        if symbol != ")" and symbol not in SYMBOLS:
            msg = f"unknown element {symbol!r} in the formula {formula!r}"
            raise ValueError(msg)
        group = levels.pop() if symbol == ")" else {symbol: 1}
        for element, number in group.items():
            levels[-1][element] = levels[-1].get(element, 0) + number * count
    if len(levels) != 1 or not levels[0]:
        msg = f"cannot read the formula {formula!r}"
        raise ValueError(msg)
    return levels[0]


# File formats. The readers return (name, vertices, faces, material) for every part.


def _soup(name: str, corners: np.ndarray) -> tuple:
    """Return a piece made of unconnected triangles."""
    corners = np.asarray(corners, dtype=float).reshape(-1, 3)
    return name, corners, np.arange(len(corners)).reshape(-1, 3), None


def _read_stl(data: bytes) -> list[tuple]:
    # Many binary files start with "solid", so the length decides: 80 bytes of
    # header, the number of facets, 50 bytes per facet. In a text file the four bytes
    # of the number would be characters, that is more than 10^8 facets.
    if data.startswith(codecs.BOM_UTF8):
        data = data[3:]
    count = struct.unpack_from("<I", data, 80)[0] if len(data) >= 84 else -1
    if count >= 0 and len(data) == 84 + 50 * count:
        binary = True
    else:
        start = data[:1000].lstrip().lower()
        binary = not (start.startswith(b"solid") and b"\0" not in data[:1000])
    if not binary:
        return _read_stl_ascii(data.decode("utf-8", errors="replace"))
    if count < 0 or len(data) < 84 + 50 * count:
        msg = "neither ASCII STL nor a complete binary STL file"
        raise ValueError(msg)
    if count == 0:
        return []
    facet = np.dtype([("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("x", "<u2")])
    return [_soup("", np.frombuffer(data, facet, count, offset=84)["corners"])]


def _read_stl_ascii(text: str) -> list[tuple]:
    pieces = []
    name, corners = "", []
    start: int | None = None
    for number, line in enumerate(text.splitlines(), 1):
        words = line.split()
        keyword = words[0].lower() if words else ""
        if keyword == "vertex":
            try:
                x, y, z = map(float, words[1:4])
            except ValueError:
                msg = f"line {number}: expected three numbers after 'vertex'"
                raise ValueError(msg) from None
            corners.append((x, y, z))
        elif keyword == "facet":
            start = len(corners)
        elif keyword == "endfacet":
            if start is None or len(corners) != start + 3:
                msg = f"line {number}: a facet must have three vertices"
                raise ValueError(msg)
            start = None
        elif keyword == "solid":
            if corners:
                pieces.append(_soup(name, corners))
            name, corners = line.strip()[len("solid") :].strip(), []
    if start is not None:
        msg = "the file ends in the middle of a facet"
        raise ValueError(msg)
    if corners:
        pieces.append(_soup(name, corners))
    return pieces


def _read_obj(data: bytes) -> list[tuple]:
    if data.startswith(codecs.BOM_UTF8):
        data = data[3:]
    text = data.decode("utf-8", errors="replace").replace("\\\r\n", " ")
    lines = text.replace("\\\n", " ").splitlines()
    by_object = any(line.split(None, 1)[:1] == ["o"] for line in lines)
    vertices: list[list[float]] = []
    polygons: dict[str, list[list[int]]] = {}
    materials: dict[str, set] = {}
    name, material = "", None
    for number, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        keyword = words[0]
        try:
            if keyword == "v":
                x, y, z = map(float, words[1:4])
                vertices.append([x, y, z])
            elif keyword == "f":
                polygon = []
                for word in words[1:]:
                    index = int(word.split("/")[0])
                    if index == 0 or index < -len(vertices):
                        raise ValueError
                    polygon.append(index - 1 if index > 0 else len(vertices) + index)
                polygons.setdefault(name, []).append(polygon)
                materials.setdefault(name, set()).add(material)
        except ValueError:
            msg = f"line {number} is not valid: {line.strip()[:60]!r}"
            raise ValueError(msg) from None
        if keyword == ("o" if by_object else "g"):
            name = " ".join(words[1:])
        elif keyword == "usemtl":
            material = " ".join(words[1:]) or None
        elif keyword in {"surf", "curv", "curv2"}:
            msg = f"line {number}: free-form curves and surfaces are not supported"
            raise ValueError(msg)
    points = np.array(vertices, dtype=float).reshape(-1, 3)
    pieces = []
    for part, faces in polygons.items():
        used = materials[part]
        single = next(iter(used)) if len(used) == 1 else None
        pieces.append((part, points, _triangulate(points, faces), single))
    return pieces


_PLY_TYPES = {
    "char": "i1",
    "uchar": "u1",
    "short": "i2",
    "ushort": "u2",
    "int": "i4",
    "uint": "u4",
    "float": "f4",
    "double": "f8",
    "int8": "i1",
    "uint8": "u1",
    "int16": "i2",
    "uint16": "u2",
    "int32": "i4",
    "uint32": "u4",
    "float32": "f4",
    "float64": "f8",
}


def _read_ply(data: bytes) -> list[tuple]:
    header = re.match(rb"ply\s.*?\nend_header[ \t]*\r?\n", data, re.DOTALL)
    if header is None:
        msg = "not a PLY file, or its header does not end"
        raise ValueError(msg)
    encoding = None
    elements: list[tuple[str, int, list]] = []
    for line in header.group().decode("ascii", errors="replace").splitlines():
        words = line.split()
        try:
            if words[:1] == ["format"]:
                encoding = words[1]
            elif words[:1] == ["element"]:
                elements.append((words[1], int(words[2]), []))
            elif words[:2] == ["property", "list"]:
                kinds = (_PLY_TYPES[words[2]], _PLY_TYPES[words[3]])
                elements[-1][2].append((words[4], kinds))
            elif words[:1] == ["property"]:
                elements[-1][2].append((words[2], _PLY_TYPES[words[1]]))
        except (IndexError, KeyError, ValueError):
            msg = f"header line not understood: {line!r}"
            raise ValueError(msg) from None
    orders = {"ascii": "", "binary_little_endian": "<", "binary_big_endian": ">"}
    if encoding not in orders:
        msg = f"unknown PLY format {encoding!r}"
        raise ValueError(msg)

    body: bytes | np.ndarray = data[header.end() :]
    if encoding == "ascii":
        body = np.array(body.split(), dtype=float)
    position = 0
    tables: dict[str, dict] = {}
    for name, count, properties in elements:
        if encoding == "ascii":
            table, position = _ply_ascii(body, position, count, properties)
        else:
            table, position = _ply_binary(
                body, position, count, properties, orders[encoding]
            )
        tables[name] = table
    try:
        vertex = tables["vertex"]
        points = np.column_stack([vertex[axis] for axis in "xyz"]).astype(float)
    except KeyError:
        msg = "the file has no vertices with x, y and z"
        raise ValueError(msg) from None
    faces = tables.get("face", {})
    polygons = faces.get("vertex_indices", faces.get("vertex_index"))
    if polygons is None:
        msg = "the file has no list of faces (a point cloud or triangle strips?)"
        raise ValueError(msg)
    if len(polygons) == 0:
        return []
    return [("", points, _triangulate(points, polygons), None)]


def _ply_ascii(
    values: np.ndarray, position: int, count: int, properties: list
) -> tuple[dict, int]:
    if not any(isinstance(kind, tuple) for _, kind in properties):
        end = position + count * len(properties)
        if end > len(values):
            msg = "the file ends too early"
            raise ValueError(msg)
        rows = values[position:end].reshape(count, len(properties))
        return {name: rows[:, i] for i, (name, _) in enumerate(properties)}, end
    table: dict[str, list] = {name: [] for name, _ in properties}
    for _ in range(count):
        for name, kind in properties:
            size = 1
            if isinstance(kind, tuple):
                size = int(values[position]) if position < len(values) else 0
                position += 1
            if size < 0 or position + size > len(values):
                msg = "the file ends too early"
                raise ValueError(msg)
            table[name].append(values[position : position + size].tolist())
            position += size
    return table, position


def _ply_binary(
    data: bytes, position: int, count: int, properties: list, order: str
) -> tuple[dict, int]:
    # Nearly always all lists have the same length (triangles). Read the rows as one
    # block with the lengths of the first row, and check that they hold everywhere.
    if count == 0:
        return {name: [] for name, _ in properties}, position
    fields, offset = [], position
    for name, kind in properties:
        if isinstance(kind, tuple):
            length = np.dtype(order + kind[0])
            size = 0
            if offset + length.itemsize <= len(data):
                size = int(np.frombuffer(data, length, 1, offset)[0])
            if size < 0 or size > len(data):
                msg = f"a list has the impossible length {size}"
                raise ValueError(msg)
            fields += [(f"length of {name}", length), (name, order + kind[1], (size,))]
        else:
            fields.append((name, order + kind))
        offset = position + np.dtype(fields).itemsize
    row = np.dtype(fields)
    end = position + count * row.itemsize
    lists = [name for name, kind in properties if isinstance(kind, tuple)]
    if end <= len(data):
        rows = np.frombuffer(data, row, count, position)
        if all((rows[f"length of {n}"] == rows[n].shape[1]).all() for n in lists):
            return {name: rows[name] for name, _ in properties}, end
    if not lists:
        msg = "the file ends too early"
        raise ValueError(msg)

    codes = {"i1": "b", "u1": "B", "i2": "h", "u2": "H", "i4": "i", "u4": "I"}
    codes.update({"f4": "f", "f8": "d"})
    table: dict[str, list] = {name: [] for name, _ in properties}
    try:
        for _ in range(count):
            for name, kind in properties:
                size = 1
                item = kind
                if isinstance(kind, tuple):
                    length = struct.Struct(order + codes[kind[0]])
                    size = length.unpack_from(data, position)[0]
                    position += length.size
                    item = kind[1]
                values = struct.Struct(f"{order}{size}{codes[item]}")
                table[name].append(values.unpack_from(data, position))
                position += values.size
    except struct.error:
        msg = "the file ends too early"
        raise ValueError(msg) from None
    return table, position


# Triangles from polygons


def _triangulate(points: np.ndarray, polygons: Sequence[Sequence[int]]) -> np.ndarray:
    """Cut polygons, given as lists of vertex indices, into triangles."""
    if isinstance(polygons, np.ndarray):
        blocks = [polygons.astype(np.int64)]
    else:
        by_size: dict[int, list] = {}
        for polygon in polygons:
            by_size.setdefault(len(polygon), []).append(polygon)
        blocks = [np.array(block, dtype=np.int64) for block in by_size.values()]
    if any(block.shape[1] < 3 for block in blocks):
        msg = "a face has fewer than three vertices"
        raise ValueError(msg)
    if any(block.min() < 0 or block.max() >= len(points) for block in blocks):
        msg = "a face refers to a vertex that does not exist"
        raise ValueError(msg)
    triangles = []
    for block in blocks:
        size = block.shape[1]
        if size == 3:
            triangles.append(block)
            continue
        corners = points[block]
        spokes = corners - corners[:, :1]
        normal = np.cross(spokes, np.roll(spokes, -1, axis=1)).sum(axis=1)
        edges = np.roll(corners, -1, axis=1) - corners
        turns = np.cross(edges, np.roll(edges, -1, axis=1))
        turns = np.einsum("ijk,ik->ij", turns, normal)
        convex = (turns >= -1e-9 * np.abs(turns).max(axis=1, keepdims=True)).all(axis=1)
        fan = [[0, i, i + 1] for i in range(1, size - 1)]
        triangles.append(block[convex][:, fan].reshape(-1, 3))
        for polygon, axis in zip(block[~convex], normal[~convex]):
            triangles.append(polygon[_clip_ears(points[polygon], axis)])
    return np.concatenate(triangles)


def _clip_ears(corners: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """Triangulate one flat polygon that is not convex by cutting off its ears."""
    drop = int(np.abs(normal).argmax())
    flat = np.delete(corners, drop, axis=1)
    if (normal[drop] < 0) != (drop == 1):
        flat = flat[:, ::-1]
    left = list(range(len(corners)))
    triangles = []

    def area(a, b, c):
        (ax, ay), (bx, by), (cx, cy) = a, b, c
        return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

    points = [tuple(point) for point in flat.tolist()]
    while len(left) > 3:
        spare = None
        for i in range(len(left)):
            ia, ib, ic = left[i - 1], left[i], left[(i + 1) % len(left)]
            a, b, c = points[ia], points[ib], points[ic]
            size = area(a, b, c)
            if size == 0:
                spare = i
            if size <= 0:
                continue
            if not any(
                area(a, b, p) >= 0 and area(b, c, p) >= 0 and area(c, a, p) >= 0
                for p in (points[j] for j in left)
                if p not in (a, b, c)
            ):
                break
        else:
            if spare is None:
                msg = "a polygon crosses itself and cannot be cut into triangles"
                raise ValueError(msg)
            i = spare
        triangles.append([left[i - 1], left[i], left[(i + 1) % len(left)]])
        del left[i]
    triangles.append(left)
    return np.array(triangles)


# Mesh repair


def _merge_equal(
    vertices: np.ndarray, faces: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Merge equal vertices and drop unused ones."""
    used, index = np.unique(faces, return_inverse=True)
    # Adding zero turns -0.0 into 0.0.
    merged, inverse = np.unique(vertices[used] + 0.0, axis=0, return_inverse=True)
    return merged, inverse.reshape(-1)[index].reshape(-1, 3)


def _groups(size: int, first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """Return the lowest index that every index is connected to through the pairs."""
    label = np.arange(size)
    while True:
        a, b = label[first], label[second]
        if np.array_equal(a, b):
            return label
        np.minimum.at(label, np.maximum(a, b), np.minimum(a, b))
        while not np.array_equal(label[label], label):
            label = label[label]


def _signed_volumes(
    vertices: np.ndarray, faces: np.ndarray, origin: np.ndarray | None = None
) -> np.ndarray:
    """Volumes of the tetrahedra between the facets and a point, in mm3."""
    corners = vertices[faces]
    if origin is None:
        origin = corners.mean(axis=(0, 1))
    a, b, c = np.moveaxis(corners - origin, 1, 0)
    return np.einsum("ij,ij->i", a, np.cross(b, c)) / 6


def _drop_collapsed(faces: np.ndarray) -> np.ndarray:
    """Drop facets that use a vertex twice."""
    a, b, c = faces.T
    return faces[(a != b) & (b != c) & (c != a)]


def _drop_duplicates(faces: np.ndarray) -> np.ndarray:
    """Keep one of several equal facets, and none of a pair back to back."""
    ordered = np.sort(faces, axis=1)
    _, first, inverse, counts = np.unique(
        ordered, axis=0, return_index=True, return_inverse=True, return_counts=True
    )
    if (counts == 1).all():
        return faces
    start = np.argmin(faces, axis=1)
    rows = np.arange(len(faces))
    even = faces[rows, (start + 1) % 3] < faces[rows, (start + 2) % 3]
    sides = np.where(even, 1, -1)
    inverse = inverse.reshape(-1)
    net = np.bincount(inverse, weights=sides, minlength=len(first))
    keep = (sides == np.sign(net)[inverse]).nonzero()[0]
    _, one = np.unique(inverse[keep], return_index=True)
    return faces[np.sort(keep[one])]


class _Edges:
    """The edges of a mesh and the facets that share them."""

    def __init__(self, vertices: np.ndarray, faces: np.ndarray):
        a, b = faces.ravel(), np.roll(faces, -1, axis=1).ravel()
        self.low, self.high = np.minimum(a, b), np.maximum(a, b)
        self.sense = np.where(a < b, 1, -1)
        _, self.edge, self.uses = np.unique(
            self.low * len(vertices) + self.high,
            return_inverse=True,
            return_counts=True,
        )
        self.edge = self.edge.reshape(-1)
        self.open = (self.uses % 2 == 1)[self.edge]
        self.open_count = int((self.uses % 2 == 1).sum())

    def pairs(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Facets that share an edge with just one other, and if they agree."""
        order = np.argsort(self.edge, kind="stable")
        first = np.cumsum(self.uses) - self.uses
        i = order[first[self.uses == 2]]
        j = order[first[self.uses == 2] + 1]
        return i // 3, j // 3, self.sense[i] != self.sense[j]

    def unbalanced(self, flip: np.ndarray) -> int:
        """Number of closed edges whose facets still run the same way."""
        sense = np.where(np.repeat(flip, 3), -self.sense, self.sense)
        total = np.bincount(self.edge, weights=sense)
        return int(((total != 0) & (self.uses % 2 == 0)).sum())


def _weld(vertices: np.ndarray, faces: np.ndarray, rim: np.ndarray) -> np.ndarray:
    """Join vertices of the rim that are equal up to rounding."""
    points = vertices[rim]
    cell = 2 * _WELD_TOLERANCE * np.abs(points).max()
    label = np.arange(len(vertices))
    first, second = [], []
    # Two points closer than half a cell share a cell of at least one of the eight
    # grids that are shifted by half a cell.
    for shift in np.ndindex(2, 2, 2):
        cells = np.floor(points / cell + np.array(shift) / 2)
        _, lead, inverse = np.unique(
            cells, axis=0, return_index=True, return_inverse=True
        )
        first.append(rim)
        second.append(rim[lead[inverse.reshape(-1)]])
    label = _groups(len(vertices), np.concatenate(first), np.concatenate(second))
    return label[faces]


def _winding(points: np.ndarray, triangles: np.ndarray) -> np.ndarray:
    """How often a surface surrounds each point (van Oosterom and Strackee, 1983)."""
    result = np.empty(len(points))
    for i, point in enumerate(points):
        a, b, c = np.moveaxis(triangles - point, 1, 0)
        la, lb, lc = (np.linalg.norm(side, axis=1) for side in (a, b, c))
        numerator = np.einsum("ij,ij->i", a, np.cross(b, c))
        denominator = (
            la * lb * lc
            + np.einsum("ij,ij->i", a, b) * lc
            + np.einsum("ij,ij->i", b, c) * la
            + np.einsum("ij,ij->i", c, a) * lb
        )
        result[i] = 2 * np.arctan2(numerator, denominator).sum() / (4 * np.pi)
    return result


def _nesting(
    corners: np.ndarray, shell: np.ndarray, number: int
) -> tuple[np.ndarray, np.ndarray, list[tuple[int, int]]]:
    """Return for every shell its depth inside others and the outermost one around it.

    The last value lists pairs of shells that cut through each other.
    """
    order = np.argsort(shell, kind="stable")
    members = np.split(order, np.cumsum(np.bincount(shell, minlength=number))[:-1])
    low = np.array([corners[m].min(axis=(0, 1)) for m in members])
    high = np.array([corners[m].max(axis=(0, 1)) for m in members])
    inside = np.zeros((number, number), dtype=bool)
    crossing = []
    for i in range(number):
        near = ((low[i] < high) & (high[i] > low)).all(axis=1)
        near[i] = False
        centres = corners[members[i]].mean(axis=1)
        for j in near.nonzero()[0]:
            contained = (low[i] >= low[j]).all() and (high[i] <= high[j]).all()
            close = ((centres > low[j]) & (centres < high[j])).all(axis=1)
            chosen = centres if contained else centres[close]
            if len(chosen) == 0:
                continue
            sample = chosen[:: max(1, len(chosen) // 16)]
            turns = np.abs(_winding(sample, corners[members[j]]))
            # Points on the surface itself, near one half, say nothing.
            within, without = (turns > 0.75).any(), (turns < 0.25).any()
            inside[i, j] = within and not without and contained
            if within and not inside[i, j]:
                crossing.append((i, int(j)))
    depth = inside.sum(axis=1)
    outermost = np.arange(number)
    for i in depth.nonzero()[0]:
        around = inside[i].nonzero()[0]
        outermost[i] = around[depth[around].argmin()]
    return depth, outermost, crossing


def _split_needles(
    vertices: np.ndarray, faces: np.ndarray, solid: np.ndarray
) -> np.ndarray:
    """Remove facets without area from a closed surface without opening it.

    Such a facet has a corner in the middle of its longest side. The facet on the other
    side of that side gets the corner as well, as two facets.
    """
    result: list = [tuple(face) for face in faces.tolist()]
    around: dict[int, set] = {}
    needles = np.flatnonzero(~solid).tolist()
    wanted = set(faces[needles].ravel().tolist())
    for k, face in enumerate(result):
        for v in face:
            if v in wanted:
                around.setdefault(v, set()).add(k)
    for k in needles:
        if result[k] is None:
            continue
        a, b, c = result[k]
        sides = [(a, b, c), (b, c, a), (c, a, b)]
        p, q, middle = max(
            sides, key=lambda e: np.linalg.norm(vertices[e[0]] - vertices[e[1]])
        )
        others = [f for f in around[p] & around[q] if f != k and result[f] is not None]
        if not others:
            continue
        other = others[0]
        x, y, z = result[other]
        for u, v, w in ((x, y, z), (y, z, x), (z, x, y)):
            if {u, v} == {p, q}:
                break
        for index, face in ((k, result[k]), (other, result[other])):
            for corner in face:
                around.get(corner, set()).discard(index)
        result[k] = result[other] = None
        for face in ((u, middle, w), (middle, v, w)):
            for corner in face:
                around.setdefault(corner, set()).add(len(result))
            result.append(face)
    return np.array([face for face in result if face is not None], dtype=faces.dtype)


def _doubled_walls(vertices: np.ndarray, faces: np.ndarray) -> bool:
    """Whether two facets lie in one plane and cover each other.

    A closed surface that bounds a volume has no such facets. Bodies that touch over a
    face do, and Geant4 loses track of particles in them.
    """
    corners = vertices[faces]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    # the same plane whichever way the facet looks
    axis = np.argmax(np.abs(normals) > 0.5 / np.sqrt(3), axis=1)
    sign = np.sign(normals[np.arange(len(faces)), axis])
    normals *= sign[:, None]
    scale = max(float(np.ptp(vertices, axis=0).max()), 1.0)
    offset = np.einsum("ij,ij->i", normals, corners[:, 0] - vertices[0])
    keys = np.column_stack(
        [np.round(normals * 1e5), np.round(offset / (1e-6 * scale))]
    ).astype(np.int64)
    _, group, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    group = group.reshape(-1)
    order = np.argsort(group, kind="stable")
    margin = 1e-6 * scale
    for members in np.split(order, np.cumsum(counts)[:-1]):
        if len(members) < 2:
            continue
        drop = np.argmax(np.abs(normals[members[0]]))
        flat = np.delete(corners[members], drop, axis=2)
        low, high = flat.min(axis=1), flat.max(axis=1)
        by_x = np.argsort(low[:, 0], kind="stable")
        flat, low, high = flat[by_x], low[by_x], high[by_x]
        n = np.searchsorted(low[:, 0], high[:, 0] - margin) - np.arange(len(flat)) - 1
        n = np.maximum(n, 0)
        ends = np.cumsum(n)
        start = 0
        while start < len(flat):
            # about a million pairs at a time
            done = ends[start - 1] if start else 0
            stop = max(int(np.searchsorted(ends, done + 1_000_000)), start + 1)
            count = n[start:stop]
            i = np.repeat(np.arange(start, start + len(count)), count)
            j = i + 1 + np.arange(len(i)) - np.repeat(np.cumsum(count) - count, count)
            near = (low[i, 1] < high[j, 1] - margin) & (low[j, 1] < high[i, 1] - margin)
            i, j = i[near], j[near]
            start = stop
            if len(i) == 0:
                continue
            first, second = flat[i], flat[j]
            apart = np.zeros(len(i), dtype=bool)
            for triangle in (first, second):
                edge = np.roll(triangle, -1, axis=1) - triangle
                across = np.stack([-edge[..., 1], edge[..., 0]], axis=-1)
                across /= np.linalg.norm(across, axis=-1)[..., None]
                a = np.einsum("nej,nkj->nek", across, first)
                b = np.einsum("nej,nkj->nek", across, second)
                gap = (a.max(axis=2) <= b.min(axis=2) + margin) | (
                    b.max(axis=2) <= a.min(axis=2) + margin
                )
                apart |= gap.any(axis=1)
            if not apart.all():
                return True
    return False


def _repair(part: Part) -> tuple[Part, MeshReport]:
    vertices, original = _merge_equal(part.vertices, part.faces)
    faces = _drop_collapsed(original)
    collapsed = len(original) - len(faces)
    unique = _drop_duplicates(faces)
    duplicates = len(faces) - len(unique)
    faces = unique
    problems = []

    edges = _Edges(vertices, faces)
    if edges.open_count:
        rim = np.unique(edges.low[edges.open])
        rim = np.union1d(rim, edges.high[edges.open])
        welded = _drop_collapsed(_weld(vertices, faces, rim))
        joined = _drop_duplicates(welded)
        candidate = _Edges(vertices, joined)
        if candidate.open_count < edges.open_count:
            collapsed += len(faces) - len(welded)
            duplicates += len(welded) - len(joined)
            faces, edges = joined, candidate
    if len(faces) == 0:
        report = MeshReport(
            facets=len(part.faces),
            shells=0,
            flipped_facets=0,
            degenerate_facets=collapsed,
            duplicate_facets=duplicates,
            open_edges=0,
            volume=0.0,
            bounds=part.bounds,
            problems=("it encloses no volume",),
        )
        return part, report
    if edges.open_count:
        where = edges.open.nonzero()[0][0]
        ends = vertices[[edges.low[where], edges.high[where]]]
        start, end = (", ".join(f"{x:.6g}" for x in point) for point in ends)
        problems.append(
            f"it has holes, {edges.open_count} edges do not join two facets, for "
            f"example from ({start}) to ({end}) mm; close it in the CAD program, or "
            "read it with split=False if the file stores its surfaces separately"
        )

    # Every facet has two nodes, as it is and turned around. Neighbours that agree
    # connect equal nodes, neighbours that disagree connect different ones.
    n = len(faces)
    i, j, agree = edges.pairs()
    same, other = np.where(agree, j, j + n), np.where(agree, j + n, j)
    label = _groups(2 * n, np.concatenate([i, i + n]), np.concatenate([same, other]))
    as_is, turned = label[:n], label[n:]
    if (as_is == turned).any():
        problems.append("its surface has only one side, like a Moebius strip")
    flip = as_is > turned
    _, shell = np.unique(np.minimum(as_is, turned), return_inverse=True)
    shell = shell.reshape(-1)
    number = int(shell.max()) + 1
    # Keep the orientation that most facets of a shell have.
    mostly = 2 * np.bincount(shell, weights=flip) > np.bincount(shell)
    flip = flip ^ mostly[shell]

    corners = vertices[faces]
    centres = np.column_stack(
        [np.bincount(shell, weights=corners[:, :, k].mean(axis=1)) for k in range(3)]
    )
    centres /= np.bincount(shell)[:, None]
    volumes = _signed_volumes(vertices, faces, centres[shell][:, None])
    volumes = np.bincount(shell, weights=np.where(flip, -volumes, volumes))
    outward = volumes > 0
    turn = ~outward
    if number > 1 and not edges.open_count:
        depth, outermost, crossing = _nesting(corners, shell, number)
        if crossing:
            problems.append(
                "some of its closed surfaces cut through each other; unite them in the "
                "CAD program or save them as separate parts"
            )
        # A cavity is a shell that runs the other way than the shell around it. If it
        # runs the same way, the file may as well mean a second solid.
        cavity = depth % 2 == 1
        same = outward == outward[outermost]
        if (same == cavity).any():
            problems.append(
                "a closed surface lies inside another one with the same orientation, "
                "so it is not clear if it is a cavity; turn it around if it is, or "
                "save it as a separate part and cut a hole for it"
            )
        turn = ~outward[outermost]
    flip = flip ^ turn[shell]
    if edges.unbalanced(flip):
        problems.append(
            "more than two facets meet at some edges and their orientation cannot be "
            "made consistent"
        )
    volume = float(np.where(turn, -volumes, volumes).sum())
    faces = np.where(flip[:, None], faces[:, ::-1], faces)

    sides = np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2)
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    height = np.linalg.norm(normals, axis=1) / sides.max(axis=1)
    solid = height > _MIN_FACET_HEIGHT_MM
    extent = np.ptp(corners, axis=(0, 1))
    if not edges.open_count and volume <= 1e-12 * np.linalg.norm(extent) ** 3:
        problems.append("it encloses no volume")

    kept = faces[solid]
    if not edges.open_count and not solid.all():
        kept = _split_needles(vertices, faces, solid)
    if len(kept) and not edges.open_count and _doubled_walls(vertices, faces[solid]):
        problems.append(
            "bodies of it touch over a face, or a wall has no thickness, which Geant4 "
            "tracks wrongly; unite them in the CAD program or save them as separate parts"
        )
    if len(kept):
        kept_vertices, kept = _merge_equal(vertices, kept)
    else:
        kept_vertices = vertices
    repaired = replace(part)
    repaired.vertices, repaired.faces = kept_vertices, kept
    report = MeshReport(
        facets=len(part.faces),
        shells=number,
        flipped_facets=int(flip.sum()),
        degenerate_facets=collapsed + int((~solid).sum()),
        duplicate_facets=duplicates,
        open_edges=edges.open_count,
        volume=volume,
        bounds=repaired.bounds if len(kept) else part.bounds,
        problems=tuple(problems),
    )
    return repaired, report
