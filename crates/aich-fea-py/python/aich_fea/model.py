"""Typed dictionary constructors for the native frame model.
The same values can be serialized directly for the CLI or WebAssembly.
"""
from typing import TypedDict


class _Position(TypedDict):
    xyz: list[float]


class Node(_Position, total=False):
    fixed: list[bool]
    mass: list[float]
    support_sign: list[int]
    springs: list[float]


class Material(TypedDict):
    e: float
    g: float
    nu: float
    density: float


class Section(TypedDict):
    a: float
    iy: float
    iz: float
    j: float


class _Connection(TypedDict):
    nodes: list[int]
    material: int
    section: int


class Member(_Connection, total=False):
    geometric: bool
    shear_areas: tuple[float, float]
    tension_only: bool
    compression_only: bool
    axial_spring: float
    reference: list[float]
    offsets: list[float]
    roll: float
    releases: list[bool]


class _Force(TypedDict):
    member: int
    start: float
    force: list[float]


_Span = TypedDict("_Span", {"global": bool, "end": float, "end_force": list[float]}, total=False)


class Load(_Force, _Span):
    pass


class _Named(TypedDict):
    name: str


class Case(_Named, total=False):
    enforced: list[tuple[int, int, float]]
    pressures: list[tuple[int, list[float]]]
    gravity: list[float]
    nodal: list[tuple[int, list[float]]]
    loads: list[Load]


class Combination(_Named):
    factors: list[tuple[int, float]]


class Iteration(TypedDict, total=False):
    tolerance: float
    max_iterations: int


class _Frame(TypedDict):
    nodes: list[Node]
    materials: list[Material]
    sections: list[Section | str]
    members: list[Member]


class Spectrum(TypedDict):
    table: list[tuple[float, float]]
    directions: list[int]
    damping: float


class Diaphragm(TypedDict):
    master: int
    slaves: list[int]
    normal: int
    lump: bool


class _Face(TypedDict):
    nodes: list[int]
    material: int
    thickness: float


class Shell(_Face, total=False):
    plate: bool
    kx_mod: float
    ky_mod: float


class _Generator(TypedDict):
    size: float
    thickness: float
    material: int
    shape: dict


class Generator(_Generator, total=False):
    axis: int
    origin: list[float]
    kx_mod: float
    ky_mod: float
    plate: bool


class PDelta(Iteration, total=False):
    chord_only: bool


class Model(_Frame, total=False):
    meshes: list[Generator]
    queries: list[dict]
    shells: list[Shell]
    cases: list[Case]
    combinations: list[Combination]
    stations: list[float]
    activation: Iteration
    pdelta: PDelta
    modes: int
    combination: int
    spectrum: Spectrum
    diaphragms: list[Diaphragm]
