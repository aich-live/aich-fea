"""Solve Rust frame models represented by dictionaries.
All arrays and indices follow the public JSON schema.
"""
import json

from ._native import run
from .model import (Case, Combination, Generator, Iteration, Load, Material, Member, Model, Node,
                    PDelta, Section, Shell)

__all__ = ["Case", "Combination", "Generator", "Iteration", "Load", "Material", "Member", "Model", "Node",
           "PDelta", "Section", "Shell", "steel", "mesh", "solve", "pdelta", "modal", "spectrum", "buckling"]


def steel(name: str) -> dict:
    return json.loads(run(name, "steel"))


def _solve(model: Model | dict, analysis: str) -> list[dict]:
    return json.loads(run(json.dumps(model, allow_nan=False), analysis))


def solve(model: Model | dict) -> list[dict]:
    return _solve(model, "linear")


def pdelta(model: Model | dict, *, chord_only: bool | None = None) -> list[dict]:
    if chord_only is not None:
        model = dict(model, pdelta=dict(model.get("pdelta", {}), chord_only=chord_only))
    return _solve(model, "pdelta")


def modal(model: Model | dict, n: int = 1) -> list[dict]:
    return _solve(dict(model, modes=n), "modal")


def buckling(model: Model | dict, n: int = 1) -> list[dict]:
    return _solve(dict(model, modes=n), "buckling")


def spectrum(model: Model | dict, n: int = 1) -> list[dict]:
    return _solve(dict(model, modes=n), "spectrum")


def mesh(model: Model | dict) -> dict:
    return json.loads(run(json.dumps(model, allow_nan=False), "mesh"))
