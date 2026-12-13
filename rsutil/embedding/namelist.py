"""Deterministic namelist text for RS-LMTO decks and type files.

RS-LMTO reads array sizes before arrays (``ntype``/``nclu``/``npair_pos``
before ``ct``/``inclu``/``pair_ri``), so decks are written by this small,
order-preserving emitter instead of ``f90nml.write``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Sequence

import numpy as np


class NamelistError(ValueError):
    """Raised for values or files that cannot be written as requested."""


@dataclass(frozen=True)
class RawValue:
    """A pre-formatted right-hand side (written verbatim)."""

    text: str


def as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def find_key(group: Mapping[str, Any], name: str) -> str | None:
    """The key of ``group`` that equals ``name`` case-insensitively."""

    return next((str(key) for key in group if str(key).lower() == name.lower()), None)


def fortran_scalar(value: Any) -> str:
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        text = repr(float(value))
        return text if any(char in text for char in ".eE") else text + ".0"
    if value is None:
        raise NamelistError("cannot write None into a namelist")
    return "'" + str(value).replace("'", "''") + "'"


def vector_text(values: Sequence[float]) -> str:
    return ", ".join(f"{float(value):.16e}" for value in values)


def render_group(name: str, items: Iterable[tuple[str, Any]]) -> str:
    """One namelist group; values are scalars, 1-D/2-D sequences or ``RawValue``."""

    lines = [f"&{name}"]
    for key, value in items:
        if isinstance(value, RawValue):
            lines.append(f"{key} = {value.text}")
        elif isinstance(value, (list, tuple)):
            if value and isinstance(value[0], (list, tuple)):
                for column, entry in enumerate(value, start=1):
                    lines.append(f"{key}(:, {column}) = " + ", ".join(fortran_scalar(item) for item in entry))
            else:
                lines.append(f"{key} = " + ", ".join(fortran_scalar(item) for item in value))
        else:
            lines.append(f"{key} = {fortran_scalar(value)}")
    lines.append("/")
    return "\n".join(lines) + "\n"


def group_items(group: Mapping[str, Any], drop: Iterable[str] = ()) -> list[tuple[str, Any]]:
    dropped = {item.lower() for item in drop}
    return [(str(key).lower(), value) for key, value in group.items() if str(key).lower() not in dropped]


def set_item(items: list[tuple[str, Any]], key: str, value: Any) -> None:
    for index, (name, _) in enumerate(items):
        if name == key:
            items[index] = (key, value)
            return
    items.append((key, value))


def render_input(
    input_nml: Mapping[str, Any],
    *,
    lattice_items: Sequence[tuple[str, Any]],
    labels: Sequence[str],
    overrides: Mapping[str, Mapping[str, Any]],
) -> str:
    """``input.nml`` from a host deck: every host group is inherited unchanged
    except for the keys in ``overrides`` (``None`` removes a key).

    ``&lattice`` is replaced by ``lattice_items`` (already in the required
    order) and ``&atoms`` gets ``labels`` with ``database = './'``.
    """

    groups: list[tuple[str, list[tuple[str, Any]]]] = []
    for name, group in input_nml.items():
        name = str(name).lower()
        if name in ("lattice", "atoms"):
            continue
        groups.append((name, group_items(group)))
    known = {name for name, _ in groups}
    for name in overrides:
        if name not in known and name not in ("lattice", "atoms"):
            groups.append((name, []))
    atoms_items = group_items(input_nml.get("atoms", {}), drop=("label", "database"))
    atoms_items.insert(0, ("database", "./"))
    atoms_items.append(("label", list(labels)))
    text = [render_group("lattice", lattice_items), render_group("atoms", atoms_items)]
    for name, items in groups:
        for key, value in overrides.get(name, {}).items():
            if value is None:
                items[:] = [item for item in items if item[0] != key]
            else:
                set_item(items, key, value)
        text.append(render_group(name, items))
    return "".join(text)


def type_symbol(text: str) -> str | None:
    """``&element symbol`` of a type file."""

    match = re.search(r"(?im)^\s*symbol\s*=\s*['\"]([^'\"]*)['\"]", text)
    return match.group(1).strip() if match else None


def element_of(symbol: str) -> str:
    """Chemical element at the start of a type symbol or label (``'X'`` if none)."""

    match = re.match(r"[A-Z][a-z]?", symbol.strip())
    return match.group(0) if match else "X"


def patch_type_file(text: str, *, symbol: str, mom: Sequence[float] | None = None) -> str:
    """Set ``&element symbol`` and (optionally) ``&par mom`` in a type file."""

    lines = text.splitlines()
    group = None
    seen_symbol = False
    seen_mom = False
    par_end = None
    output: list[str] = []
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("&"):
            group = stripped[1:].split()[0].lower() if len(stripped) > 1 else None
        elif stripped == "/":
            if group == "par":
                par_end = len(output)
            group = None
        if group == "element" and re.match(r"^\s*symbol\s*=", line, re.I):
            line = f" symbol = '{symbol}'"
            seen_symbol = True
        if group == "par" and mom is not None and re.match(r"^\s*mom\s*(\(.*?\))?\s*=", line, re.I):
            line = " mom = " + vector_text(mom)
            seen_mom = True
        output.append(line)
    if not seen_symbol:
        raise NamelistError("type file has no &element symbol assignment")
    if mom is not None and not seen_mom:
        if par_end is None:
            raise NamelistError("type file has no &par group for the moment direction")
        output.insert(par_end, " mom = " + vector_text(mom))
    return "\n".join(output) + "\n"


__all__ = [
    "NamelistError",
    "RawValue",
    "as_list",
    "element_of",
    "find_key",
    "fortran_scalar",
    "group_items",
    "patch_type_file",
    "render_group",
    "render_input",
    "set_item",
    "type_symbol",
    "vector_text",
]
