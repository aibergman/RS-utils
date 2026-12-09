"""Shared helpers for the static Matplotlib plots in :mod:`rsutil.viz`.

Colors follow one fixed palette so every rsutil figure reads as one system:
categorical slots are assigned in a fixed order (never cycled past eight),
status colors are reserved for run state, and value maps use a diverging
two-hue map with a neutral midpoint.
"""

from __future__ import annotations

from pathlib import Path
import re
from typing import Iterable, Sequence

import numpy as np


# Categorical identity, fixed order.  Scatter-like forms where every pair of
# series can touch should use at most the first three slots and add a marker
# shape as secondary encoding beyond that.
CATEGORICAL = (
    "#257de0",  # blue
    "#f47230",  # orange
    "#00b894",  # aqua
    "#f2a600",  # yellow
    "#ee7fac",  # magenta
    "#008a17",  # green
    "#6a4ce2",  # violet
    "#ec4647",  # red
)
MARKERS = ("o", "s", "D", "^", "v", "P", "X", "h")

# Reserved status colors: always shown together with a text label.
STATUS_GOOD = "#0aac23"
STATUS_WARNING = "#fbb315"
STATUS_SERIOUS = "#f18a59"
STATUS_CRITICAL = "#dc3c3d"
STATUS_NEUTRAL = "#c2c2c2"

INK = "#191919"
INK_SECONDARY = "#666666"
GRID = "#e7e7e7"
BASELINE = "#c2c2c2"
MUTED = "#b8b8b8"

# Diverging map for signed couplings (two opposite hues, neutral midpoint).
DIVERGING_CMAP = "PiYG"

_ATOM_DIR_RE = re.compile(r"^Atom_(\d+)$")


def require_matplotlib():
    """Import pyplot with a non-interactive fallback and the rsutil style."""

    import matplotlib

    if not _has_display():
        matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "axes.edgecolor": BASELINE,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.linewidth": 0.8,
            "xtick.color": INK_SECONDARY,
            "ytick.color": INK_SECONDARY,
            "legend.frameon": False,
            "legend.labelcolor": INK,
            "font.size": 10,
            "axes.titlesize": 11,
            "savefig.facecolor": "white",
        }
    )
    return plt


def _has_display() -> bool:
    import os
    import sys

    if sys.platform.startswith("linux"):
        return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))
    return True


def style_axes(ax, *, grid: str = "both") -> None:
    """Recessive hairline grid, no top/right spines."""

    if grid:
        ax.grid(True, axis=grid, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def zero_line(ax, *, axis: str = "y") -> None:
    if axis == "y":
        ax.axhline(0, color=BASELINE, linewidth=0.8, zorder=1)
    else:
        ax.axvline(0, color=BASELINE, linewidth=0.8, zorder=1)


def save_figure(fig, destination: Path, *, dpi: int = 300) -> Path:
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(destination, dpi=dpi, bbox_inches="tight", facecolor="white")
    import matplotlib.pyplot as plt

    plt.close(fig)
    return destination


def categorical(index: int) -> str:
    """Return the categorical color for a stable series index (no cycling)."""

    if index >= len(CATEGORICAL):
        return MUTED
    return CATEGORICAL[index]


def output_location(folder: Path, output_prefix: str | None) -> tuple[Path, str]:
    """Split ``--output-prefix`` into a directory and a filename prefix."""

    if not output_prefix:
        return folder, ""
    requested = Path(output_prefix).expanduser()
    directory = requested.parent if requested.is_absolute() else folder / requested.parent
    return directory, f"{requested.name}_" if requested.name else ""


# --------------------------------------------------------------------------
# Result folders and run inputs
# --------------------------------------------------------------------------

def atom_dirs(folder: Path) -> list[tuple[str, Path]]:
    """Return ``Atom_<N>`` origin folders sorted by N.

    Variant folders such as ``Atom_1_lp`` are deliberately ignored: they are
    alternative calculations of the same origin, not additional sites.
    """

    found = []
    for path in folder.iterdir() if folder.is_dir() else ():
        match = _ATOM_DIR_RE.match(path.name)
        if match and path.is_dir():
            found.append((int(match.group(1)), path.name, path))
    return [(name, path) for _, name, path in sorted(found)]


def origin_dirs(
    folder: Path, atom: str | None = None, *, names: Sequence[str] = ("jijso.out", "alldampings.out", "dijso.out")
) -> list[tuple[str, Path]]:
    """Resolve result folders: an explicit origin, the folder itself, or Atom_N."""

    if atom:
        path = folder / atom
        if not path.is_dir() and folder.name == atom and folder.is_dir():
            path = folder
        if not path.is_dir():
            raise ValueError(f"origin folder not found: {path}")
        return [(atom, path)]
    if any((folder / name).is_file() for name in names):
        return [(folder.name or "System", folder)]
    dirs = atom_dirs(folder)
    if dirs:
        return dirs
    raise ValueError(
        f"no Atom_<N> folders or exchange output files found in {folder}"
    )


def _as_list(value) -> list:
    return list(value) if isinstance(value, (list, tuple)) else [value]


def element_symbol(label: str) -> str:
    match = re.search(r"[A-Z][a-z]?", str(label))
    return match.group(0) if match else str(label)


class RunInputs:
    """Lattice, basis, species and alat read from ``lattice.nml``/``input.nml``.

    Every attribute is optional: old-style output folders without namelists
    still plot, just without cell outlines or Å units.
    """

    def __init__(self, directory: Path):
        self.directory = Path(directory)
        self.alat: float | None = None  # Å
        self.lattice: np.ndarray | None = None  # rows a1, a2, a3 in alat
        self.basis: np.ndarray | None = None  # cartesian, alat
        self.site_types: list[int] = []  # one-based RS type per basis site
        self.type_labels: dict[int, str] = {}  # one-based RS type -> element
        self._read()

    @classmethod
    def find(cls, directory: Path) -> "RunInputs":
        """Use the nearest folder (itself or a parent) holding namelists."""

        directory = Path(directory)
        for candidate in (directory, directory.parent, directory.parent.parent):
            if (candidate / "input.nml").is_file():
                return cls(candidate)
        return cls(directory)

    def _read(self) -> None:
        try:
            import f90nml
        except ImportError:
            return
        input_path = self.directory / "input.nml"
        lattice_path = self.directory / "lattice.nml"
        if input_path.is_file():
            try:
                input_nml = f90nml.read(str(input_path))
                labels = _as_list(input_nml["atoms"]["label"])
                self.type_labels = {
                    index: element_symbol(label) for index, label in enumerate(labels, start=1)
                }
                for group in ("lattice", "par", "control"):
                    if group in input_nml and "alat" in input_nml[group]:
                        self.alat = float(input_nml[group]["alat"])
                        break
            except (OSError, KeyError, TypeError, ValueError, StopIteration):
                pass
        if lattice_path.is_file():
            try:
                lattice_nml = f90nml.read(str(lattice_path))["lattice"]
                # f90nml returns ``a(:, k)`` and ``crd(:, k)`` as one row per k.
                self.lattice = np.asarray(lattice_nml["a"], dtype=float).reshape(3, 3)
                self.basis = np.asarray(lattice_nml["crd"], dtype=float).reshape(-1, 3)
                self.site_types = [int(value) for value in _as_list(lattice_nml["izp"])]
            except (OSError, KeyError, TypeError, ValueError):
                self.lattice = None
                self.basis = None

    def label(self, type_index: int) -> str:
        return self.type_labels.get(int(type_index), f"type{int(type_index)}")

    def site_label(self, site_index: int) -> str:
        """Element of a zero-based basis site."""

        if 0 <= site_index < len(self.site_types):
            return self.label(self.site_types[site_index])
        return f"site{site_index + 1}"

    def length_unit(self, unit: str) -> tuple[float, str]:
        """Scale factor from alat and its axis label for ``unit``."""

        if unit == "angstrom" and self.alat:
            return float(self.alat), "Å"
        if unit == "angstrom":
            return 1.0, "alat"
        return 1.0, "alat"


def iter_numeric_rows(path: Path, columns: int) -> np.ndarray:
    """Read a whitespace table, skipping comments and malformed rows."""

    try:
        data = np.loadtxt(path, comments=("#", "!"), ndmin=2)
    except ValueError:
        rows = []
        for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.replace("D", "E").replace("d", "e").split()
            try:
                rows.append([float(part) for part in parts])
            except ValueError:
                continue
        width = max((len(row) for row in rows), default=0)
        rows = [row for row in rows if len(row) == width]
        data = np.asarray(rows, dtype=float).reshape(len(rows), width)
    except OSError as exc:
        raise ValueError(f"could not read {path}: {exc}") from exc
    if data.size == 0:
        raise ValueError(f"no usable rows found in {path}")
    if data.shape[1] < columns:
        raise ValueError(f"{path} has {data.shape[1]} columns; expected at least {columns}")
    data = data[np.all(np.isfinite(data[:, :columns]), axis=1)]
    if data.size == 0:
        raise ValueError(f"no usable rows found in {path}")
    return data


def robust_outliers(values: Iterable[float], threshold: float = 3.5) -> np.ndarray:
    """Boolean mask of modified z-score outliers (median/MAD)."""

    array = np.asarray(list(values), dtype=float)
    mask = np.zeros(array.shape, dtype=bool)
    finite = np.isfinite(array)
    if finite.sum() < 4:
        return mask
    median = np.median(array[finite])
    mad = np.median(np.abs(array[finite] - median))
    if mad == 0:
        return mask
    score = 0.6745 * (array - median) / mad
    mask[finite] = np.abs(score[finite]) > threshold
    return mask
