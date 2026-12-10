"""Load RS-LMTO pair tables (Jij, Dij, alpha_ij) into one row model for plots.

Every exchange plot in :mod:`rsutil.viz` reads its data through this module, so
species labels, onsite handling and symmetry multiplicities are resolved once.

Weights
    ``weight``         size of the symmetry orbit the printed row stands for
                       (1 when no reduction was applied).
    ``center_weight``  orbit members that start on this row's origin site; the
                       weight to use for site sums such as J0 or alpha_i.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import sys
from typing import Iterable, Sequence

import numpy as np

from ._common import RunInputs, iter_numeric_rows


MANIFEST_NAME = "rsutil_exchange_manifest.json"
JIJ_FILE = "jijso.out"
DIJ_FILE = "dijso.out"
DAMPING_FILE = "alldampings.out"
DAMPING_COMPONENTS = {
    "xx": 2, "xy": 3, "xz": 4,
    "yx": 5, "yy": 6, "yz": 7,
    "zx": 8, "zy": 9, "zz": 10,
    "transverse": 11,
}
MRY_TO_KELVIN = 157.8875  # 1 mRy / k_B
_MATCH_TOL = 2e-5
_ONSITE_TOL = 1e-8


@dataclass
class PairRow:
    """One printed pair of one origin folder."""

    origin: str
    directory: Path
    type_i: int
    type_j: int
    species_i: str
    species_j: str
    origin_species: str
    displacement: np.ndarray  # r_j - r_i, Cartesian, alat
    distance: float
    onsite: bool = False
    J: float | None = None  # mRy
    D: np.ndarray | None = None  # mRy
    alpha: float | None = None  # dimensionless
    weight: float = 1.0
    center_weight: float = 1.0
    site_i: int | None = None  # zero-based primitive site, when known
    site_j: int | None = None
    extra: dict = field(default_factory=dict)

    @property
    def pair_label(self) -> str:
        first, second = sorted((self.species_i, self.species_j))
        return f"{first}-{second}"


# --------------------------------------------------------------------------
# Manifest support
# --------------------------------------------------------------------------

def _key_tuple(key: dict) -> tuple[int, int, tuple[int, int, int]]:
    return int(key["i"]), int(key["j"]), tuple(int(value) for value in key["R"])


class _Manifest:
    """Pair records and symmetry multiplicities of one ``Atom_N`` job."""

    def __init__(self, directory: Path):
        self.path = directory / MANIFEST_NAME
        self.data: dict = {}
        self.records: list[dict] = []
        self.reduced = False
        self.orbit_size: dict[tuple, int] = {}
        self.center_size: dict[tuple, int] = {}
        if self.path.is_file():
            self._load(directory)

    def __bool__(self) -> bool:
        return bool(self.data)

    @property
    def spec(self) -> dict:
        return self.data.get("spec", {})

    def _load(self, directory: Path) -> None:
        from rsutil.exchange.jobs import read_exchange_manifest

        self.data = read_exchange_manifest(self.path)
        spec = self.spec
        records = spec.get("pairs", self.data.get("pairs"))
        if records is None:
            records = [{"key": key} for key in spec["pair_keys"]]
        if not isinstance(records, list):
            raise ValueError(f"{self.path} has invalid pair evidence")
        self.records = records
        self.reduced = bool(spec.get("symmetry_reduction_applied", False))
        if not self.reduced:
            return
        missing = [record for record in records if "symmetry_orbit" not in record]
        fallback = self._reconstruct_orbits(directory, missing) if missing else {}
        for record in records:
            key = _key_tuple(record["key"])
            orbit = record.get("symmetry_orbit")
            if orbit is not None:
                self.orbit_size[key] = len(orbit)
                self.center_size[key] = int(record.get("center_multiplicity", len(orbit)))
            else:
                self.orbit_size[key], self.center_size[key] = fallback[key]

    def _reconstruct_orbits(self, directory: Path, records: list[dict]) -> dict:
        # Older manifests record pair keys and the exact magnetic context, so
        # rebuild their orbits with the same machinery ``rsutil -J`` used.
        from rsutil.core import PairKey
        from rsutil.exchange.reference import build_structure_and_analyzer, read_namelists
        from rsutil.exchange.symmetry import pair_key_orbit, periodic_symmetry_operations

        spec = self.spec
        input_nml, lattice_nml = read_namelists(directory / "input.nml", directory / "lattice.nml")
        structure, analyzer = build_structure_and_analyzer(lattice_nml, input_nml)

        def _prop(site, name):
            value = site.properties.get(name)
            return None if value is None else str(value)

        operations = periodic_symmetry_operations(
            structure,
            analyzer,
            soc=bool(spec.get("soc", False)),
            magnetic_axis=spec.get("magnetic_axis"),
            magnetic_reference=spec.get("magnetic_reference", "unknown"),
            site_identities=tuple(
                (str(site.species_string), _prop(site, "rs_label"), _prop(site, "rs_type_index"))
                for site in structure.sites
            ),
        )
        result = {}
        for record in records:
            key = PairKey.from_dict(record["key"])
            orbit = pair_key_orbit(key, operations)
            result[key.as_tuple] = (len(orbit), sum(member.i == key.i for member in orbit))
        return result

    def match(self, displacement: np.ndarray, distance: float, types: tuple[int, int] | None,
              *, source: Path, line: int) -> dict:
        candidates = [
            record for record in self.records
            if (types is None or (record.get("rs_type_i") == types[0] and record.get("rs_type_j") == types[1]))
            and record.get("cartesian_displacement") is not None
            and np.allclose(record["cartesian_displacement"], displacement, atol=_MATCH_TOL, rtol=0)
            and abs(float(record["distance"]) - float(distance)) <= _MATCH_TOL
        ]
        if len(candidates) == 1:
            return candidates[0]
        distances = [float(record["distance"]) for record in self.records if "distance" in record]
        span = f"{min(distances):.4f}-{max(distances):.4f} alat" if distances else "unknown"
        reason = "matches no manifest pair" if not candidates else f"matches {len(candidates)} manifest pairs"
        raise ValueError(
            f"{source}:{line}: pair at r = {distance:.6f} alat, displacement "
            f"{np.array2string(np.asarray(displacement), precision=5)} {reason} in {self.path} "
            f"(manifest distances {span}). The manifest may come from a different lattice or "
            "cutoff than this output; regenerate the job or move the stale manifest aside."
        )

    def weights(self, key: tuple) -> tuple[float, float]:
        if not self.reduced:
            return 1.0, 1.0
        try:
            return float(self.orbit_size[key]), float(self.center_size[key])
        except KeyError as exc:
            raise ValueError(f"{self.path} has no symmetry multiplicity for pair {key}") from exc


def _cluster_species(directory: Path) -> list[str]:
    try:
        from rsutil.exchange.reference import read_rs_clust

        cluster = read_rs_clust(directory / "clust", directory / "input.nml")
        return [str(site.specie.symbol) for site in cluster]
    except (OSError, ImportError, KeyError, TypeError, ValueError):
        return []


def _is_onsite(distance: float, displacement: np.ndarray) -> bool:
    return abs(float(distance)) <= _ONSITE_TOL and float(np.linalg.norm(displacement)) <= _ONSITE_TOL


# --------------------------------------------------------------------------
# Loaders
# --------------------------------------------------------------------------

def _fill_from_record(row: PairRow, record: dict, manifest: _Manifest, inputs: RunInputs) -> None:
    key = _key_tuple(record["key"])
    row.type_i = int(record.get("rs_type_i", row.type_i) or row.type_i)
    row.type_j = int(record.get("rs_type_j", row.type_j) or row.type_j)
    row.species_i = inputs.label(row.type_i)
    row.species_j = inputs.label(row.type_j)
    row.site_i, row.site_j = key[0], key[1]
    row.origin_species = inputs.site_label(key[0]) if inputs.site_types else row.species_i
    row.weight, row.center_weight = manifest.weights(key)


def load_exchange_pairs(origins: Sequence[tuple[str, Path]], *, include_onsite: bool = False) -> list[PairRow]:
    """Read ``jijso.out`` and ``dijso.out`` of each origin into merged rows.

    J and D for the same pair are joined on (itype, jtype, displacement).
    Zero-distance exchange terms are dropped unless ``include_onsite``.
    """

    rows: list[PairRow] = []
    for label, directory in origins:
        inputs = RunInputs.find(directory)
        manifest = _Manifest(directory)
        merged: dict[tuple, PairRow] = {}
        for filename, value_slice, radius_col, columns in (
            (JIJ_FILE, slice(5, 6), 6, 7),
            (DIJ_FILE, slice(5, 8), 8, 9),
        ):
            path = directory / filename
            if not path.is_file():
                continue
            data = iter_numeric_rows(path, columns)
            for line, values in enumerate(data, start=1):
                type_i, type_j = int(round(values[0])), int(round(values[1]))
                displacement = np.asarray(values[2:5], dtype=float)
                distance = float(values[radius_col])
                onsite = _is_onsite(distance, displacement)
                if onsite and not include_onsite:
                    continue
                key = (type_i, type_j, tuple(np.round(displacement, 4)))
                row = merged.get(key)
                if row is None:
                    row = PairRow(
                        origin=label, directory=directory,
                        type_i=type_i, type_j=type_j,
                        species_i=inputs.label(type_i), species_j=inputs.label(type_j),
                        origin_species=inputs.label(type_i),
                        displacement=displacement, distance=distance, onsite=onsite,
                    )
                    if manifest and not onsite:
                        record = manifest.match(displacement, distance, (type_i, type_j), source=path, line=line)
                        _fill_from_record(row, record, manifest, inputs)
                    merged[key] = row
                if filename == JIJ_FILE:
                    row.J = float(values[value_slice][0])
                else:
                    row.D = np.asarray(values[value_slice], dtype=float)
        rows.extend(merged.values())
    return rows


def load_damping_pairs(origins: Sequence[tuple[str, Path]], component: str = "transverse") -> list[PairRow]:
    """Read ``alldampings.out`` rows; onsite terms are kept and flagged."""

    column = DAMPING_COMPONENTS[component]
    rows: list[PairRow] = []
    for label, directory in origins:
        path = directory / DAMPING_FILE
        if not path.is_file():
            continue
        inputs = RunInputs.find(directory)
        manifest = _Manifest(directory)
        cluster_species = _cluster_species(directory)
        data = iter_numeric_rows(path, 16)
        for line, values in enumerate(data, start=1):
            # alldampings.out prints rij = ri - rj; store r_j - r_i like jijso.
            displacement = -np.asarray(values[13:16], dtype=float)
            distance = float(values[12])
            onsite = _is_onsite(distance, displacement)
            center = int(round(values[0])) - 1
            neighbor = int(round(values[1])) - 1
            origin_species = inputs.site_label(center) if inputs.site_types else label
            species_j = cluster_species[neighbor] if 0 <= neighbor < len(cluster_species) else "Unknown"
            row = PairRow(
                origin=label, directory=directory,
                type_i=0, type_j=0,
                species_i=origin_species, species_j=species_j, origin_species=origin_species,
                displacement=displacement, distance=distance, onsite=onsite,
                alpha=float(values[column]),
                extra={"tensor": np.asarray(values[2:11], dtype=float).reshape(3, 3)},
            )
            record = None
            if manifest:
                try:
                    record = manifest.match(displacement, distance, None, source=path, line=line)
                except ValueError:
                    if not onsite:
                        raise
            if record is not None:
                _fill_from_record(row, record, manifest, inputs)
            elif onsite:
                if manifest:
                    center = int(manifest.spec.get("center_site_index", center))
                site_species = inputs.site_label(center) if inputs.site_types else origin_species
                row.species_i = row.species_j = row.origin_species = site_species
                row.site_i = row.site_j = center
            rows.append(row)
    return rows


# --------------------------------------------------------------------------
# Site sums
# --------------------------------------------------------------------------

def site_sums(rows: Iterable[PairRow], attribute: str) -> dict[str, float]:
    """Center-weighted sum of ``attribute`` per origin folder (J0 or alpha_i)."""

    totals: dict[str, float] = {}
    for row in rows:
        value = getattr(row, attribute)
        if value is None:
            continue
        if attribute == "J" and row.onsite:
            continue
        totals[row.origin] = totals.get(row.origin, 0.0) + row.center_weight * float(value)
    return totals


def mean_field_tc(rows: Sequence[PairRow]) -> tuple[float, np.ndarray, list[str]]:
    """Multi-sublattice mean-field Curie temperature in K.

    Sublattices are RS types.  ``M[a, b]`` is the center-weighted exchange
    from an origin of type ``a`` to all neighbors of type ``b``, averaged over
    the origin folders of type ``a``.  With the convention
    ``H = -sum_{i != j} J_ij e_i . e_j`` the estimate is
    ``T_c = 2/3 * max eig(M) / k_B``.
    """

    exchange = [row for row in rows if row.J is not None and not row.onsite]
    if not exchange:
        raise ValueError("no intersite Jij rows to sum")
    types = sorted({row.type_i for row in exchange} | {row.type_j for row in exchange})
    index = {value: position for position, value in enumerate(types)}
    matrix = np.zeros((len(types), len(types)))
    origins_per_type: dict[int, set[str]] = {}
    for row in exchange:
        matrix[index[row.type_i], index[row.type_j]] += row.center_weight * row.J
        origins_per_type.setdefault(row.type_i, set()).add(row.origin)
    for type_index, origins in origins_per_type.items():
        matrix[index[type_index]] /= max(len(origins), 1)
    # Types without their own origin folder (e.g. induced, non-computed
    # moments) cannot carry a sublattice field; keep only computed rows.
    computed = [index[value] for value in types if value in origins_per_type]
    reduced = matrix[np.ix_(computed, computed)]
    eigenvalues = np.linalg.eigvals(reduced)
    lam = float(np.max(eigenvalues.real))
    labels = []
    by_type = {row.type_i: row.species_i for row in exchange}
    by_type.update({row.type_j: row.species_j for row in exchange if row.type_j not in by_type})
    for value in types:
        if value in origins_per_type:
            labels.append(by_type.get(value, f"type{value}"))
    return 2.0 / 3.0 * lam * MRY_TO_KELVIN, reduced, labels


def warn(message: str) -> None:
    print(f"warning: {message}", file=sys.stderr)
