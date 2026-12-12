"""Parsers and job status for SLC runs of RS-LMTO-ASA.

Files (rslmtoasa ``docs/slc_finite_displacement.md`` §5):

``jtens.out``
    ``#`` header and one row of 39 columns per pair: pair number, cluster
    indices i/j, types, actual positions, (nominally) equilibrium positions,
    ``T`` row-major, ``J``, ``D``, ``A`` row-major.  Components that LKAG does
    not define for the spin axis are ``NaN``.  Up to rslmtoasa ``bd217c7``
    columns 12-17 repeated the actual positions; ``de174af`` writes ``cr_eq``.
    Equilibrium positions are always taken from ``cluster_map.out`` (via the
    cluster indices) and columns 12-17 are cross-checked against it: they must
    equal ``cr_eq`` (or, for the old binaries, ``cr``).
``cluster_map.out``
    One row per cluster site with ``cr_eq`` and ``cr``.
``report.out``
    ``rslmto finished: status=ok slc_mode=<m> converged=<T|F|n/a>`` on success.
``fermi.out``
    ``# fermi (Ry)`` and one value (with ``keep_input``).

Job states (design §1.4): ``missing``, ``running``, ``failed``,
``not_converged``, ``invalid``, ``converged``.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from ..campaign.ht17 import (
    EXECUTION_EXITED_NONZERO,
    EXECUTION_EXITED_ZERO,
    EXECUTION_NOT_RUN,
    EXECUTION_RUNNING_OR_UNKNOWN,
    EXECUTION_SCHEMA_VERSION,
    EXECUTION_SIGNALED,
    OUTPUT_NO_OUTPUT,
    OUTPUT_PARSE_INVALID,
    OUTPUT_PARSE_VALID,
    SCIENTIFIC_CONVERGED,
    SCIENTIFIC_NOT_APPLICABLE,
    SCIENTIFIC_NOT_CONVERGED,
    SCIENTIFIC_UNKNOWN,
)
from ..core.hashing import hash_file
from .symmetry import Key

SLC_STAGE_SCHEMA = "rsutil-slc-stage-v1"
SLC_MANIFEST_FILENAME = "slc_manifest.json"
EXECUTION_FILENAME = "rsutil_execution.json"

STATE_CONVERGED = "converged"
STATE_MISSING = "missing"
STATE_RUNNING = "running"
STATE_FAILED = "failed"
STATE_NOT_CONVERGED = "not_converged"
STATE_INVALID = "invalid"
STATES = (STATE_CONVERGED, STATE_MISSING, STATE_RUNNING, STATE_FAILED, STATE_NOT_CONVERGED, STATE_INVALID)

POSITION_TOLERANCE = 1e-6

_FINISHED_RE = re.compile(
    r"^\s*rslmto finished:\s*status=(?P<status>\S+)\s+slc_mode=(?P<mode>\S+)\s+converged=(?P<conv>\S+)\s*$"
)
_FERMI_LOG_RE = re.compile(r"Free Fermi energy:\s*([-+]?\d+\.\d+(?:[eEdD][-+]?\d+)?)")
_SCF_DIFF_RE = re.compile(r"(?:Not converged! Diff=|Converged!)\s*([-+]?\d*\.\d+(?:[eEdD][-+]?\d+)?)")
_RMS_DIFF_RE = re.compile(r"^\s*Total RMS Diff:\s*(\S+)", re.MULTILINE)

#: Gate for ``accept_not_converged``: a run whose SCF ended ``converged=F`` is only
#: usable when its last mixing residual is at most ``ACCEPT_MAX_SCF_DIFF`` and at most
#: ``ACCEPT_MAX_SCF_GROWTH`` times the smallest residual along the run (a run that
#: approached self-consistency and then diverged is refused, however small its
#: residual still is).
ACCEPT_MAX_SCF_DIFF = 1.0e-6
ACCEPT_MAX_SCF_GROWTH = 10.0
SCF_LOG_FILENAME = "rslmto.log"


class SLCParseError(ValueError):
    """Raised for malformed or inconsistent SLC output files."""


# --------------------------------------------------------------------------- jtens.out
@dataclass(frozen=True, eq=False)
class JtensData:
    header: Mapping[str, Any]
    pair: np.ndarray
    i: np.ndarray
    j: np.ndarray
    iz_i: np.ndarray
    iz_j: np.ndarray
    r_i: np.ndarray
    r_j: np.ndarray
    r_i_eq: np.ndarray
    r_j_eq: np.ndarray
    T: np.ndarray
    J: np.ndarray
    D: np.ndarray
    A: np.ndarray

    @property
    def n_pairs(self) -> int:
        return len(self.pair)

    @property
    def spin_axis(self) -> tuple[float, float, float] | None:
        return self.header.get("spin_axis")


def _bool_token(value: str) -> bool:
    token = value.strip().upper().strip(".")
    if token in ("T", "TRUE"):
        return True
    if token in ("F", "FALSE"):
        return False
    raise SLCParseError(f"not a Fortran logical: {value!r}")


def parse_jtens_header(lines: Sequence[str]) -> dict[str, Any]:
    header: dict[str, Any] = {}
    for line in lines:
        text = line.lstrip("#").strip()
        if text.startswith("version "):
            tokens = text.split()
            header["version"] = tokens[1] if len(tokens) > 1 else None
            if "commit" in tokens:
                header["commit"] = tokens[tokens.index("commit") + 1] if tokens.index("commit") + 1 < len(tokens) else None
        elif text.startswith("calctype "):
            tokens = text.split()
            for name, value in zip(tokens[0::2], tokens[1::2]):
                if name in ("nsp", "lld"):
                    header[name] = int(value)
                elif name in ("hoh", "ccor_2c", "soc", "sym_term"):
                    header[name] = _bool_token(value)
                else:
                    header[name] = value
        elif text.startswith("nmax "):
            header["nmax"] = int(text.split()[1])
        elif text.startswith("spin_axis"):
            tokens = text.split()
            if len(tokens) >= 4 and tokens[1] != "n/a":
                header["spin_axis"] = tuple(float(value) for value in tokens[1:4])
            else:
                header["spin_axis"] = None
    return header


def parse_jtens(path: str | Path) -> JtensData:
    """Parse ``jtens.out``; raises :class:`SLCParseError` on malformed content."""

    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise SLCParseError(f"cannot read {path}: {exc}") from exc
    lines = text.splitlines()
    header = parse_jtens_header([line for line in lines if line.startswith("#")])
    rows = []
    for number, line in enumerate(lines, start=1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 39:
            raise SLCParseError(f"{path}:{number}: expected 39 columns, found {len(fields)}")
        try:
            rows.append([float(value.replace("D", "E").replace("d", "e")) for value in fields])
        except ValueError as exc:
            raise SLCParseError(f"{path}:{number}: {exc}") from exc
    data = np.array(rows, dtype=float).reshape(-1, 39)
    return JtensData(
        header=header,
        pair=data[:, 0].astype(int),
        i=data[:, 1].astype(int),
        j=data[:, 2].astype(int),
        iz_i=data[:, 3].astype(int),
        iz_j=data[:, 4].astype(int),
        r_i=data[:, 5:8],
        r_j=data[:, 8:11],
        r_i_eq=data[:, 11:14],
        r_j_eq=data[:, 14:17],
        T=data[:, 17:26].reshape(-1, 3, 3),
        J=data[:, 26],
        D=data[:, 27:30],
        A=data[:, 30:39].reshape(-1, 3, 3),
    )


# --------------------------------------------------------------------------- cluster_map.out
@dataclass(frozen=True)
class ClusterSite:
    index: int
    iz: int
    label: str
    symbol: str
    cr_eq: tuple[float, float, float]
    cr: tuple[float, float, float]
    is_inclu: bool
    is_local: bool
    is_displaced: bool
    has_site_strux: bool
    num: int
    translation: tuple[int, int, int] | None


def parse_cluster_map(path: str | Path) -> list[ClusterSite]:
    path = Path(path)
    sites = []
    for number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 18:
            raise SLCParseError(f"{path}:{number}: expected 18 columns, found {len(fields)}")
        try:
            translation = None if fields[15] == "n/a" else tuple(int(value) for value in fields[15:18])
            sites.append(
                ClusterSite(
                    index=int(fields[0]),
                    iz=int(fields[1]),
                    label=fields[2],
                    symbol=fields[3],
                    cr_eq=tuple(float(value) for value in fields[4:7]),
                    cr=tuple(float(value) for value in fields[7:10]),
                    is_inclu=_bool_token(fields[10]),
                    is_local=_bool_token(fields[11]),
                    is_displaced=_bool_token(fields[12]),
                    has_site_strux=_bool_token(fields[13]),
                    num=int(fields[14]),
                    translation=translation,  # type: ignore[arg-type]
                )
            )
        except ValueError as exc:
            raise SLCParseError(f"{path}:{number}: {exc}") from exc
    return sites


# --------------------------------------------------------------------------- report / fermi
def parse_report_status(path: str | Path) -> dict[str, Any]:
    """Status line and ``slc`` diagnostics of ``report.out``."""

    path = Path(path)
    result: dict[str, Any] = {"finished": False, "status": None, "slc_mode": None, "converged": None, "slc_lines": []}
    if not path.is_file():
        return result
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = _FINISHED_RE.match(line)
        if match:
            result["finished"] = match.group("status") == "ok"
            result["status"] = match.group("status")
            result["slc_mode"] = match.group("mode")
            conv = match.group("conv")
            result["converged"] = None if conv == "n/a" else _bool_token(conv)
        elif line.startswith("slc"):
            result["slc_lines"].append(line.strip())
    return result


def read_fermi(directory: str | Path) -> float:
    """Host Fermi energy (Ry): ``fermi.out``, then ``&energy fermi``, then the log."""

    directory = Path(directory)
    fermi_out = directory / "fermi.out"
    if fermi_out.is_file():
        for line in fermi_out.read_text(encoding="utf-8").splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                return float(line.split()[0].replace("D", "E"))
    input_nml = directory / "input.nml"
    if input_nml.is_file():
        import f90nml

        namelist = f90nml.read(str(input_nml))
        energy = namelist.get("energy", {})
        if "fermi" in energy:
            return float(energy["fermi"])
    for log in sorted(directory.glob("*.log")):
        matches = _FERMI_LOG_RE.findall(log.read_text(encoding="utf-8", errors="replace"))
        if matches:
            return float(matches[-1])
    raise SLCParseError(f"no Fermi energy found in {directory}")


# --------------------------------------------------------------------------- stage manifest
def load_stage(stage: str | Path) -> tuple[dict[str, Any], Path]:
    """Load ``slc_manifest.json`` from a stage directory or the file itself."""

    supplied = Path(stage).expanduser().resolve()
    manifest_path = supplied / SLC_MANIFEST_FILENAME if supplied.is_dir() else supplied
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise SLCParseError(f"cannot read SLC stage manifest {manifest_path}: {exc}") from exc
    if not isinstance(data, dict) or data.get("schema_version") != SLC_STAGE_SCHEMA:
        raise SLCParseError(f"unsupported SLC stage manifest: {manifest_path}")
    return data, manifest_path.parent


def stage_path(root: Path, relative: str) -> Path:
    candidate = Path(relative)
    if candidate.is_absolute() or ".." in candidate.parts:
        raise SLCParseError(f"unsafe path in SLC manifest: {relative!r}")
    return root / candidate


def load_pairs(root: Path, family: Mapping[str, Any]) -> dict[str, Any]:
    path = stage_path(root, family["pairs_file"])
    if hash_file(path) != family["pairs_hash"]:
        raise SLCParseError(f"pair list {path} does not match its recorded hash")
    return json.loads(path.read_text(encoding="utf-8"))


# --------------------------------------------------------------------------- job status
@dataclass(frozen=True)
class JobStatus:
    job_id: str
    phase: str
    path: str
    state: str
    execution_status: str = EXECUTION_NOT_RUN
    output_status: str = OUTPUT_NO_OUTPUT
    scientific_status: str = SCIENTIFIC_UNKNOWN
    messages: tuple[str, ...] = ()
    details: Mapping[str, Any] = field(default_factory=dict)

    @property
    def converged(self) -> bool:
        return self.state == STATE_CONVERGED

    def to_dict(self) -> dict[str, Any]:
        return {
            "job_id": self.job_id,
            "phase": self.phase,
            "path": self.path,
            "state": self.state,
            "execution_status": self.execution_status,
            "output_status": self.output_status,
            "scientific_status": self.scientific_status,
            "messages": list(self.messages),
            "details": dict(self.details),
        }


def read_execution(job_dir: Path, *, stage_id: str, job_id: str) -> tuple[str, Mapping[str, Any] | None, str | None]:
    """Execution axis from ``rsutil_execution.json`` (HT evidence schema)."""

    path = job_dir / EXECUTION_FILENAME
    if not path.is_file():
        return EXECUTION_NOT_RUN, None, None
    try:
        evidence = json.loads(path.read_text(encoding="utf-8"))
        if evidence.get("schema_version") != EXECUTION_SCHEMA_VERSION:
            raise ValueError(f"unsupported execution schema {evidence.get('schema_version')!r}")
        identity = evidence.get("identity") or {}
        if identity.get("slc_stage_id") != stage_id or identity.get("job_id") != job_id:
            return EXECUTION_RUNNING_OR_UNKNOWN, evidence, "execution evidence belongs to a different job"
        if evidence.get("status") == "running":
            return EXECUTION_RUNNING_OR_UNKNOWN, evidence, None
        code = evidence.get("return_code")
        if not isinstance(code, int):
            raise ValueError("final execution evidence has no integer return_code")
        if code == 0:
            return EXECUTION_EXITED_ZERO, evidence, None
        if isinstance(evidence.get("signal"), int) and evidence["signal"] > 0:
            return EXECUTION_SIGNALED, evidence, None
        return EXECUTION_EXITED_NONZERO, evidence, None
    except Exception as exc:
        return EXECUTION_RUNNING_OR_UNKNOWN, None, f"unreadable execution evidence: {exc}"


def _check_exchange_outputs(
    job_dir: Path, job: Mapping[str, Any], pairs: Mapping[str, Any] | None, reference_nmax: int | None
) -> tuple[list[str], dict[str, Any]]:
    """Validate ``jtens.out``/``cluster_map.out`` of a reference or displaced run."""

    problems: list[str] = []
    details: dict[str, Any] = {}
    jtens = parse_jtens(job_dir / "jtens.out")
    details["nmax"] = jtens.header.get("nmax")
    details["commit"] = jtens.header.get("commit")
    expected_pairs = len(pairs["pairs"]) if pairs else None
    if expected_pairs is not None and jtens.n_pairs != expected_pairs:
        problems.append(f"jtens.out has {jtens.n_pairs} pairs, expected {expected_pairs}")
    if list(jtens.pair) != list(range(1, jtens.n_pairs + 1)):
        problems.append("jtens.out pair numbers are not 1..n in order")
    if jtens.header.get("nsp") is not None and int(jtens.header["nsp"]) != int(job["nsp"]):
        problems.append(f"jtens.out nsp {jtens.header['nsp']} differs from the job's {job['nsp']}")
    if job.get("use_soc"):
        axis = jtens.spin_axis
        if axis is None or not np.allclose(axis, job["axis"], atol=1e-6):
            problems.append(f"jtens.out spin_axis {axis} differs from the job axis {job['axis']}")
    if reference_nmax is not None and details["nmax"] is not None and details["nmax"] != reference_nmax:
        problems.append(f"nmax {details['nmax']} differs from the reference run ({reference_nmax})")
    if not np.all(np.isfinite(jtens.J)):
        problems.append("jtens.out has non-finite J values")
    cluster_path = job_dir / "cluster_map.out"
    if not cluster_path.is_file():
        problems.append("cluster_map.out is missing")
        return problems, details
    cluster = {site.index: site for site in parse_cluster_map(cluster_path)}
    if pairs:
        for row, entry in enumerate(pairs["pairs"][: jtens.n_pairs]):
            site_i = cluster.get(int(jtens.i[row]))
            site_j = cluster.get(int(jtens.j[row]))
            if site_i is None or site_j is None:
                problems.append(f"pair {row + 1}: cluster index not in cluster_map.out")
                break
            if not (
                np.allclose(site_i.cr_eq, entry["ri_alat"], atol=POSITION_TOLERANCE)
                and np.allclose(site_j.cr_eq, entry["rj_alat"], atol=POSITION_TOLERANCE)
            ):
                problems.append(f"pair {row + 1}: equilibrium positions differ from the generated pair list")
                break
    columns = _jtens_eq_columns(jtens, cluster)
    details["jtens_eq_columns"] = columns
    if columns == "inconsistent":
        problems.append("jtens.out columns 12-17 match neither cr_eq nor cr of cluster_map.out")
    displaced = [site for site in cluster.values() if site.is_displaced]
    expected = job.get("disp_vec_alat")
    if expected is None or not np.any(np.asarray(expected)):
        if any(not np.allclose(site.cr, site.cr_eq, atol=1e-12) for site in displaced):
            problems.append("cluster_map.out shows a displacement in an undisplaced run")
    else:
        if len(displaced) != 1:
            problems.append(f"expected one displaced site, cluster_map.out has {len(displaced)}")
        else:
            site = displaced[0]
            if not np.allclose(site.cr_eq, job["disp_site_alat"], atol=POSITION_TOLERANCE):
                problems.append("displaced site is not the requested disp_site")
            if not np.allclose(np.subtract(site.cr, site.cr_eq), expected, atol=1e-10):
                problems.append("displacement in cluster_map.out differs from disp_vec")
    return problems, details


def _jtens_eq_columns(jtens: JtensData, cluster: Mapping[int, ClusterSite]) -> str:
    """``"cr_eq"`` (rslmtoasa >= de174af), ``"cr"`` (columns 12-17 repeat the actual
    positions: bd217c7 and older; harmless, ``cluster_map.out`` is used) or
    ``"inconsistent"``."""

    def matches(attribute: str) -> bool:
        for row in range(jtens.n_pairs):
            site_i, site_j = cluster.get(int(jtens.i[row])), cluster.get(int(jtens.j[row]))
            if site_i is None or site_j is None:
                return False
            if not (
                np.allclose(jtens.r_i_eq[row], getattr(site_i, attribute), atol=POSITION_TOLERANCE)
                and np.allclose(jtens.r_j_eq[row], getattr(site_j, attribute), atol=POSITION_TOLERANCE)
            ):
                return False
        return True

    if matches("cr_eq"):
        return "cr_eq"
    if matches("cr"):
        return "cr"
    return "inconsistent"


def parse_scf_history(job_dir: str | Path) -> dict[str, Any] | None:
    """SCF mixing residuals of a run: per-step ``Diff`` values from the captured
    stdout (``rslmto.log``) and the final ``Total RMS Diff`` of ``report.out``.

    Returns ``None`` when neither is available.
    """

    job_dir = Path(job_dir)
    diffs: list[float] = []
    log = job_dir / SCF_LOG_FILENAME
    if log.is_file():
        text = log.read_text(encoding="utf-8", errors="replace")
        diffs = [float(value.replace("D", "E").replace("d", "e")) for value in _SCF_DIFF_RE.findall(text)]
    final_rms = None
    report = job_dir / "report.out"
    if report.is_file():
        found = _RMS_DIFF_RE.findall(report.read_text(encoding="utf-8", errors="replace"))
        if found:
            try:
                final_rms = float(found[-1].replace("D", "E"))
            except ValueError:
                final_rms = float("nan")
    if not diffs and final_rms is None:
        return None
    final = diffs[-1] if diffs else float(final_rms)  # type: ignore[arg-type]
    minimum = min(diffs) if diffs else final
    growth = final / minimum if minimum > 0 else (1.0 if final == minimum else float("inf"))
    return {
        "steps": len(diffs),
        "final_diff": final,
        "min_diff": minimum,
        "growth": growth,
        "final_rms": final_rms,
    }


def scf_acceptance(scf: Mapping[str, Any] | None) -> tuple[bool, str]:
    """Whether a ``converged=F`` run may be accepted (see ``ACCEPT_MAX_SCF_DIFF``)."""

    if scf is None:
        return False, "SCF residual history unavailable (no rslmto.log Diff lines, no 'Total RMS Diff')"
    final = float(scf["final_diff"])
    if not math.isfinite(final) or final > ACCEPT_MAX_SCF_DIFF:
        return False, f"final SCF residual {final:.3e} exceeds {ACCEPT_MAX_SCF_DIFF:.1e}"
    if not math.isfinite(float(scf["growth"])) or float(scf["growth"]) > ACCEPT_MAX_SCF_GROWTH:
        return False, (
            f"SCF residual grew from {float(scf['min_diff']):.3e} to {final:.3e} "
            f"(x{float(scf['growth']):.1f} > {ACCEPT_MAX_SCF_GROWTH:g}): diverging"
        )
    return True, f"final SCF residual {final:.3e}, growth x{float(scf['growth']):.2f}"


def is_usable(status: "JobStatus", accept_not_converged: bool = False) -> bool:
    """``converged``, or (with ``accept_not_converged``) ``not_converged`` with an
    acceptable SCF residual history."""

    if status.state == STATE_CONVERGED:
        return True
    return bool(
        accept_not_converged
        and status.state == STATE_NOT_CONVERGED
        and status.details.get("scf", {}).get("acceptable", False)
    )


def job_status(
    root: Path,
    stage: Mapping[str, Any],
    job: Mapping[str, Any],
    *,
    pairs: Mapping[str, Any] | None = None,
    reference_nmax: int | None = None,
) -> JobStatus:
    """Classify one job from files only (never queries a scheduler)."""

    job_dir = stage_path(root, job["path"])
    base = {"job_id": job["job_id"], "phase": job["phase"], "path": job["path"]}
    if job.get("state") != "materialized" or not job_dir.is_dir():
        return JobStatus(state=STATE_MISSING, messages=("job not materialized",), **base)
    execution, evidence, problem = read_execution(job_dir, stage_id=stage["stage_id"], job_id=job["job_id"])
    report = parse_report_status(job_dir / "report.out")
    needs_scf = job["phase"] == "host_axis" or (job["phase"] in ("reference", "displaced") and job.get("pre_processing") == "newclubulk")
    exchange_job = job["phase"] in ("reference", "displaced")
    messages: list[str] = [problem] if problem else []
    outputs_present = (job_dir / ("jtens.out" if exchange_job else "fermi.out")).is_file()
    output_status = OUTPUT_NO_OUTPUT
    scientific = SCIENTIFIC_UNKNOWN
    details: dict[str, Any] = {"report": {key: report[key] for key in ("status", "slc_mode", "converged")}}
    if evidence is not None:
        details["return_code"] = evidence.get("return_code")
    if execution in (EXECUTION_EXITED_NONZERO, EXECUTION_SIGNALED):
        return JobStatus(state=STATE_FAILED, execution_status=execution, messages=tuple(messages + ["process failed"]), details=details, **base)
    if execution == EXECUTION_NOT_RUN and not outputs_present and not report["finished"]:
        return JobStatus(state=STATE_MISSING, execution_status=execution, messages=tuple(messages), details=details, **base)
    if execution == EXECUTION_RUNNING_OR_UNKNOWN or (execution == EXECUTION_NOT_RUN and not report["finished"]):
        return JobStatus(state=STATE_RUNNING, execution_status=execution, messages=tuple(messages), details=details, **base)
    if not report["finished"]:
        messages.append("exit 0 without the 'rslmto finished: status=ok' line")
        return JobStatus(state=STATE_FAILED, execution_status=execution, messages=tuple(messages), details=details, **base)
    if needs_scf:
        scientific = SCIENTIFIC_CONVERGED if report["converged"] else SCIENTIFIC_NOT_CONVERGED
        scf = parse_scf_history(job_dir)
        if scf is not None:
            details["scf"] = scf
        if scientific == SCIENTIFIC_NOT_CONVERGED:
            acceptable, reason = scf_acceptance(scf)
            details.setdefault("scf", {})["acceptable"] = acceptable
            messages.append(("acceptable if explicitly accepted: " if acceptable else "not acceptable: ") + reason)
    else:
        scientific = SCIENTIFIC_NOT_APPLICABLE
    try:
        if exchange_job:
            problems, extra = _check_exchange_outputs(job_dir, job, pairs, reference_nmax)
            details.update(extra)
        else:
            problems = []
            details["fermi"] = read_fermi(job_dir)
            for label in job.get("labels", ()):
                if not (job_dir / f"{label}_out.nml").is_file():
                    problems.append(f"{label}_out.nml is missing")
    except (SLCParseError, OSError, ValueError) as exc:
        problems = [str(exc)]
    if problems:
        return JobStatus(
            state=STATE_INVALID,
            execution_status=execution,
            output_status=OUTPUT_PARSE_INVALID,
            scientific_status=scientific,
            messages=tuple(messages + problems),
            details=details,
            **base,
        )
    output_status = OUTPUT_PARSE_VALID
    if execution != EXECUTION_EXITED_ZERO:
        messages.append("outputs are valid but execution evidence is missing")
        return JobStatus(state=STATE_RUNNING, execution_status=execution, output_status=output_status, scientific_status=scientific, messages=tuple(messages), details=details, **base)
    if scientific == SCIENTIFIC_NOT_CONVERGED:
        return JobStatus(state=STATE_NOT_CONVERGED, execution_status=execution, output_status=output_status, scientific_status=scientific, messages=tuple(messages), details=details, **base)
    return JobStatus(state=STATE_CONVERGED, execution_status=execution, output_status=output_status, scientific_status=scientific, messages=tuple(messages), details=details, **base)


def _families(stage: Mapping[str, Any]) -> dict[str, Mapping[str, Any]]:
    return {family["family_id"]: family for family in stage.get("families", [])}


def stage_status(stage: str | Path, *, phase: str | None = None) -> list[JobStatus]:
    """Status of every job (optionally of one phase), in manifest order."""

    data, root = load_stage(stage)
    families = _families(data)
    pair_cache: dict[str, Mapping[str, Any]] = {}
    statuses: dict[str, JobStatus] = {}
    jobs = data["jobs"]
    ordered = sorted(jobs, key=lambda item: ("host_axis", "reference", "displaced").index(item["phase"]))
    for job in ordered:
        if phase is not None and job["phase"] != phase and job["phase"] != "reference":
            continue
        pairs = None
        reference_nmax = None
        family_id = job.get("family_id")
        if family_id:
            if family_id not in pair_cache:
                pair_cache[family_id] = load_pairs(root, families[family_id])
            pairs = pair_cache[family_id]
        if job["phase"] == "displaced":
            parent = statuses.get(job["parents"][0])
            if parent is not None:
                reference_nmax = parent.details.get("nmax")
        statuses[job["job_id"]] = job_status(root, data, job, pairs=pairs, reference_nmax=reference_nmax)
    result = [statuses[job["job_id"]] for job in jobs if job["job_id"] in statuses]
    if phase is not None:
        result = [item for item in result if item.phase == phase]
    return result


def summarize_status(statuses: Sequence[JobStatus]) -> dict[str, dict[str, int]]:
    summary: dict[str, dict[str, int]] = {}
    for item in statuses:
        counts = summary.setdefault(item.phase, {state: 0 for state in STATES})
        counts[item.state] += 1
    return summary


# --------------------------------------------------------------------------- measurements
@dataclass(frozen=True, eq=False)
class DisplacementSeries:
    """All runs of one ``(spin axis, site k, direction)`` with the pair data.

    ``u_alat`` holds the signed displacements (0 for the reference);
    ``T[p, n]`` and ``J[p, n]`` the tensor and ``J`` of pair ``p`` at point ``n``.
    """

    sqa_id: str
    axis: tuple[float, float, float]
    site: int
    disp_id: str
    direction: np.ndarray
    neg_u_equivalent: bool
    pair_keys: tuple[Key, ...]
    u_alat: np.ndarray
    T: np.ndarray
    J: np.ndarray
    job_ids: tuple[str, ...]


def collect_measurements(
    stage: str | Path, *, accept_not_converged: bool = False
) -> tuple[list[DisplacementSeries], list[JobStatus]]:
    """Read every converged reference/displaced run of a stage into series.

    Only ``converged`` jobs enter (and, with ``accept_not_converged``,
    ``not_converged`` ones whose SCF residual passes ``scf_acceptance``); the full status list is returned so callers
    can report missing or failed points.
    """

    data, root = load_stage(stage)
    statuses = stage_status(stage)
    by_id = {item.job_id: item for item in statuses}
    families = _families(data)
    jobs = {job["job_id"]: job for job in data["jobs"]}
    grouped: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for job in data["jobs"]:
        if job["phase"] != "displaced":
            continue
        grouped.setdefault((job["family_id"], job["disp_id"], job["parents"][0]), []).append(job)
    series: list[DisplacementSeries] = []
    for (family_id, disp_id, reference_id), members in sorted(grouped.items()):
        family = families[family_id]
        pairs = load_pairs(root, family)
        keys = tuple(tuple(int(value) for value in entry["key"]) for entry in pairs["pairs"])
        points: list[tuple[float, np.ndarray, np.ndarray, str]] = []
        reference = jobs[reference_id]
        candidates = [reference] + sorted(members, key=lambda item: item["u_alat"] * item["sign"])
        for job in candidates:
            status = by_id.get(job["job_id"])
            if status is None or not is_usable(status, accept_not_converged):
                continue
            parsed = parse_jtens(stage_path(root, job["path"]) / "jtens.out")
            u = 0.0 if job["phase"] == "reference" else float(job["sign"]) * float(job["u_alat"])
            points.append((u, parsed.T, parsed.J, job["job_id"]))
        if not points:
            continue
        points.sort(key=lambda item: item[0])
        first = members[0]
        series.append(
            DisplacementSeries(
                sqa_id=family["sqa_id"],
                axis=tuple(family["axis"]),
                site=int(family["site"]),
                disp_id=disp_id,
                direction=np.asarray(first["direction"], dtype=float),
                neg_u_equivalent=bool(first.get("neg_u_equivalent", False)),
                pair_keys=keys,  # type: ignore[arg-type]
                u_alat=np.array([item[0] for item in points]),
                T=np.stack([item[1] for item in points], axis=1),
                J=np.stack([item[2] for item in points], axis=1),
                job_ids=tuple(item[3] for item in points),
            )
        )
    return series, statuses


__all__ = [
    "ClusterSite",
    "DisplacementSeries",
    "JobStatus",
    "JtensData",
    "SLCParseError",
    "SLC_MANIFEST_FILENAME",
    "SLC_STAGE_SCHEMA",
    "STATES",
    "collect_measurements",
    "job_status",
    "load_pairs",
    "load_stage",
    "parse_cluster_map",
    "parse_jtens",
    "parse_jtens_header",
    "parse_report_status",
    "read_execution",
    "read_fermi",
    "stage_path",
    "stage_status",
    "summarize_status",
]
