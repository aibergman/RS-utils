"""Completion, convergence and per-site observables of RS-LMTO runs.

Shared by the impurity and SLC stages:

* ``report.out``: ``rslmto finished: status=ok ... converged=T|F|n/a`` (written
  with ``keep_input`` or an ``slc_mode``), per-atom ``Spin moment of atom n``
  and ``Charge transfer at atom n``, ``Total RMS Diff``.
* the captured stdout (``rslmto.log``): one mixing residual per SCF step
  (``Not converged! Diff= x`` / ``Converged!x``).
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Mapping

SCF_LOG_FILENAME = "rslmto.log"

#: Gate for accepting a run whose SCF ended ``converged=F``: its last mixing
#: residual is at most ``ACCEPT_MAX_SCF_DIFF`` and at most
#: ``ACCEPT_MAX_SCF_GROWTH`` times the smallest residual along the run (a run
#: that approached self-consistency and then diverged is refused, however small
#: its residual still is).
ACCEPT_MAX_SCF_DIFF = 1.0e-6
ACCEPT_MAX_SCF_GROWTH = 10.0

_FINISHED_RE = re.compile(
    r"^\s*rslmto finished:\s*status=(?P<status>\S+)\s+slc_mode=(?P<mode>\S+)\s+converged=(?P<conv>\S+)\s*$"
)
_FERMI_LOG_RE = re.compile(r"Free Fermi energy:\s*([-+]?\d+\.\d+(?:[eEdD][-+]?\d+)?)")
_SCF_DIFF_RE = re.compile(r"(?:Not converged! Diff=|Converged!)\s*([-+]?\d*\.\d+(?:[eEdD][-+]?\d+)?)")
_RMS_DIFF_RE = re.compile(r"^\s*Total RMS Diff:\s*(\S+)", re.MULTILINE)
_NUMBER = r"([-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?|NaN|nan|-?Infinity)"
_SITE_PATTERNS = {
    "moment": re.compile(rf"^\s*Spin moment of atom\s+(\d+):\s*{_NUMBER}\s*$"),
    "moment_vector": re.compile(rf"^\s*Spin moment projections of atom\s+(\d+):\s*{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}\s*$"),
    "orbital_moment": re.compile(rf"^\s*Orbital moment of atom\s+(\d+):\s*{_NUMBER}\s*$"),
    "occupation": re.compile(rf"^\s*Occupation at atom\s+(\d+):\s*{_NUMBER}\s*$"),
    "charge_transfer": re.compile(rf"^\s*Charge transfer at atom\s+(\d+):\s*{_NUMBER}\s*$"),
}


class OutputParseError(ValueError):
    """Raised for malformed or missing RS-LMTO outputs."""


def _float(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def _bool_token(value: str) -> bool:
    token = value.strip().upper().strip(".")
    if token in ("T", "TRUE"):
        return True
    if token in ("F", "FALSE"):
        return False
    raise OutputParseError(f"not a Fortran logical: {value!r}")


def parse_report_status(path: str | Path) -> dict[str, Any]:
    """Completion line and ``slc`` diagnostics of ``report.out``."""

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


def parse_site_observables(path: str | Path) -> dict[int, dict[str, Any]]:
    """Per-atom moments and charges of ``report.out`` (keyed by RS-LMTO atom number).

    In an impurity run atom ``n`` is the ``n``-th ``inclu`` site; in a bulk run
    it is the ``n``-th type.  Only the quantities present are returned.
    """

    path = Path(path)
    sites: dict[int, dict[str, Any]] = {}
    if not path.is_file():
        return sites
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        for name, pattern in _SITE_PATTERNS.items():
            match = pattern.match(line)
            if match:
                atom = int(match.group(1))
                values = [_float(token) for token in match.groups()[1:]]
                sites.setdefault(atom, {})[name] = tuple(values) if name == "moment_vector" else values[0]
                break
    return sites


def read_fermi(directory: str | Path) -> float:
    """Fermi energy (Ry): ``fermi.out``, then ``&energy fermi``, then a log."""

    directory = Path(directory)
    fermi_out = directory / "fermi.out"
    if fermi_out.is_file():
        for line in fermi_out.read_text(encoding="utf-8").splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                return _float(line.split()[0])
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
            return _float(matches[-1])
    raise OutputParseError(f"no Fermi energy found in {directory}")


def parse_scf_history(job_dir: str | Path) -> dict[str, Any] | None:
    """SCF mixing residuals of a run: per-step ``Diff`` values from the captured
    stdout (``rslmto.log``) and the final ``Total RMS Diff`` of ``report.out``.

    Returns ``None`` when neither is available.
    """

    job_dir = Path(job_dir)
    diffs: list[float] = []
    log = job_dir / SCF_LOG_FILENAME
    if log.is_file():
        diffs = [_float(value) for value in _SCF_DIFF_RE.findall(log.read_text(encoding="utf-8", errors="replace"))]
    final_rms = None
    report = job_dir / "report.out"
    if report.is_file():
        found = _RMS_DIFF_RE.findall(report.read_text(encoding="utf-8", errors="replace"))
        if found:
            try:
                final_rms = _float(found[-1])
            except ValueError:
                final_rms = float("nan")
    if not diffs and final_rms is None:
        return None
    final = diffs[-1] if diffs else float(final_rms)  # type: ignore[arg-type]
    minimum = min(diffs) if diffs else final
    growth = final / minimum if minimum > 0 else (1.0 if final == minimum else float("inf"))
    return {"steps": len(diffs), "final_diff": final, "min_diff": minimum, "growth": growth, "final_rms": final_rms}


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


__all__ = [
    "ACCEPT_MAX_SCF_DIFF",
    "ACCEPT_MAX_SCF_GROWTH",
    "OutputParseError",
    "SCF_LOG_FILENAME",
    "parse_report_status",
    "parse_scf_history",
    "parse_site_observables",
    "read_fermi",
    "scf_acceptance",
]
