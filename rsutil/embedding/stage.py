"""Job states, execution evidence and Slurm arrays for embedded-run stages.

A stage is a directory with a JSON manifest that lists jobs; each job is a run
directory.  Status is derived from files only (never from a scheduler):

* execution: ``rsutil_execution.json`` written by the rendered Slurm wrapper
  (schema ``rsutil-execution-v1``), whose identity must name this stage and job;
* completion: the ``rslmto finished: status=ok`` line of ``report.out``;
* convergence: ``converged=T|F`` and the SCF residual history
  (:func:`rsutil.embedding.scf.parse_scf_history`);
* outputs: checked by the caller (``check_outputs``).

States: ``missing``, ``running``, ``failed``, ``invalid``, ``not_converged``,
``converged``.  A ``not_converged`` run is only ever *usable* when the caller
explicitly accepts it and its residual passes
:func:`~rsutil.embedding.scf.scf_acceptance`.
"""

from __future__ import annotations

import json
import shlex
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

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
    _atomic_write,
    _command_tokens,
    _executable_tokens,
    _job_name,
    _preamble_lines,
    _safe_directive,
)
from .scf import OutputParseError, parse_report_status, parse_scf_history, scf_acceptance

EXECUTION_FILENAME = "rsutil_execution.json"
RUN_LIST_FILENAME = "run_list.tsv"
SCRIPT_FILENAME = "submit_array.sbatch"

STATE_CONVERGED = "converged"
STATE_MISSING = "missing"
STATE_RUNNING = "running"
STATE_FAILED = "failed"
STATE_NOT_CONVERGED = "not_converged"
STATE_INVALID = "invalid"
STATES = (STATE_CONVERGED, STATE_MISSING, STATE_RUNNING, STATE_FAILED, STATE_NOT_CONVERGED, STATE_INVALID)


class StageError(RuntimeError):
    """Raised when a stage cannot be prepared, advanced or rendered safely."""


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


def is_usable(status: JobStatus, accept_not_converged: bool = False) -> bool:
    """``converged``, or (with ``accept_not_converged``) ``not_converged`` with an
    acceptable SCF residual history."""

    if status.state == STATE_CONVERGED:
        return True
    return bool(
        accept_not_converged
        and status.state == STATE_NOT_CONVERGED
        and status.details.get("scf", {}).get("acceptable", False)
    )


def read_execution(job_dir: Path, *, stage_id: str, job_id: str) -> tuple[str, Mapping[str, Any] | None, str | None]:
    """Execution axis from ``rsutil_execution.json``."""

    path = job_dir / EXECUTION_FILENAME
    if not path.is_file():
        return EXECUTION_NOT_RUN, None, None
    try:
        evidence = json.loads(path.read_text(encoding="utf-8"))
        if evidence.get("schema_version") != EXECUTION_SCHEMA_VERSION:
            raise ValueError(f"unsupported execution schema {evidence.get('schema_version')!r}")
        identity = evidence.get("identity") or {}
        evidence_stage = identity.get("stage_id", identity.get("slc_stage_id"))
        if evidence_stage != stage_id or identity.get("job_id") != job_id:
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


def classify_run(
    job_dir: Path,
    *,
    stage_id: str,
    job_id: str,
    phase: str,
    path: str,
    needs_scf: bool,
    output_file: str,
    check_outputs: Callable[[Path], tuple[list[str], dict[str, Any]]],
    materialized: bool = True,
) -> JobStatus:
    """Classify one run directory from files only.

    ``output_file`` is the file whose presence means the run produced outputs;
    ``check_outputs(job_dir)`` returns ``(problems, details)``.
    """

    base = {"job_id": job_id, "phase": phase, "path": path}
    if not materialized or not job_dir.is_dir():
        return JobStatus(state=STATE_MISSING, messages=("job not materialized",), **base)
    execution, evidence, problem = read_execution(job_dir, stage_id=stage_id, job_id=job_id)
    report = parse_report_status(job_dir / "report.out")
    messages: list[str] = [problem] if problem else []
    outputs_present = (job_dir / output_file).is_file()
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
        problems, extra = check_outputs(job_dir)
        details.update(extra)
    except (OutputParseError, OSError, ValueError) as exc:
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
    state = STATE_NOT_CONVERGED if scientific == SCIENTIFIC_NOT_CONVERGED else STATE_CONVERGED
    return JobStatus(state=state, execution_status=execution, output_status=output_status, scientific_status=scientific, messages=tuple(messages), details=details, **base)


def summarize_status(statuses: Sequence[JobStatus]) -> dict[str, dict[str, int]]:
    """Counts per phase and state."""

    summary: dict[str, dict[str, int]] = {}
    for item in statuses:
        counts = summary.setdefault(item.phase, {state: 0 for state in STATES})
        counts[item.state] = counts.get(item.state, 0) + 1
    return summary


# --------------------------------------------------------------------------- slurm
@dataclass(frozen=True)
class SlurmRender:
    phase: str
    run_list_path: Path
    script_path: Path
    array_size: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "phase": self.phase,
            "run_list_path": str(self.run_list_path),
            "script_path": str(self.script_path),
            "array_size": self.array_size,
        }


_WRAPPER = r'''python - "$COMMAND_JSON" <<'PY'
import json
import os
import socket
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

execution_path = Path(os.environ["RSUTIL_EXECUTION_PATH"])
command = json.loads(sys.argv[1])
identity = {
    "stage_kind": os.environ.get("RSUTIL_STAGE_KIND"),
    "stage_id": os.environ.get("RSUTIL_STAGE_ID"),
    "job_id": os.environ.get("RSUTIL_JOB_ID"),
    "phase": os.environ.get("RSUTIL_PHASE"),
    "array_index": os.environ.get("RSUTIL_ARRAY_INDEX"),
}
slurm = {key: value for key, value in {
    "job_id": os.environ.get("SLURM_JOB_ID"),
    "array_job_id": os.environ.get("SLURM_ARRAY_JOB_ID"),
    "array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
}.items() if value is not None}
def atomic_record(payload):
    fd, name = tempfile.mkstemp(prefix="." + execution_path.name + ".", dir=str(execution_path.parent), text=True)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(payload, stream, indent=2, sort_keys=True)
            stream.write("\n")
        os.replace(name, execution_path)
    finally:
        if os.path.exists(name):
            os.unlink(name)
base = {
    "schema_version": "%(schema)s",
    "identity": identity,
    "slurm": slurm,
    "command": command,
    "cwd": os.getcwd(),
    "hostname": socket.gethostname(),
    "started_at": datetime.now(timezone.utc).isoformat(),
}
atomic_record({**base, "status": "running", "finished_at": None, "return_code": None, "signal": None})
try:
    with open("%(log)s", "w", encoding="utf-8") as log:
        return_code = subprocess.run(command, cwd=os.getcwd(), stdout=log, stderr=subprocess.STDOUT, check=False).returncode
    error = None
except OSError as exc:
    return_code = 127
    error = {"type": exc.__class__.__name__, "message": str(exc)}
signal = -return_code if return_code < 0 else None
payload = {**base, "status": "success" if return_code == 0 else "failure",
           "finished_at": datetime.now(timezone.utc).isoformat(), "return_code": return_code, "signal": signal}
if error is not None:
    payload["error"] = error
atomic_record(payload)
raise SystemExit(return_code)
PY
'''


def render_array(
    root: Path,
    *,
    stage_kind: str,
    stage_id: str,
    phase: str,
    jobs: Sequence[Mapping[str, Any]],
    executable: str | Path | Sequence[str],
    launcher: str | Sequence[str] | None = None,
    arguments: Sequence[str] = ("input.nml",),
    job_name: str | None = None,
    partition: str | None = None,
    account: str | None = None,
    time_limit: str | None = None,
    resources: Mapping[str, Any] | None = None,
    environment_preamble: str | Sequence[str] | None = None,
) -> SlurmRender:
    """Write ``slurm/<phase>/run_list.tsv`` and an array script for ``jobs``
    (each with ``job_id`` and stage-relative ``path``).  The wrapper captures
    stdout in ``rslmto.log`` and writes the execution evidence."""

    from .scf import SCF_LOG_FILENAME

    if not jobs:
        raise StageError(f"no {phase} jobs to render")
    destination = root / "slurm" / phase
    run_list = destination / RUN_LIST_FILENAME
    script = destination / SCRIPT_FILENAME
    rows = ["array_index\tjob_id\tphase\tpath"]
    for index, job in enumerate(jobs):
        fields = [str(index), str(job["job_id"]), phase, str(job["path"])]
        if any(any(char in value for char in "\t\r\n") for value in fields):
            raise StageError("run-list fields cannot contain tabs or newlines")
        rows.append("\t".join(fields))
    _atomic_write(run_list, "\n".join(rows) + "\n")
    command = _command_tokens(launcher, required=False, name="launcher") + _executable_tokens(executable) + [str(item) for item in arguments]
    default_name = f"{stage_kind}-{phase}-{stage_id[:8]}"
    directives = [
        f"#SBATCH --job-name={_job_name(job_name or default_name)}",
        f"#SBATCH --array=0-{len(jobs) - 1}",
    ]
    for option, value in (("partition", partition), ("account", account), ("time", time_limit)):
        if value is not None:
            directives.append(f"#SBATCH --{option}={_safe_directive(value, option)}")
    for key, value in (resources or {}).items():
        directives.append(f"#SBATCH --{str(key).replace('_', '-')}={_safe_directive(value, str(key))}")
    lines = ["#!/usr/bin/env bash", *directives, "set -euo pipefail", ""]
    preamble = _preamble_lines(environment_preamble)
    if preamble:
        lines.extend(["# User-supplied environment preamble", *preamble, ""])
    lines.extend(
        [
            f"STAGE_ROOT={shlex.quote(root.as_posix())}",
            f"RUN_LIST={shlex.quote(run_list.as_posix())}",
            'TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"',
            'IFS=$\'\\t\' read -r ARRAY_INDEX JOB_ID PHASE JOB_PATH < <(sed -n "$((TASK_ID + 2))p" "$RUN_LIST")',
            'if [[ -z "${JOB_PATH:-}" || "$ARRAY_INDEX" != "$TASK_ID" ]]; then echo "task $TASK_ID not in run list" >&2; exit 2; fi',
            'RUN_DIR="$STAGE_ROOT/$JOB_PATH"',
            'if [[ ! -d "$RUN_DIR" ]]; then echo "job directory missing: $RUN_DIR" >&2; exit 3; fi',
            "export RSUTIL_STAGE_KIND=" + shlex.quote(stage_kind),
            "export RSUTIL_STAGE_ID=" + shlex.quote(stage_id),
            'export RSUTIL_JOB_ID="$JOB_ID"',
            'export RSUTIL_PHASE="$PHASE"',
            'export RSUTIL_ARRAY_INDEX="$ARRAY_INDEX"',
            'export RSUTIL_EXECUTION_PATH="$RUN_DIR/' + EXECUTION_FILENAME + '"',
            'cd -- "$RUN_DIR"',
            f"COMMAND_JSON={shlex.quote(json.dumps(command, separators=(',', ':')))}",
            _WRAPPER % {"schema": EXECUTION_SCHEMA_VERSION, "log": SCF_LOG_FILENAME},
        ]
    )
    _atomic_write(script, "\n".join(lines))
    script.chmod(script.stat().st_mode | 0o111)
    return SlurmRender(phase, run_list, script, len(jobs))


__all__ = [
    "EXECUTION_FILENAME",
    "JobStatus",
    "STATES",
    "STATE_CONVERGED",
    "STATE_FAILED",
    "STATE_INVALID",
    "STATE_MISSING",
    "STATE_NOT_CONVERGED",
    "STATE_RUNNING",
    "SlurmRender",
    "StageError",
    "classify_run",
    "is_usable",
    "read_execution",
    "render_array",
    "summarize_status",
]
