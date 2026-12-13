"""Embedded-cluster runs of RS-LMTO-ASA (``calctype = 'I'``) in bulk and surface hosts.

Shared by :mod:`rsutil.impurity` and :mod:`rsutil.slc`:

* :mod:`.host` reads a converged host (bulk ``B``, surface ``S``; layered ``L``
  hosts are read but cannot be embedded in yet);
* :mod:`.deck` writes ``input.nml`` and type files that inherit every solver
  setting from the host;
* :mod:`.zone` chooses (and expands) the self-consistent zone;
* :mod:`.scf` parses completion, convergence and per-site observables;
* :mod:`.stage` classifies runs from files and renders Slurm arrays.
"""

from .deck import EmbeddedSite, embedded_input, make_label, type_files
from .host import EMBED_PREPROCESSING, HOST_KINDS, EmbeddingHost, HostError, HostSite, read_embedding_host
from .namelist import NamelistError, RawValue, patch_type_file, render_group, render_input
from .scf import (
    ACCEPT_MAX_SCF_DIFF,
    ACCEPT_MAX_SCF_GROWTH,
    OutputParseError,
    parse_report_status,
    parse_scf_history,
    parse_site_observables,
    read_fermi,
    scf_acceptance,
)
from .stage import JobStatus, StageError, classify_run, is_usable, render_array, summarize_status
from .zone import ZoneError, ZonePolicy, ZoneSite, neighbour_shells, select_zone, zone_converged

__all__ = [
    "ACCEPT_MAX_SCF_DIFF",
    "ACCEPT_MAX_SCF_GROWTH",
    "EMBED_PREPROCESSING",
    "EmbeddedSite",
    "EmbeddingHost",
    "HOST_KINDS",
    "HostError",
    "HostSite",
    "JobStatus",
    "NamelistError",
    "OutputParseError",
    "RawValue",
    "StageError",
    "ZoneError",
    "ZonePolicy",
    "ZoneSite",
    "classify_run",
    "embedded_input",
    "is_usable",
    "make_label",
    "neighbour_shells",
    "parse_report_status",
    "parse_scf_history",
    "parse_site_observables",
    "patch_type_file",
    "read_embedding_host",
    "read_fermi",
    "render_array",
    "render_group",
    "render_input",
    "scf_acceptance",
    "select_zone",
    "summarize_status",
    "type_files",
    "zone_converged",
]
