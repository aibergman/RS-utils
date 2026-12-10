#!/usr/bin/env python3
"""Check that every long CLI option defined in rsutil/ is documented.

Collects long option strings from ``add_argument(...)`` calls (via ``ast``)
in ``rsutil/**/*.py`` and compares them with the ``--flag`` tokens found in
``docs/cli_section.rst``.  Exits 1 if a code flag is neither documented nor
listed in ALLOWLIST.  Stdlib only.
"""
from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CODE_DIR = ROOT / "rsutil"
DOC_FILE = ROOT / "docs" / "cli_section.rst"

# Code flags intentionally not documented: flag -> one-line reason.
ALLOWLIST: dict[str, str] = {
    "--request": "internal: Fortran kernel worker protocol (rsutil/worker.py)",
    "--workdir": "internal: Fortran kernel worker protocol (rsutil/worker.py)",
    "--dos-mesh": "standalone analysis script, not wired to the rsutil command",
    "--nk-line": "standalone analysis script, not wired to the rsutil command",
    "--skip-dos": "standalone analysis script, not wired to the rsutil command",
    "--skip-projections": "standalone analysis script, not wired to the rsutil command",
    "--no-plot": "standalone analysis script, not wired to the rsutil command",
    "--dump-hamiltonian": "standalone analysis script, not wired to the rsutil command",
}

# Flags of other tools (pip, etc.) that may appear in the docs.
IGNORE = {"--help", "--pre", "--upgrade", "--wheel", "--build", "--no-deps",
          "--user", "--editable", "--version", "--verbose", "--quiet"}

FLAG_RE = re.compile(r"(?<![\w-])--[A-Za-z0-9][\w-]*")


def code_flags() -> dict[str, list[str]]:
    flags: dict[str, list[str]] = {}
    for path in sorted(CODE_DIR.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not (isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "add_argument"):
                continue
            for arg in node.args:
                if (isinstance(arg, ast.Constant) and isinstance(arg.value, str)
                        and arg.value.startswith("--")):
                    where = f"{path.relative_to(ROOT)}:{node.lineno}"
                    flags.setdefault(arg.value, []).append(where)
    return flags


def doc_flags() -> set[str]:
    text = DOC_FILE.read_text(encoding="utf-8")
    return set(FLAG_RE.findall(text))


def main() -> int:
    code = code_flags()
    docs = doc_flags()

    missing = {f: w for f, w in code.items()
               if f not in docs and f not in ALLOWLIST and f not in IGNORE}
    extra = sorted(f for f in docs if f not in code and f not in IGNORE)

    print(f"{len(code)} code flags, {len(docs)} flags mentioned in "
          f"{DOC_FILE.relative_to(ROOT)}")
    if extra:
        print("\nInfo: documented but not defined in rsutil/ "
              "(check for typos or removed flags):")
        for f in extra:
            print(f"  {f}")
    if missing:
        print(f"\nERROR: {len(missing)} flag(s) defined in code but missing "
              f"from {DOC_FILE.relative_to(ROOT)}:")
        for f in sorted(missing):
            print(f"  {f}   ({', '.join(missing[f])})")
        print("\nDocument them, or add to ALLOWLIST in this script with a reason.")
        return 1
    print("OK: all code flags are documented.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
