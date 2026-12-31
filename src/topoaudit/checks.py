"""Early, readable errors for missing programs and input files."""
from __future__ import annotations

import os
import shutil


def require_tools(*names: str) -> None:
    """Exit with one clear message if any external program is not on PATH."""
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        raise SystemExit("topoaudit: required program(s) not found: " + ", ".join(missing)
                         + ". Create the environment with 'conda env create -f "
                           "environment.yml' and activate it.")


def require_files(*paths: str) -> None:
    """Exit with one clear message if any input file does not exist."""
    missing = [str(p) for p in paths if not os.path.exists(p)]
    if missing:
        raise SystemExit("topoaudit: input file(s) not found: " + ", ".join(missing)
                         + ". See README.md for the step that creates each file.")
