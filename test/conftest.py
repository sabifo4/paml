#!/usr/bin/env python3
"""Shared fixtures for PAML tests"""

import shutil
import subprocess
from pathlib import Path

import pytest

# Import global paths and function required 
# for binary type from `paml_settings.py`
from paml_settings import TEST_DIR, binary_for


# This factory fixture is destroyed at the end of the session
@pytest.fixture(scope="session")
def run_paml():
    """Return a function that runs a PAML program and returns the result."""

    def _run(program: str, args: list[str], cwd: Path, timeout: int = 300) -> subprocess.CompletedProcess:
        # Get path to PAML program; skip (not fail) if it has not been built
        exe = binary_for(program)
        if not exe.exists():
            pytest.skip(f"{exe} not found -- build PAML first")
        # Launch PAML program using `subprocess.run()`
        return subprocess.run(
            [str(exe), *args],         # List with the command and arguments; `args` must be a list too
            check=False,               # Non-zero exit codes are checked in the tests, not raised here
            cwd=str(cwd),              # Run in the directory passed to the function
            capture_output=True,       # Save stdout and stderr as `result.stdout` and `result.stderr`
            text=True,                 # Get readable output
            stdin=subprocess.DEVNULL,  # Never hang waiting for keyboard input
            timeout=timeout,           # Fail instead of running forever
        )

    return _run

# Run MCMCtree once, the tests share the output
@pytest.fixture(scope="module")
def program_inputs(tmp_path_factory):
    """Return a function that copies `test/inputs/<program>/` into a fresh temp dir.

    PAML programs write their output files into the working directory, so each
    run gets its own clean copy of the inputs and the repo is never modified.
    """

    def _copy(program: str) -> Path:
        src = TEST_DIR / program
        if not src.is_dir():
            pytest.skip(f"No input folder found at {src}")
        workdir = tmp_path_factory.mktemp(program)
        shutil.copytree(src, workdir, dirs_exist_ok=True)
        return workdir

    return _copy
