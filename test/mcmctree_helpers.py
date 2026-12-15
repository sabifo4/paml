#!/usr/bin/env python3
"""Shared helpers for MCMCtree tests.

Every MCMCtree test module imports how to read/patch a control file,
how to run the program, and how to parse its outputs.

Contract used across the whole suite (matches conftest.py):
  * `program_inputs` is a FACTORY fixture: call `program_inputs("mcmctree")` to
    get a fresh temp-dir copy of test/inputs/mcmctree/ (a Path). Every call
    returns a brand-new copy, so tests are isolated and the repo inputs are never modified.
  * `run_mcmctree(run_paml, workdir, ...)` takes that workdir Path and returns
    the tuple (workdir, result), where `result` is the CompletedProcess from the
    `run_paml` fixture.
"""

import re
from pathlib import Path

import pandas as pd

CTL = "mcmctree.ctl"

# Specify seed number and MCMC settings only
# These variables can be overwritten by a control file
# The rest of variables will be specified by control
# files being tested
QUICK_SETTINGS = {
    "seed": "12345",
    "print": "1",
    "burnin": "200",
    "sampfreq": "2",
    "nsample": "100",
    "checkpoint": "0",
}

## [[ CONTROL-FILE HELPERS ]] ##

def ctl_value(ctl_path: Path, variable: str, option: str) -> str:
    """Return the value assigned to a variable in the control file (ignores comments, `*`)."""
    for line in ctl_path.read_text().splitlines():
        # Split line from the first asterisk found
        line = line.split("*", 1)[0]
        if "=" in line:
            # Remove spaces from `var` and `opt`
            # maxsplit=1: safe if a value contains '='
            var, opt = line.split("=", 1)
            if var.strip() == variable:
                return opt.strip()
    return option

def set_ctl_options(ctl_path: Path, options: dict[str, str]) -> None:
    """Overwrite (or append) options in a PAML control file."""
    new_lines, seen = [], set()
    for line in ctl_path.read_text().splitlines():
        var = line.split("=", 1)[0].strip()
        if "=" in line and var in options:
            new_lines.append(f"{var} = {options[var]}")
            seen.add(var)
        else:
            new_lines.append(line)
    for var in options.keys() - seen:
        new_lines.append(f"{var} = {options[var]}")
    ctl_path.write_text("\n".join(new_lines) + "\n")


## [[ RUNNING MCMCtree ]] ##

def run_mcmctree(run_paml, workdir, overrides=None, timeout=300, ctl=CTL):
    """Run MCMCtree on a named control file inside `workdir`.

    `workdir` is a Path (obtained with `program_inputs("mcmctree")`). `ctl`
    selects which control file in that workdir to run (default mcmctree.ctl).
    `overrides` are written into that ctl in place before running (handy for
    trimming the chain, pinning the seed, or redirecting output file names).

    Returns (workdir, result) so callers can unpack both.
    """
    ctl_path = workdir / ctl
    if overrides:
        set_ctl_options(ctl_path, overrides)
    result = run_paml("mcmctree", [ctl], cwd=workdir, timeout=timeout)
    return workdir, result


## [[ PARSING OUTPUTS ]] ##

def load_mcmc(workdir, ctl=CTL) -> pd.DataFrame:
    mcmc_file = workdir / ctl_value(workdir / ctl, "mcmcfile", "mcmc.txt")
    return pd.read_csv(mcmc_file, sep=r"\s+")


def load_mcmc_file(path) -> pd.DataFrame:
    """Read an mcmc.txt directly (when mcmcfile was overridden to a custom name)."""
    return pd.read_csv(path, sep=r"\s+")


def parse_out_deterministic(out_path) -> dict:
    """Build-portable quantities from an MCMCtree out.txt.

    These are single deterministic computations over the data + model (not MCMC
    iterations), so they are identical across compilers/platforms for a given
    source tree.
    """
    text = Path(out_path).read_text()
    out = {}
    if (m := re.search(r"ln Lmax \(unconstrained\)\s*=\s*(-?\d+\.\d+)", text)):
        out["lnLmax"] = float(m.group(1))
    if (m := re.search(r"#\s*constant sites:\s*(\d+)", text)):
        out["constant_sites"] = int(m.group(1))
    if (m := re.search(r"^\s*\d+\s+(\d+)\s+P\s*$", text, re.MULTILINE)):
        out["n_patterns"] = int(m.group(1))
    return out

def parse_mcmc_summary(out_path) -> dict:
    """{param: {'mean': float, 'ci': (lo, hi)}} from out.txt's posterior-summary table.
    Reads mean + 95% equal-tail CI for t_n*, mu, sigma2, lnL."""
    import re
    pat = re.compile(r"^\s*(t_n\d+|mu|sigma2|lnL)\s+(-?\d+\.\d+)\s+\(\s*(-?\d+\.\d+),\s*(-?\d+\.\d+)\)")
    rows = {}
    for line in Path(out_path).read_text().splitlines():
        if (m := pat.match(line)):
            rows[m.group(1)] = {"mean": float(m.group(2)),
                                "ci": (float(m.group(3)), float(m.group(4)))}
    return rows