"""Tests for MCMCtree (smoke-test layer).

Contract (see mcmctree_helpers / conftest): `program_inputs` is a factory --
call `program_inputs("mcmctree")` for a fresh workdir copy -- and
`run_mcmctree(run_paml, workdir, ...)` returns (workdir, result).
"""

import numpy as np
import pytest
from mcmctree_helpers import (
    CTL,
    QUICK_SETTINGS,
    ctl_value,
    load_mcmc,
    run_mcmctree,
)

## [[ FIXTURES ]] ##

# Run the program once (quick + deterministic), share the output across the
# smoke tests in this module.
@pytest.fixture(scope="module")
def mcmctree_run(run_paml, program_inputs):
    workdir = program_inputs("mcmctree")
    return run_mcmctree(run_paml, workdir, overrides=QUICK_SETTINGS)

# Parse the "mcmc.txt" file with MCMC samples only once.
@pytest.fixture(scope="module")
def mcmc_samples(mcmctree_run):
    """DataFrame of MCMC samples from the default run."""
    workdir, result = mcmctree_run
    assert result.returncode == 0, result.stderr
    return load_mcmc(workdir)

## [[ TESTS: SMOKE-TEST LAYER ]] ##

def test_mcmctree_exits_cleanly(mcmctree_run):
    """MCMCtree finishes with exit code 0."""
    _, result = mcmctree_run
    assert result.returncode == 0, f"stdout:\n{result.stdout}\n\nstderr:\n{result.stderr}"


def test_mcmctree_writes_output_files(mcmctree_run):
    """The output file, MCMC log file, and FigTree file are created and not empty."""
    workdir, result = mcmctree_run
    assert result.returncode == 0, result.stderr

    ctl = workdir / CTL
    expected = [
        ctl_value(ctl, "outfile", "out.txt"),
        ctl_value(ctl, "mcmcfile", "mcmc.txt"),
        "FigTree.tre",
    ]
    for name in expected:
        path = workdir / name
        assert path.exists(), f"{name} was not created"
        assert path.stat().st_size > 0, f"{name} is empty"


def test_mcmc_samples_are_valid(mcmc_samples):
    """The MCMC samples are numeric, finite and node ages are positive."""
    df = mcmc_samples

    # The sampler writes one extra line at iteration 0, so the number of rows
    # should be at least "nsample". Fewer rows means the chain aborted or was
    # somehow truncated.
    nsample = int(QUICK_SETTINGS["nsample"])
    assert len(df) >= nsample, f"expected >= {nsample} samples, got {len(df)}"
    # read_csv would insert NaN for any missing cell; isfinite catches that.
    assert np.isfinite(df.to_numpy()).all(), "MCMC samples contain NaN or inf"

    # Node-age columns are named t_n<number>; ages must be positive.
    ages = df.filter(regex=r"^t_")
    assert not ages.empty, f"no node-age (t_*) columns: {list(df.columns)}"
    assert (ages > 0).all().all(), "found non-positive node ages"


def test_mcmctree_is_reproducible(run_paml, program_inputs):
    """Two runs with the same (pinned) seed give identical MCMC samples.

    The base ctl ships seed=-1, so QUICK_SETTINGS pins seed=12345 for both runs;
    each run gets its own fresh workdir copy.
    """
    wd1 = program_inputs("mcmctree")
    wd2 = program_inputs("mcmctree")
    _, res1 = run_mcmctree(run_paml, wd1, overrides=QUICK_SETTINGS)
    _, res2 = run_mcmctree(run_paml, wd2, overrides=QUICK_SETTINGS)
    assert res1.returncode == 0, res1.stderr
    assert res2.returncode == 0, res2.stderr

    name = ctl_value(wd1 / CTL, "mcmcfile", "mcmc.txt")
    assert (wd1 / name).read_text() == (wd2 / name).read_text()
