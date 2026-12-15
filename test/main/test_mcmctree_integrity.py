"""Integrity tests for MCMCtree.

Feature-coverage checks: each test exercises a code path (not a specific
historical bug) and asserts the run is clean and the samples are well formed.
Bug-specific guards live in test_mcmctree_regression.py.

Goes in test/main/ next to test_mcmctree.py; imports shared helpers from
mcmctree_helpers (in test/, on the pythonpath).

Contract (see mcmctree_helpers / conftest): `program_inputs` is a factory --
call `program_inputs("mcmctree")` for a fresh workdir copy -- and
`run_mcmctree(run_paml, workdir, ...)` returns (workdir, result).
"""

import re

import numpy as np
import pytest
from mcmctree_helpers import QUICK_SETTINGS, load_mcmc, load_mcmc_file, run_mcmctree

# Control file in test/inputs/mcmctree/ to test issues with ndata
NDATA_CTL = "mcmctree_test-ndata.ctl"

## [[ AMINO-ACID DATA + APPROXIMATE LIKELIHOOD CALCULATION (in.BV) ]] ##

def test_amino_acid_with_inBV(run_paml, program_inputs):
    """Settings where "seqtype=2" + "usedata=2" enable approximate
    likelihood calculation for AA data with in.BV).

    Tests that AA data can be read properly and that the bl,
    g, and H extracted from the "in.BV" file are read and used.
    Check that 7 tips -> 6 internal node ages (t_n8..t_n13).
    """
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, ctl="mcmctree_test-inBV-AA.ctl",
        overrides={"seed": "12345", "mcmcfile": "mcmc_aa.txt", "outfile": "out_aa.txt",
                   "burnin": "20", "sampfreq": "2", "nsample": "50"},
    )
    assert result.returncode == 0, result.stderr

    df = load_mcmc_file(workdir / "mcmc_aa.txt")
    assert len(df) >= 50, f"expected >= 50 samples, got {len(df)}"
    assert np.isfinite(df["lnL"]).all(), "\"mcmc.txt\" contains non-finite lnL"
    assert sum(c.startswith("t_n") for c in df.columns) == 6, \
        f"expected 6 node-age columns, got {[c for c in df.columns if c.startswith('t_n')]}"

## [[ DATASETS WITH MORE THAN ONE ALIGNMENT BLOCK (e.g., "ndata = 3") ]] ##

def test_multilocus_ndata3(run_paml, program_inputs):
    """ndata=3: all three partitions are read and analysed."""
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, ctl="mcmctree_test-ndata.ctl",
        overrides={"seed": "12345", "mcmcfile": "mcmc_nd.txt", "outfile": "out_nd.txt",
                   "burnin": "20", "sampfreq": "2", "nsample": "50"},
    )
    assert result.returncode == 0, result.stderr

    out_text = (workdir / "out_nd.txt").read_text()
    loci = re.findall(r"\*\*\*\s*Locus\s+\d+\s*\*\*\*", out_text)
    assert len(loci) == 3, f"expected 3 loci announced in \"out.txt\", found {len(loci)}"

    df = load_mcmc_file(workdir / "mcmc_nd.txt")
    assert len(df) >= 50, f"expected >= 50 samples, got {len(df)}"
    assert np.isfinite(df["lnL"]).all(), "\"mcmc.txt\" contains non-finite lnL"
    assert sum(c.startswith("t_n") for c in df.columns) == 6, \
        f"expected 6 node-age columns, got {[c for c in df.columns if c.startswith('t_n')]}"

@pytest.mark.slow
def test_multilocus_ndata_per_locus_rates(run_paml, program_inputs):
    """A multi-partition run reads every locus and estimates one rate per locus.

    There have been bugs reported when "ndata > 1"
    (e.g. 4.10.1 reworked how "ndata" reads its tree blocks). With "ndata = 3"
    and "clock = 2", each locus must be read and "mcmc.txt" must contain one
    `mu<i>` column per locus.
    """
    ndata = 3  # setting matches "mcmctree_test-ndata.ctl"
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, overrides=QUICK_SETTINGS, ctl=NDATA_CTL, timeout=600
    )
    assert result.returncode == 0, f"ndata run failed:\n{result.stdout[-2000:]}"

    # Check that every locus is read (i.e., do not re-read the first locus N times
    # as previous bugs reported
    loci_seen = len(re.findall(r"\*\*\* Locus \d+ \*\*\*", result.stdout))
    assert loci_seen == ndata, f"expected {ndata} loci read, saw {loci_seen}"

    # There must be one rate column per locus in the posterior sample
    df = load_mcmc(workdir, NDATA_CTL)
    for i in range(1, ndata + 1):
        assert f"mu{i}" in df.columns, f"missing per-locus rate column mu{i}: {list(df.columns)}"
    # The rate values should not be the same in different partitions
    assert df["mu1"].to_list() != df["mu2"].to_list(), "mu1 and mu2 are identical (per-locus rates not separated)"