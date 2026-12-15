"""Regression tests for MCMCtree.

Each test guards a bug that was found and fixed in PAML:
* PAML history: https://github.com/abacus-gene/paml/blob/master/doc/pamlHistory.txt
* Release notes: https://github.com/abacus-gene/paml/releases

If a future change to the code reintroduces the bug, the corresponding
test will fail.

Contract (see mcmctree_helpers / conftest): `program_inputs` is a factory --
call `program_inputs("mcmctree")` for a fresh workdir copy -- and
`run_mcmctree(run_paml, workdir, ...)` returns (workdir, result). Because every
call returns a brand-new copy, tests are isolated and never touch the repo
inputs, so no snapshot/restore is needed.
"""

import os
import re

import numpy as np
import pytest
from mcmctree_helpers import (
    CTL,
    QUICK_SETTINGS,
    ctl_value,
    load_mcmc_file,
    parse_mcmc_summary,
    parse_out_deterministic,
    run_mcmctree,
)

# Tree that does NOT use cross-bracing (#labels), for tests that set duplication = 0.
NOCB_TREE = "data/tree_6sp-nocb.tree"
# Control file in "test/inputs/mcmctree/"" to test issues with tip-calibration dating
TIPDATE_CTL = "mcmctree_test-tip-dating.ctl"

## [[ HELPER TO PARSE THE TREE TOPOLOGY ]] ##

def newick_clades(text: str) -> set:
    """Set of clades (frozensets of tip names) for a Newick/NEXUS tree.

    Ignores branch lengths, node labels, #labels and calibration annotations,
    so two trees compare equal if they have the same rooted tree topology.
    """
    text = re.sub(r"\[[^\]]*\]", "", text)   # [...] comments / FigTree node strings
    text = re.sub(r"'[^']*'", "", text)      # '...' calibrations
    start = text.find("(")
    end = text.find(";", start)
    text = text[start:end if end != -1 else len(text)]

    stack, token, skip, clades = [set()], "", False, []

    def flush():
        nonlocal token
        if token.strip():
            stack[-1].add(token.strip())
        token = ""

    for ch in text:
        if ch in "(),:":
            if ch == ":":
                flush(); skip = True
            elif ch == "(":
                flush(); skip = False; stack.append(set())
            elif ch == ",":
                flush(); skip = False
            else:  # ")"
                flush()
                clade = stack.pop()
                clades.append(frozenset(clade))
                stack[-1] |= clade
                skip = True              # skip this internal node's label
        elif not skip:
            token += ch
    return set(clades)


def _tree_portion(nexus_text: str) -> str:
    """Extract the newick string for the tree file written in a NEXUS file
    (drops '#NEXUS' and other irrelevant blocks)."""
    start = nexus_text.find("(")
    end = nexus_text.find(";", start)
    return nexus_text[start:end if end != -1 else len(nexus_text)]

## [[ minB TOLERANCE ]]                                                                     ##
## Healthy runs must not print the "lnL error" warning                                      ##
## FIXED ISSUE: The tolerance in treesub.c was raised 1e-3 -> 0.1 to stop spurious warnings ##

_BAD_MARKERS = ("lnL error", "wrong in minB")

def test_no_minB_lnL_error_in_output(run_paml, program_inputs):
    """A normal run must not emit the minB 'lnL error' warning."""
    workdir = program_inputs("mcmctree")
    _, result = run_mcmctree(run_paml, workdir, overrides=QUICK_SETTINGS)
    assert result.returncode == 0, result.stderr
    blob = (result.stdout or "") + (result.stderr or "")
    hits = [m for m in _BAD_MARKERS if m in blob]
    assert not hits, f"minB warning(s) resurfaced: {hits}"

## [[ ISSUES WITH "print = -1" ]]                                                  ##
## "print = -1" must map samples onto the same tree topology specified by the user ##
## FIXED ISSUE: a bug caused this to be printed in a different topology            ##

def test_print_minus1_maps_input_topology(run_paml, program_inputs):
    """Re-summarising with print=-1 writes a FigTree tree matching the input tree."""
    workdir = program_inputs("mcmctree")
    ctl = workdir / CTL

    # 1) Normal run to generate trace file "mcmc.txt" (and additional output file "FigTree.tre")
    _, r1 = run_mcmctree(run_paml, workdir, overrides=QUICK_SETTINGS)
    assert r1.returncode == 0, r1.stderr

    input_clades = newick_clades((workdir / ctl_value(ctl, "treefile", "")).read_text())
    assert input_clades, "could not parse the input tree"

    # 2) Summarise existing samples onto the tree using "print = -1"
    _, r2 = run_mcmctree(run_paml, workdir, overrides={**QUICK_SETTINGS, "print": "-1"})
    assert r2.returncode == 0, f"print=-1 run failed\n{r2.stdout}\n{r2.stderr}"

    out_clades = newick_clades((workdir / "FigTree.tre").read_text())
    assert out_clades == input_clades, (
        "print=-1 mapped onto a different topology than the input tree:\n"
        f"  input  = {sorted(sorted(c) for c in input_clades)}\n"
        f"  output = {sorted(sorted(c) for c in out_clades)}"
    )

## [[ ISSUES WITH "duplication = 1" ]]                                      ##
## The driver-node labels must not leak into the output "FigTree.tre" file  ##
## FIXED ISSUE: ID labels such as "#<id>" were printed as labels, now fixed ##

def test_duplication_no_label_leak_and_topology_ok(run_paml, program_inputs):
    """With cross-bracing on, FigTree.tre has the right topology and no '#' labels."""
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, overrides={**QUICK_SETTINGS, "duplication": "1"})
    assert result.returncode == 0, result.stderr

    figtree = (workdir / "FigTree.tre").read_text()
    input_clades = newick_clades((workdir / ctl_value(workdir / CTL, "treefile", "")).read_text())
    assert newick_clades(figtree) == input_clades, "duplication run produced a wrong topology"

    # '#' driver-node IDs must not appear in the newick tree file that is included in the
    # output "FigTree.tre" output file (the "#" in '#NEXUS' is excluded from parsing)
    assert "#" not in _tree_portion(figtree), "a '#' driver-node label leaked into the output tree"

## [[ FAILURE TEST FOR PHYLIP HEADER ]]                        ##
## A bad PHYLIP header must fail cleanly, never with a signal  ##

def test_bad_phylip_header_fails_without_crashing(run_paml, program_inputs):
    """An ntaxa/header mismatch exits non-zero via exit(), not SIGSEGV/SIGABRT."""
    workdir = program_inputs("mcmctree")
    ctl = workdir / CTL
    seqpath = workdir / ctl_value(ctl, "seqfile", "")

    # Bump the taxon count in the PHYLIP header by one (robust to any whitespace),
    # so the header claims one more sequence than the file actually contains.
    text = seqpath.read_text()
    m = re.search(r"^(\s*)(\d+)(\s+)(\d+)(\s*)$", text, re.MULTILINE)
    assert m, "could not locate the PHYLIP header (two integers on a line)"
    ntax = int(m.group(2))
    bad_header = f"{m.group(1)}{ntax + 1}{m.group(3)}{m.group(4)}{m.group(5)}"
    seqpath.write_text(text[:m.start()] + bad_header + text[m.end():])

    _, result = run_mcmctree(run_paml, workdir, overrides=QUICK_SETTINGS, timeout=120)
    assert result.returncode != 0, "a bad PHYLIP header should cause a non-zero exit"
    assert result.returncode >= 0, (
        f"process died from signal {-result.returncode} (segfault/abort) "
        f"instead of exiting cleanly"
    )

## [[ ISSUES WITH TIP-DATING AND "BDparas" ]]                               ##
## The tree prior with 4 parameters (psi) must not conflict with C/M        ##
## ISSUE: When enabling "TipDate" and using the newly implemented C or M as ##
##        a fourth parameter, the run was failing; now fixed                ##

def test_tipdating_bdparas_psi(run_paml, program_inputs):
    """Tip-dating (TipDate=1) with the 4-parameter birth-death (lambda mu rho psi)
    runs cleanly and samples. 20 tip-dated taxa."""
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, ctl="mcmctree_test-tip-dating.ctl",
        overrides={"seed": "12345", "mcmcfile": "mcmc_tip.txt", "outfile": "out_tip.txt",
                   "burnin": "10", "sampfreq": "2", "nsample": "50"},
    )
    assert result.returncode == 0, result.stderr

    df = load_mcmc_file(workdir / "mcmc_tip.txt")
    assert len(df) >= 50, f"expected >= 50 samples, got {len(df)}"
    assert np.isfinite(df["lnL"]).all(), "\"mcmc.txt\" contains non-finite lnL"

@pytest.mark.slow
def test_tipdating_dates_parsed_and_figtree_hpd(run_paml, program_inputs):
    """Tip dates are read from the sequence names (after "^") and
    "FigTree.tre" carries 95% HPD CIs.

    This test guards two 4.10 fixes at once:
      * v4.10.1: tip names encode dates as "<taxon_name>^0.046" so a correct run must
        report a non-zero, non-degenerate date range on stdout.
      * v4.10.8: the "FigTree.tre" output file switched from including 95% CIs 
        to 95% HPD; a dated run must annotate nodes with `[&95%HPD={...}]`.
    """
    workdir = program_inputs("mcmctree")
    workdir, result = run_mcmctree(
        run_paml, workdir, overrides=QUICK_SETTINGS, ctl=TIPDATE_CTL, timeout=600
    )
    assert result.returncode == 0, f"tip-dating run failed:\n{result.stdout[-2000:]}"

    # Check that dates are actually parsed
    assert "TipDate model" in result.stdout, "TipDate model not recognised"
    m = re.search(r"Date range:\s*\(([\d.]+),\s*([\d.]+)\)", result.stdout)
    assert m, f"no 'Date range:' line on stdout:\n{result.stdout[-2000:]}"
    d_hi, d_lo = float(m.group(1)), float(m.group(2))
    assert max(d_hi, d_lo) > 0.0, "tip dates read as zero (v4.10.1 regression)"
    assert d_hi != d_lo, "tip date range is degenerate (dates not parsed per tip)"

    # Check that "FigTree.tre" output file has HPD CIs
    figtree = (workdir / "FigTree.tre").read_text()
    assert "[&95%HPD={" in figtree, "FigTree.tre missing 95% HPD annotations (v4.10.8)"

## [[ TEST REPRODUCIBILITY WITH C, M, AND CHECKPOINTING ]] ##

@pytest.mark.parametrize("flag", ["C", "M"])
@pytest.mark.parametrize("checkpoint", ["0", "1"])
def test_bdparas_construction_is_reproducible(run_paml, program_inputs, flag, checkpoint):
    """Each BDparas construction (C = conditional, M = multiplicative) is
    reproducible at a fixed seed and under both checkpoint settings.

    Reproducibility: same flag + same seed are expected to be byte-identical.

    File "tree_6sp-nocb.tree": 3 calibrated nodes + 2 un-calibrated nodes
    Var "usedata=0": run under the prior is faster and suffices
    """
    base = {**QUICK_SETTINGS, "usedata": "0", "duplication": "0", "treefile": NOCB_TREE,
            "checkpoint": checkpoint, "BDparas": f"1 1 0.1 {flag}"}

    def run():
        wd = program_inputs("mcmctree")
        _, r = run_mcmctree(run_paml, wd, overrides=base)
        assert r.returncode == 0, r.stderr
        return (wd / ctl_value(wd / CTL, "mcmcfile", "mcmc.txt")).read_text()

    assert run() == run(), (
        f"BDparas {flag} is not reproducible at a fixed seed (checkpoint={checkpoint})"
    )


def test_bdparas_rejects_invalid_construction_flag(run_paml, program_inputs):
    """The BDparas construction flag is actually parsed: an unknown flag (not C/M)
    must be rejected cleanly, exiting non-zero without a crash signal.
    """
    base = {**QUICK_SETTINGS, "usedata": "0", "duplication": "0", "treefile": NOCB_TREE,
            "BDparas": "1 1 0.1 X"}
    workdir = program_inputs("mcmctree")
    _, result = run_mcmctree(run_paml, workdir, overrides=base, timeout=120)
    assert result.returncode != 0, "an invalid BDparas flag should cause a non-zero exit"
    assert result.returncode >= 0, (
        f"process died from signal {-result.returncode} instead of exiting cleanly"
    )

## [[ TEST REPRODUCIBILITY WITH FIXED SEED NUMBER ]] ##

def test_known_answer_deterministic_quantities(run_paml, program_inputs):
    """Fixed-seed run saved in "reproduce" directory. 
    
    This test compares only the deterministic and build-portable
    quantities (single likelihood/data computations), which are identical across
    compilers for a given source tree. Same seed + a different build
    diverges, so a value-by-value check would fail.

    Output files are redirected so the run never overwrites the copied
    "reproduce/out.txt" and "reproduce/mcmc.txt" references in the workdir.
    """
    workdir = program_inputs("mcmctree")
    ref = parse_out_deterministic(workdir / "reproduce" / "out.txt")
    assert {"lnLmax", "constant_sites", "n_patterns"} <= ref.keys(), \
        f"reference \"reproduce/out.txt\" missing expected fields: {ref}"

    workdir, result = run_mcmctree(
        run_paml, workdir, ctl="mcmctree_test-reproduce.ctl", timeout=600,
        overrides={"mcmcfile": "mcmc_repro.txt", "outfile": "out_repro.txt"},
    )
    assert result.returncode == 0, result.stderr
    got = parse_out_deterministic(workdir / "out_repro.txt")

    assert got["lnLmax"] == pytest.approx(ref["lnLmax"], abs=1e-3)  # -12844.746156
    assert got["constant_sites"] == ref["constant_sites"]           # 2701
    assert got["n_patterns"] == ref["n_patterns"]                   # 469

    ref_post = parse_mcmc_summary(workdir / "reproduce" / "out.txt")
    got_post = parse_mcmc_summary(workdir / "out_repro.txt")
    node_ages = [p for p in ref_post if p.startswith("t_n")]
    assert node_ages, "no node-age rows parsed from reference out.txt"

    # Tier 1 to check node ages (always): each node-age posterior mean lands within the reference 95% CI
    for p in node_ages:
        lo, hi = ref_post[p]["ci"]
        mean = got_post[p]["mean"]
        assert lo <= mean <= hi, f"{p} posterior mean {mean:.4f} outside reference CI ({lo}, {hi})"

    # Tier 2 to check node ages (strict, only on the build that produced the committed reference)
    if os.environ.get("PAML_STRICT_KNOWN_ANSWER") == "1":
        for p in node_ages + ["mu"]:
            assert got_post[p]["mean"] == pytest.approx(ref_post[p]["mean"], abs=2e-3), p

