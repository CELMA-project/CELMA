# tests

[Root](../README.md)

## Run a single analytic input

After the [CMake build](../README.md#build-and-test), run these commands from
the repository root in the CI image. The first runs all unit tests, the second
selects one z derivative and the third selects the boundary cases.

```bash
python3 -m unittest discover -s tests/unit -t . -v
python3 -m unittest discover -s tests/unit -t . -v -k 4_DDZCylinder
python3 -m unittest discover -s tests/unit -t . -v -k boundaries
```

[test_mes.py](unit/test_mes.py) gives each `MES/` input its own test.
Use `-k` with any part of the input directory path, replacing punctuation
and slashes with underscores. Each test runs the compiled case once at the
coarsest resolution in [mes.py](regression/mes.py). It compares the largest
absolute error against the analytic solution with the stored error at that
resolution, using the regression tolerances. Boundary cases include guard
cells. The full suite also checks the input list against the reference.

For convergence and derivative mutation checks, run the full `mes.py` as CI
does.

## Direct operator and boundary checks

CI also discovers [test_operators.py](unit/test_operators.py). Run it alone:

```bash
python3 -m unittest tests.unit.test_operators -v
```

It runs [operatorTests](unit/operators.cxx) on a small grid with the cylinder
geometry from the y-extrapolation case. No stored error is needed. The test
checks the axis reflection, cubic extrapolation at the outer radius and both
y ends, and parallel momentum at the sheath. It compares `DDY`, `Grad_perp`,
`div_f_GradPerp_g`, `vortDAdv` and `kinEnAdvN` with analytic values at every
interior point. The bracket checks use the centered difference of each sine
mode, distinct from the FFT derivative used in the gradient.

## Continuous integration

Tests the continuous integration runs after the
[CMake build](../README.md#build-and-test), from
[test.yml](../.github/workflows/test.yml).
Operators and boundary conditions are checked by the cases in
[../MES](../MES/README.md), which the second regression test below also
runs.

* [radialLowPass](radialLowPass/conclusion.txt) - Checks that the radial low
  pass filter works as expected: up to round-off error it does.
  CI runs `./radialLowPass -d data` in this directory.
  `driverTest.py` and `postProcess/checkModes.py` are the older driver and the
  mode check; the driver needs `bout_runners`, which CI does not install.
* [regression](regression) - Scripts, run from the repository root:
  * `regression.py` runs both models on a small mesh and compares the time
      derivatives and the evolved fields with `reference.json.gz`.
  * `mes.py` runs every `BOUT.inp` under `MES/` at three small resolutions,
      compares the largest absolute error with `mes-reference.json` and the
      observed order of convergence with the order of the scheme. A case that
      falls short is listed with its cause in `known-orders.json`; a case
      below its order with no entry, or an entry for a case that reaches its
      order, fails the run.
  * `fingerprint.py` runs both models for exactly one right-hand-side evaluation
    (`nout=0`: one evaluation, no solver step, asserted in every run) from z-,
    x- and y-dependent initial fields and compares the time derivative of
    every evolved field and every saved term, plus a few operator cases of
    `MES/`, with `fingerprint-reference.json` at relative tolerance 1e-9; it
    names the term that moved. It reruns with a changed z derivative, x
    derivative, upwind scheme and boundary condition and requires each to fail
    by a wide margin, and runs the unchanged case twice and requires every
    value bit for bit the same. CI runs it in the image, which also records
    the reference (`recorded-fingerprint.json`).
  * `reference_diff.py BASE` compares every reference above at the commit
      `BASE` with the working tree and prints the old value, the new value and
      the relative change of each changed, added or removed entry, or `No
      reference changed`. `reference.json.gz` is compressed, so the diff of a
      pull request does not show its numbers; this table does. CI runs it in
      the Test job against the base of the pull request (or the previous
      commit of a push) and writes it to the job summary. It is information,
      not a check: it exits 0 with or without changes, and non-zero only when
      it cannot compare (a base that is not a commit, a file it cannot read).
      `test_reference_diff.py` tests it; the `Lint` workflow runs it.

  The references depend on the `BOUT++` version and the compiler, so CI
  records them inside its image.
  `regression.py`, `mes.py` and `fingerprint.py` write the numbers of the run
  to `recorded-*.json` in the current directory.
  A rerecorded reference needs a maintainer's consent, see
  [AGENTS.md](../AGENTS.md#numerics-need-a-maintainers-consent).
