# tests

[Root](../README.md)

## Run a single analytic input

After the [CMake build](../README.md#build-and-test), run these commands from
the repository root in the CI image. The first runs all inputs, the second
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

These tests cover the existing [MES cases](../MES/README.md), not every
method in `OwnOperators` and `OwnBCs`. For example, the cases use
`innerRhoCylinder` to prepare fields, but do not test it in isolation.
For convergence and derivative mutation checks, run the full `mes.py` as CI
does.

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
* [regression](regression) - Two scripts, run from the repository root:
  * `regression.py` runs both models on a small mesh and compares the time
      derivatives and the evolved fields with `reference.json.gz`.
  * `mes.py` runs every `BOUT.inp` under `MES/` at three small resolutions,
      compares the largest absolute error with `mes-reference.json` and the
      observed order of convergence with the order of the scheme. A case that
      falls short is listed with its cause in `known-orders.json`; a case
      below its order with no entry, or an entry for a case that reaches its
      order, fails the run.

  The references depend on the `BOUT++` version and the compiler, so CI
  records them inside its image.
  Each script writes the numbers of the run to `recorded-*.json` in the
  current directory.
* [numerics](numerics) - Guards against an unintended change of the numerics:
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
  * `guard.py BASE HEAD` compares two commits and lists every semantic change in
    the guarded content: C++ (any folder, any C++ extension) as token streams
    after joining continued lines, with raw string literals as one token
    (formatting and comments ignored; `#include` lines may be reordered only
    among lines directly after one another; a header guard is a normal
    change), every `BOUT.inp` as a map of options (comments, spacing, order
    and number spelling ignored; continued lines read both ways; duplicate
    keys and lines without `=` all count), every `pyproject.toml` without its
    `tool.ruff` and `tool.mypy` tables and every `setup.cfg` without its
    `mypy` sections (parsed; a file that does not parse is compared byte for
    byte), the Python under `tests/regression/` and `tests/numerics/` and every
    `conftest.py` as parsed code (comments, formatting, number spelling,
    and nothing else but a closed list: annotations of functions that only
    name types, the annotation of a local with a value, the type of a bare
    local annotation, a plain `typing` import of a name from a fixed list that
    only removed annotations use, and, in a file that never reads `__doc__` or
    `getdoc`, docstrings and bare strings; annotations of a module or a class,
    any other import, a dunder and a `#!` line count; the
    bytes are parsed as Python reads them, coding comment included; a file
    that does not parse is compared byte for byte),
    and byte for byte every other file there (references, `known-orders.json`),
    `docker/Dockerfile.bout5`, every `CMakeLists.txt` and `.cmake`, everything
    under `.github/` (except `workflows/lint.yml` and `dependabot.yml`), every
    `pytest.ini`, `tox.ini` and
    `.gitattributes`, `.gitmodules`, grid and data files (`.nc`, `.h5`,
    `.hdf5`, `.grd`, `.dat`, `.npy`, `.npz`), compiled modules (`.pyc`, `.so`,
    `.pyd`) under `tests/`, every file a C++ file includes (directly or not),
    and any change of the file mode or a symlink on guarded paths. Lint
    configuration (`.pre-commit-config.yaml`, `.clang-format`, ruff and mypy
    settings), the lint workflow and the unit tests of the guard
    (`tests/numerics/test_*.py`, `tests/regression/test_*.py`) are not guarded:
    nothing that computes or compares numbers runs them. Modified, deleted or
    added guarded content is a change (a new local header can shadow an
    include). It exits 1 on a change and prints `Numerics changed in N file(s)`
    for the files that compute the numbers and `The checks of the numerics
    changed in M file(s)` for the files that check them (`.github/`, the
    harness folders, pytest and tox settings, `conftest.py`, and a
    `pyproject.toml` or `setup.cfg` in which only the pytest settings differ).
  * `test_guard.py` proves the guard on the history: it fails on the commit that
    moved `[ddz]` to `[mesh:ddz]`, passes on a clang-format commit (and on the
    C++ of the first one) and fails on a synthetic boundary condition and
    stencil change, and replays the merged pull requests #44 to #61 with the
    verdict each must get. The `Lint` workflow runs it with the full history
    (`python3 -m pytest tests/numerics/test_guard.py`).

  The workflow [numerics-guard.yml](../.github/workflows/numerics-guard.yml)
  (check `numerics-guard`) runs the guard on every pull request and every push
  to `main`, with the scripts of the base commit (extracted from git, run with
  `python3 -I`), and never runs code of the pull request or of the pushed
  commit. Nothing is stored. A numerics change passes only in the run for the
  event "an approver applied the label `numerics-change-approved`" (GitHub sets
  the sender), which approves the head and base that event carries, provided the
  run was started by an approver and the live pull request is still open,
  labelled and at that head and base (a re-run replays the old event). Every
  other event with a change (push, reopen, retarget, another sender)
  fails and drops the label. A push to `main` passes only if the latest
  `pull_request_target` run for the merged pull request is a successful one of
  that kind, started and re-run by an approver, for the merged head and the base
  the push started from, for a pull request merged into `main` as exactly the
  pushed commit (`merge_commit_sha`), which still had the label; a copy of the
  workflow on a branch cannot make one, and any later event voids it, except
  another label being added or removed: that run only re-reads whether the
  approval holds and is not counted as a later event. The base of the approval
  counts as the same when the fork point with the head is the same or a
  descendant of the approved one (a branch that moved on).
  `approval.py` holds the decisions and `test_guard.py` tests them. Every file
  under `.github/workflows/` except `lint.yml` is guarded too. The label is a
  maintainer's consent for that specific change, see
  [AGENTS.md](../AGENTS.md#numerics-need-a-maintainers-consent).
