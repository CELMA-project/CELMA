# CELMA

[![Lint](https://github.com/CELMA-project/CELMA/actions/workflows/lint.yml/badge.svg?branch=main)](https://github.com/CELMA-project/CELMA/actions/workflows/lint.yml)
[![Test](https://github.com/CELMA-project/CELMA/actions/workflows/test.yml/badge.svg?branch=main)](https://github.com/CELMA-project/CELMA/actions/workflows/test.yml)
[![Image](https://github.com/CELMA-project/CELMA/actions/workflows/image.yml/badge.svg?branch=main)](https://github.com/CELMA-project/CELMA/actions/workflows/image.yml)
[![FOSSA Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2FCELMA-project%2FCELMA.svg?type=shield)](https://app.fossa.com/projects/git%2Bgithub.com%2FCELMA-project%2FCELMA?ref=badge_shield)

Repository for the [CELMA](https://celma-project.github.io/) code: a
[`BOUT++`](https://boutproject.github.io/) model of plasma turbulence in a
cylinder, with the code that verifies its operators.

> **NOTE**: The C++ builds with CMake against `BOUT++` 5.2.0, and the
> continuous integration builds every target and runs the tests in
> [Build and test](#build-and-test).
> The Python drivers (`PBS*.py`, `testScan.py`, `driver*.py`) still use the
> old `bout_runners` workflow and need the `CELMAPy` package, which lives in
> a separate repository (CELMA-py).
> They are not run by the continuous integration and were not updated for the
> CMake build.
> The repository is not actively maintained; open an
> [issue](https://github.com/CELMA-project/CELMA/issues) to ask for a fix.
> See the [releases](https://github.com/CELMA-project/CELMA/releases) for
> older, stable code.

Agents: start at [AGENTS.md](AGENTS.md).

* [Quickstart](#quickstart)
* [Repository structure](#repository-structure)
* [Build and test](#build-and-test)
* [Reproduce the scans](#reproduce-the-scans)
* [Contribute](#contribute)
* [Issues](#issues)
* [License](#license)

## Quickstart

A finished short run of the model in a few minutes, on an Intel or an Apple
Silicon machine.
You need [Docker](https://docs.docker.com/get-docker/) and `git`, nothing else:

```bash
git clone https://github.com/CELMA-project/CELMA.git
cd CELMA
./tools/quickstart.sh
```

The script pulls the `BOUT++` 5.2.0 image (a native build for both `amd64` and
`arm64`, so nothing runs under emulation), builds the `celma` model with
CMake, and runs ten output steps on a small mesh with the `CSDXNyScan` input.
It takes a few minutes, most of it the pull and the build.

The output is in `quickstart-output/`: `BOUT.dmp.0.nc` holds the fields and
`BOUT.log.0` the log of the run.
The numbers of this run are the same ones the
[regression test](tests/README.md) checks.
For a longer run, a different input or the other model, open a shell in the
image and follow the [`BOUT++` user manual](https://bout-dev.readthedocs.io/en/latest/):

```bash
docker run --rm -it -v "$PWD:/work" -w /work ghcr.io/celma-project/celma-env:bout-5.2.0
```

[test.yml](.github/workflows/test.yml) runs `tools/quickstart.sh` on `amd64`
and `arm64` runners.

## Repository structure

* [`celma/`](celma/README.md)
  * The CELMA model: source, input files of the scans, run scripts.
* [`celmaWithBoussinesqApprox/`](celmaWithBoussinesqApprox/README.md)
  * The CELMA model with the Boussinesq approximation.
* [`common/`](common/README.md)
  * Own `BOUT++` extensions in C++ (operators, boundary conditions,
      filters, monitors, Laplace inversion, parameters) shared by the models
      and the cases below.
* [`derivations/`](derivations/README.md)
  * Derivations of stencils, boundary conditions, collisionalities and
      dispersion relations, mostly in
      [jupyter notebooks](http://jupyter.org/).
      The results are copied into the code by hand.
* [`MES/`](MES/README.md)
  * Cases that verify the operators and boundary conditions with the method
      of manufactured solutions (MES).
* [`tests/`](tests/README.md)
  * The filter test and the regression tests the continuous integration
      runs.
* [`tools/`](tools)
  * `quickstart.sh`, the script of the [quickstart](#quickstart), and
      `mypy_standalone.py`, the lint wrapper.
* [`docker/`](docker/Dockerfile.bout5)
  * `Dockerfile.bout5` builds the `BOUT++` 5.2.0 environment the continuous
      integration and the quickstart use.
      `Dockerfile` is the old Ubuntu 18.04 image from before the CMake build
      and is not used by any workflow.
* [`.github/`](.github/workflows)
  * Workflows: `lint.yml`, `test.yml` and `image.yml`.
* [`.codeCleaner/`](.codeCleaner/README.md)
  * Old helper scripts for formatting, converting and cleaning the code.

The build is defined in [CMakeLists.txt](CMakeLists.txt) and one
`CMakeLists.txt` per model and case.
The lint configuration is in [.pre-commit-config.yaml](.pre-commit-config.yaml),
[pyproject.toml](pyproject.toml) (ruff) and [.clang-format](.clang-format).

## Build and test

Build against an installed `BOUT++` 5.2.0, or use the image the continuous
integration uses (see [docker/Dockerfile.bout5](docker/Dockerfile.bout5)):

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/bout-install
cmake --build build
```

Each executable is written next to its source and input files, for example
`celma/celma` with `celma/CSDXNyScan/BOUT.inp`.
Run a model as described in the
[`BOUT++` user manual](https://bout-dev.readthedocs.io/en/latest/), for
example `./celma -d CSDXNyScan` from `celma/`.

The tests, as [test.yml](.github/workflows/test.yml) runs them, after the
build:

```bash
(cd tests/radialLowPass && ./radialLowPass -d data)  # filter test
python3 tests/regression/regression.py              # both models
python3 tests/regression/mes.py                     # every MES case
python3 tests/regression/fingerprint.py             # numerics, term by term
```

The lint, as [lint.yml](.github/workflows/lint.yml) runs it:

```bash
pre-commit run --all-files
```

## Reproduce the scans

The scan data is not stored in the repository, but can be produced with the
`PBSScanMarconi-*.py` drivers, which submit the runs to a PBS queue

| Scan | Driver | Input | Scanned |
| --- | --- | --- | --- |
| Magnetic field | [celma/PBSScanMarconi-CSDXMagFieldScanAr.py](celma/PBSScanMarconi-CSDXMagFieldScanAr.py) | [celma/CSDXMagFieldScanAr](celma/CSDXMagFieldScanAr) | `B0` = 0.1, 0.08, 0.06, 0.04 and 0.02 T, with `Lx` and `Ly` scaled to match |
| Neutral density | [celma/PBSScanMarconi-CSDXNeutralScanAr.py](celma/PBSScanMarconi-CSDXNeutralScanAr.py) | [celma/CSDXNeutralScanAr](celma/CSDXNeutralScanAr) | Ionization degree 80, 60, 40, 20 and 1 % |
| Resolution | [celma/PBSScanMarconi-CSDXNyScan.py](celma/PBSScanMarconi-CSDXNyScan.py) | [celma/CSDXNyScan](celma/CSDXNyScan) | `ny` |
| Magnetic field, Boussinesq | [celmaWithBoussinesqApprox/PBSScanMarconi-BousCSDXMagFieldScanAr.py](celmaWithBoussinesqApprox/PBSScanMarconi-BousCSDXMagFieldScanAr.py) | [celmaWithBoussinesqApprox/BousCSDXMagFieldScanAr](celmaWithBoussinesqApprox/BousCSDXMagFieldScanAr) | As the magnetic field scan |
| Neutral density, Boussinesq | [celmaWithBoussinesqApprox/PBSScanMarconi-BousCSDXNeutralScanAr.py](celmaWithBoussinesqApprox/PBSScanMarconi-BousCSDXNeutralScanAr.py) | [celmaWithBoussinesqApprox/BousCSDXNeutralScanAr](celmaWithBoussinesqApprox/BousCSDXNeutralScanAr) | As the neutral density scan |

Each point of a scan runs as a chain of jobs, where each job restarts from the
previous one:

1. Initialize - a 2D run (`nz = 1`) that sets up the profiles
2. Expand - the 2D state is copied to 3D (`nz = 256`)
3. Linear phase - the perturbations grow
4. Turbulent phase - the saturated turbulence, restarted 14 times
   (`restartTurb=14`)

[celma/testScan.py](celma/testScan.py) runs the same chain with two tiny time
steps, which is handy to check the set-up before anything is submitted

In the magnetic field and neutral density scans each job asks for 48
processors on 2 nodes and 72 hours, so a point can take up to about 60 000
core hours, and a full scan of five points up to about 300 000.
This is the upper limit set by the walltime, I haven't checked how much the
runs actually used

> **NOTE**: The drivers use the old `bout_runners` and `CELMAPy` (see the note
> at the top), and have not been run against the CMake build.
> Until they are moved to `bout_runners` 2 they need the old makefile set-up

## Contribute

Contributions are welcome through pull requests.
Run `pre-commit run --all-files` first.

## Issues

Bugs, issues and questions are handled at the
[issue tracker](https://github.com/CELMA-project/CELMA/issues).

## License

`CELMA` is licensed under the MIT license, see [LICENSE](LICENSE).

[![FOSSA Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2FCELMA-project%2FCELMA.svg?type=large)](https://app.fossa.com/projects/git%2Bgithub.com%2FCELMA-project%2FCELMA?ref=badge_large)
