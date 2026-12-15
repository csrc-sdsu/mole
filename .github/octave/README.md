# CI adapters for the Octave tests

This folder holds the CI-only adapters that run MOLE's portable test cases in
MATLAB on GitHub Actions and produce JUnit and Cobertura coverage reports. It
contains no tests. Users do not need it: to run the tests locally, follow the
[Octave tests README](../../octave/tests/README.md).

## This folder versus `octave/tests`

Both folders are named after Octave, but they have different jobs:

| Folder | Holds | Used by |
|---|---|---|
| `octave/tests/` | Test suites, the portable runner `run_mole_tests`, path setup, case discovery, shared helpers, fixtures, and the JUnit writer | Users and CI |
| `.github/octave/` (this folder) | MATLAB adapters that register and report the same cases | CI only |

Dependencies run one way. The adapters here call `mole_test_setup` and
`mole_test_catalog` from `octave/tests/utilities`; nothing in `octave/tests`
calls this folder. Add or change tests in `octave/tests` only. The adapters
discover new suites through the shared catalog, so no list here needs updating.

## Files

- [`ci/current/MoleCITest.m`](ci/current/MoleCITest.m) is a parameterized
  `matlab.unittest` class. It turns each shared case into its own MATLAB test,
  so reports list individual names, durations, and failures. It contains no
  copies of the numerical assertions and does not write reports itself. It is
  kept in its own folder, which the workflow selects, so the selection holds
  only the test class and not the entry points below.
- [`ci/run_mole_ci.m`](ci/run_mole_ci.m) is a standalone entry point. It checks
  that MATLAB registered every discovered case, attaches the JUnit and
  Cobertura plugins, runs the suite, and calls `assertSuccess` after the
  reports are written. Reports go to `test-results/results.xml` and
  `code-coverage/coverage.xml` under the repository root.
- [`ci/run_gradient_ci.m`](ci/run_gradient_ci.m) keeps an older command name by
  forwarding to `run_mole_ci`. It runs all current suites, despite its name.

## How the workflow uses this folder

[`matlab-tests.yml`](../workflows/matlab-tests.yml) runs the MATLAB job with
`matlab-actions/run-tests`:

- `select-by-folder: .github/octave/ci/current` registers the cases through
  `MoleCITest`.
- `source-folder` sets the coverage scope (`octave/src/operators`,
  `octave/src/grids`, and `octave/src/sys`). Update it when adding a new
  top-level source area that needs coverage.
- The "Check MATLAB tests were found" step fails the job if `results.xml`
  contains no test cases. The tests are selected from inside the hidden
  `.github` folder, and this check makes sure an empty selection cannot pass
  silently.

The action writes its own reports and does not call `run_mole_ci`. To run the
standalone entry point, start MATLAB at the repository root:

```matlab
addpath('.github/octave/ci');
results = run_mole_ci();
```

`run_mole_ci` measures coverage over every current source file returned by
`mole_test_setup`, rather than over the folder list in the workflow.

The workflow's Octave step does not use this folder. It calls `run_mole_tests`
in `octave/tests/utilities` directly, the same command users run.

## Moving these files

The adapters find `octave/tests/utilities` by counting folder levels up from
their own location: four from `ci/current/MoleCITest.m` and three from
`ci/run_mole_ci.m`. If you move either file, update its count and the
workflow's `select-by-folder` together. A wrong count fails with
`MOLETests:Setup` and the path the adapter expected.

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
