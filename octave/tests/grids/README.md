# GNU Octave grid tests (fully MATLAB compatible)

These suites test `octave/src/grids` (`validateGrid` and `makeGrid`) together
with the `MOLE_errors` logger in `octave/src/sys`. They are discovered and run
automatically by `run_mole_tests`; see the [test README](../README.md) for
running everything, adding suites, and the shared helpers.

## Run only the grid suites

From the repository root, in the Octave command window:

```octave
addpath('octave/tests/utilities');
mole_test_setup();
report = run_grid_tests();       % Summary per suite.
report = run_grid_tests(true);   % Also print individual case results.
```

From a system terminal at the repository root:

```sh
octave --no-gui --quiet --eval "addpath('octave/tests/utilities'); mole_test_setup(); run_grid_tests();"
```

After the setup above, a single suite can be called directly:

```octave
[passed, total] = test_grid2D();
```

## What the group runner reports

`run_grid_tests` first checks that `MOLE_errors`, `validateGrid`, and
`makeGrid` load. A suite whose dependency cannot be loaded, or whose run fails
inside the test infrastructure, is counted as **blocked** rather than failed,
so a parse error in a dependency is distinguishable from a failing assertion.

- `report.results`: each suite's counts, captured output, and any blocking
  reason.
- `report.preflight`: the dependency checks.
- `report.sources`: the resolved implementation file for each dependency.

Calling the runner without an output raises `MOLETests:Incomplete` if any case
fails or is blocked. Its suite list is explicit; add a new grid suite to it if
the suite should be part of this group.

## Coverage and helpers

The suites cover uniform grids in one, two, and three dimensions, supplied
coordinates, inferred attributes, constructor input forms, a curvilinear
construction, and validation input forms. They do not test boundary
conditions.

Valid inputs must leave the logger empty and produce no console output;
[`validate_clean`](validate_clean.m), the grid-specific helper in this folder,
enforces both. Expected errors are checked by exact identifier with the shared
[`expect_mole_error`](../utilities/expect_mole_error.m).
