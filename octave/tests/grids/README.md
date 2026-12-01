# GNU Octave grid tests (fully MATLAB compatible)

Place all files in this directory at `octave/tests/grids` in the MOLE checkout.
The grid implementations belong in `octave/src/grids`; `MOLE_errors.m` and
`errors.json` belong in `octave/src/sys`.

From the repository root, run these commands in the Octave command window:

```octave
addpath('octave/tests/grids');
report = run_grid_tests();
```

Display individual test names and failure messages with:

```octave
report = run_grid_tests(true);
```

The seven suites contain 53 cases. The report distinguishes passed tests,
failed cases, and cases blocked by dependency-loading or setup errors.
`report.results` retains each suite's captured output and any blocking reason.
`report.preflight` records dependency checks. `report.sources` records the
resolved implementation paths; it does not require a hashing or Java API.

Calling the runner without output arguments raises `MOLETests:Incomplete`
if any test fails or is blocked:

```octave
run_grid_tests();
```

To run the tests from a system terminal at the repository root:

```sh
octave --no-gui --quiet --eval "addpath('octave/tests/grids'); run_grid_tests();"
```

After configuring the path above, an individual suite can be called directly:

```octave
[passed, total] = test_grid2D();
```

Each suite uses ordinary local test functions and the shared
`run_grid_test_cases.m` helper. Call these custom function runners directly
rather than through Octave's native `test` or `runtests` commands.

The assertions preserve the original exact equality checks. Expected MOLE
exceptions are checked by identifier, and valid inputs must leave the logger
empty and produce no console output. The suite covers uniform grids in one,
two, and three dimensions, supplied coordinates, inferred attributes,
constructor input forms, a curvilinear construction, and validation input
forms. It does not test boundary conditions.

The implementation files must use syntax and APIs supported by the execution
environment. A parse or loading error in a dependency is reported as blocked.
Verify compatibility in each supported environment.
