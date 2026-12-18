# GNU Octave tests (fully MATLAB compatible)

This directory contains the GNU Octave tests for MOLE error logging, grid
construction and validation, operators, and boundary conditions. The portable
runner executes the same registered case functions used by CI. Directories
named `old_version` are excluded from the current test run.

[Run tests](#quick-start) · [Add tests](#add-or-maintain-tests) · [CI and reports](#how-ci-works)

## Requirements

- A repository checkout containing both `octave/tests` and `octave/src`.
- GNU Octave. The portable runner has been exercised with GNU Octave 9.4 and
  11.3; CI installs the Ubuntu `octave` package.
- The current source files and `octave/src/sys/errors.json` in their repository
  locations. The setup helpers configure source and test-helper paths.
- For shell commands, the `octave` executable must be on the system `PATH`.

Run the following commands from the **repository root**, the directory that
contains `octave/`. No C++ build is required by the current shared test suites.

## Test layout

- `boundaries/`: one- and two-dimensional boundary conditions
  (`addScalarBC1D`, `addScalarBC1Dlhs`, `addScalarBC1Drhs`, `addScalarBC2D`,
  `addScalarBC2Dlhs`, and `addScalarBC2Drhs`). The 3D tests in
  `boundaries/old_version/` still use the old interface and are not run.
- `discovery/`: case-name rules of the test catalog, checked on temporary
  probe trees so the real tree is never changed.
- `errors/`: error catalog, logging, and exception behavior.
- `grids/`: grid construction, validation, and inferred attributes.
- `operators/gradient1D/`: one-dimensional gradient operators.
- `operators/gradient2D/`: two-dimensional gradient assembly and interface.
- `operators/gradient3D/`: three-dimensional gradient assembly and interface.
- `operators/divergence1D/`: one-dimensional divergence operators.
- `operators/divergence2D/`: two-dimensional divergence assembly and interface.
- `operators/divergence3D/`: three-dimensional divergence assembly and interface.
- `operators/laplacian1D/`: one-dimensional Laplacian operators.
- `operators/laplacian2D/`: two-dimensional Laplacian assembly and interface.
- `operators/laplacian3D/`: three-dimensional Laplacian assembly and interface.
- `operators/polynomials/`: exact results on polynomials for the 1D,
  2D, and 3D gradient, divergence, and Laplacian.
- `reporting/`: tests for the JUnit XML writer used by the Octave runner.
- `utilities/`: the test infrastructure. It holds no tests.
  - `mole_test_setup.m`, `mole_test_catalog.m`, and `run_mole_tests.m`:
    shared path setup, case discovery, and execution.
  - `run_test_cases.m` and `expect_mole_error.m`: helpers shared by more than
    one test area; see [Shared helpers](#shared-helpers).
  - `fixtures/`: minimal grid structs shared by the operator suites.
  - `reporting/write_mole_junit.m`: JUnit XML output for the Octave runner.

Test folders hold suites and the helpers that only their own suites use.
Code that sets up, finds, runs, or reports tests belongs in `utilities/`.
The CI-only reporting adapters live separately in
[`.github/octave/`](../../.github/octave/README.md) and call into this tree;
nothing here depends on them.

## Quick start

Run shell commands in a system terminal and enter test-runner calls in the
Octave command window. Save the new-suite template as an `.m` file, as
instructed below. Examples start from the repository root unless another
working directory is specified.

### Run all tests in Octave

```sh
octave --no-gui --quiet --eval "addpath('octave/tests/utilities'); run_mole_tests();"
```

### Run interactively in Octave

From the repository root in the Octave command window:

```octave
addpath('octave/tests/utilities');
run_mole_tests();
```

This prints individual case results and a final total to the console. To
also write JUnit XML, pass a file path; missing parent folders are created:

```octave
run_mole_tests('test-results/octave-results.xml');
```

Coverage reports are produced only by the CI reporting integration
[described below](#xml-reporting-integration).

## Results and exit status

The portable runner prints a result for each case and a final total. A case
name combines the suite filename and local function name, for example:

```text
test_grad2D_testAxisAssembly: passed
```

A case function counts as one test, even when it contains several assertions
or loops over multiple inputs. Test totals therefore reflect registered case
functions, not the number of assertions or numerical parameter combinations.

Calling `run_mole_tests()` **without an output argument** attempts all discovered
cases and raises `MOLETests:Failed` afterwards if any case failed. Use this form
for shell scripts and CI so a failed run produces a nonzero exit status.

To inspect results programmatically:

```octave
report = run_mole_tests();
failedCases = report.results(~[report.results.passed]);
assert(report.ok, 'MOLE tests failed.');
```

The report contains:

- `total`, `passed`, `failed`, and `ok`: overall counts and status.
- `results`: one structure per case, containing `name`, `passed`, `duration`
  in seconds, `identifier`, and `message`.

Capturing the report suppresses the final failure exception; retain
the explicit status check when using that form in automation. Discovery and
setup errors still raise immediately because execution cannot start reliably.
The grid group runner also reports `blocked` cases when a dependency cannot be
loaded or the test infrastructure prevents execution; those cases did not pass.
These group reports are separate from the per-case `run_mole_tests` report.

## Run a smaller selection

Configure paths once from the repository root. Every suite and group runner
relies on this step: `addpath` makes `mole_test_setup` available, and
`mole_test_setup` then puts the sources, the suites, and the rest of
`utilities/` on the path.

```octave
addpath('octave/tests/utilities');
mole_test_setup();
```

Choose one of the following commands for the scope you want to run:

```octave
test_errors();                % Error-logging tests.
run_grid_tests(true);         % Grid suites, with individual diagnostics.
run_gradient1D_tests(true);   % The one-dimensional gradient suites.
test_grad2D();                % Two-dimensional gradient assembly and interface.
test_grad3D();                % Three-dimensional gradient assembly and interface.
run_divergence1D_tests(true); % The one-dimensional divergence suites.
test_div2D();                 % Two-dimensional divergence assembly and interface.
test_div3D();                 % Three-dimensional divergence assembly and interface.
run_laplacian1D_tests(true);  % The one-dimensional Laplacian suites.
test_lap2D();                 % Two-dimensional Laplacian assembly and interface.
test_lap3D();                 % Three-dimensional Laplacian assembly and interface.
run_boundary_tests(true);     % The boundary condition suites.
```

`run_gradient1D_tests`, `run_divergence1D_tests`, and `run_laplacian1D_tests`
run the 1D suites of their operator, and `run_boundary_tests` runs the
boundary condition suites; `run_mole_tests` includes the 1D, 2D, and 3D
suites automatically. Group runners are convenient subsets and are not
executed again by the all-tests runner. Their suite lists are explicit; update
the relevant group runner if a new suite should belong to that subset.
Individual suites return `[passed, total]` when requested; group runners return
report structures. When capturing suite counts, check them explicitly:

```octave
[passed, total] = test_grad2D();
assert(passed == total, 'Gradient suite failed.');
```

To rerun one case, use its name from the output:

```octave
cases = mole_test_catalog();
caseFunction = cases.test_grad2D_testAxisAssembly;
caseFunction();
```

List the currently registered names with `fieldnames(cases)`. Calling the case
handle directly raises its exception immediately if it fails.

## Discovery and exclusions

[`mole_test_setup.m`](utilities/mole_test_setup.m) recursively scans the current
test and source trees. [`mole_test_catalog.m`](utilities/mole_test_catalog.m)
obtains the case handles from every discovered portable suite.

The discovery rules are:

- A suite is an `.m` file whose basename starts or ends with `test`, ignoring
  case. Examples include `test_grid1D.m` and `test_makeGrid.m`.
- The main function must have the same name as its file and provide the
  discovery interface described below.
- Every `.m` filename, whether suite, helper, or source file, must be unique
  across the current `src` and `tests` trees, ignoring case. All of these
  folders share one search path, so a second file with the same name would
  hide the first depending on path order. `mole_test_setup` raises
  `MOLETests:DuplicateName` instead of letting that happen.
- Put suites in ordinary test folders. `private`, `+package`, and `@class`
  directories are not added directly to the search path, and files inside
  them are exempt from the uniqueness rule.
- Directories named `old_version` are skipped at any depth, ignoring case.
- Hidden entries are skipped.
- `utilities/` is never searched for suites, whatever its file names are. Its
  folders are added to the path.
- Empty suites, invalid handles, duplicate case names, and unsupported suite
  interfaces cause an error instead of being silently skipped.

Setup also removes existing project search-path entries under `old_version`
and does not add those directories again.

**Helpers kept in test folders should have names that do not start or end
with `test`, so they are not mistaken for suites.**

## Shared helpers

Helpers live in exactly one place, chosen by who uses them:

- **`utilities/`** holds helpers used by more than one test area, next to
  the test infrastructure. Its folders are on the path after
  `mole_test_setup`, so suites call these helpers by name without any
  `addpath` of their own.
- **A domain folder** (for example `grids/` or `operators/gradient1D/`) holds
  helpers used only by the suites in that area, such as
  [`validate_clean`](grids/validate_clean.m) and
  [`assert_gradient_close`](operators/gradient1D/assert_gradient_close.m). Move
  a helper to `utilities/` when a second area needs it, rather than copying
  it.
- **A local function** inside the suite file holds a helper used by one
  suite only, such as `apply_axes` in `test_grad3D.m`, which builds that
  suite's expected result.

Suites must not `addpath` sibling test folders to reach another area's
helpers; that creates hidden dependencies between folders. If a helper is
needed elsewhere, it belongs in `utilities/`.

The shared helpers are:

- [`run_test_cases`](utilities/run_test_cases.m) runs a suite's registered
  cases, prints each result and a summary, and returns `[passed, total]`.
  With `raiseOnFailure` set to `true`, it raises `MOLETests:Failed` after the
  summary if any case failed. Suites pass `nargout == 0` so that command-line
  calls fail while callers capturing the counts check them explicitly.
- [`expect_mole_error`](utilities/expect_mole_error.m) requires an action to
  raise the exact `MOLE:<errorName>` identifier. When the MOLE_errors logger
  passed to the code under test is also supplied, it additionally requires
  exactly one newly recorded error.
- [`fixtures/`](utilities/fixtures) builds minimal grid structs for the
  operator suites. `grid_fixture1D`, `grid_fixture2D`, and `grid_fixture3D`
  set only the fields the operators read; the 2D and 3D versions use a
  different spacing on each axis so that swapped axes are detected.
  `axis_fixtures` splits a 2D or 3D fixture into the 1D grid of each axis,
  the same way the 2D and 3D operators do.

## How CI works

The [workflow configuration](../../.github/workflows) defines the jobs, test
commands, and uploaded artifacts. For Octave execution, install Octave on the
runner and invoke the same all-tests command used locally. A test step is:

```yaml
- name: Run Octave tests
  run: |
    octave --no-gui --quiet --eval "addpath('octave/tests/utilities'); run_mole_tests('test-results/octave-results.xml');"
```

The test step follows this sequence:

1. `mole_test_setup` adds current source and helper directories to the path,
   excluding `old_version`.
2. `mole_test_catalog` discovers the portable suites and obtains their named
   case handles without executing the case bodies.
3. `run_mole_tests` executes each case and records its status, duration, and
   failure details.
4. The runner prints individual results and a final total, then writes the
   JUnit file. If any case fails, its final exception gives the Octave
   process a nonzero exit status, failing the CI step.

Calling `test('run_mole_tests.m')` searches for built-in `%!test` blocks; call
`run_mole_tests()` directly to execute these shared suites. When checking more
than one execution environment, independent jobs allow each to report its own
result.

### XML reporting integration

The Octave runner writes JUnit results itself when given a file path, as the
Octave step above does with `test-results/octave-results.xml`. Coverage, and
a second JUnit report, come from a separate CI reporting integration
configured through the CI-only reporting adapters in
[`.github/octave/`](../../.github/octave/README.md). These adapters require
the reporting environment configured by the workflow and cannot be run
directly in Octave.

When the CI reporting integration is enabled, it produces these files
under the repository root:

- `test-results/results.xml`: JUnit results with individual case names, status,
  execution times, and failure details.
- `code-coverage/coverage.xml`: Cobertura source-line coverage.

The workflow uploads these files as artifacts and can generate a job summary.
The upload steps use `if: always()` to attempt uploads after a failed test step;
reports must have been created for those uploads to contain files. Existing
report files are overwritten by subsequent report-producing runs. Each XML
report describes the reporting integration's own test run; it does not include
the outcome of a separate Octave step.

Selecting `.github/octave/ci/adapter` for the reporting integration
registers all shared cases through its adapter. The adapter uses the shared
catalog, so its case selection follows the same discovery and exclusion rules
as the Octave runner. The workflow then checks that the JUnit report contains
test cases, so a run that registers none fails instead of passing.

The reporting action's `source-folder` setting controls its coverage scope.
It lists `octave/src/operators`, `octave/src/grids`, `octave/src/boundaries`,
and `octave/src/sys` in the supplied configuration. Update that setting when adding a new top-level source
area that also needs coverage. The standalone reporting entry point obtains
its coverage file list recursively from `mole_test_setup`, excluding
`old_version` directories.

### Reporting files

The adapter files, their entry points, and how the workflow uses them are
described in the [CI adapters README](../../.github/octave/README.md), next
to the code. They contain no test cases: add and change tests in this tree
only, and the adapters pick them up through the shared catalog.

## Add or maintain tests

### Add a case to an existing suite

1. Open the appropriate suite in `errors/`, `grids/`, `operators/`, or
   `boundaries/`.
2. Add a local, zero-input function using the form `function testNewBehavior()`.
3. Add `@testNewBehavior` to the suite's `testFunctions` list. A local function
   alone is not registered for execution.
4. Run the affected suite, then run `run_mole_tests()` from the configured
   Octave session.

The current grid, 1D gradient, 1D divergence, 1D Laplacian, and boundary
condition group runners count declarations of the form `function testName()`. Use this naming and
declaration style for cases, and reserve it for registered cases. Give local
helpers other names.

Keep each case independent: create fresh mutable objects, avoid relying on
execution order, and clean up any resources or state it changes. Use portable
syntax such as `%` comments, `end`, and explicit assignments. For exact
comparisons, use `assert(isequal(actual, expected), 'Diagnostic message.');`.
Select floating-point tolerances from the numerical behavior being checked.

For expected failures, check the exact exception identifier so an unrelated
exception cannot count as success. Use the shared
[`expect_mole_error`](utilities/expect_mole_error.m): pass the logger as its
third argument whenever the code under test receives one, so the recorded
error count is checked too.

Keep 1D stencil accuracy and convergence checks in the 1D suites. The 2D and
3D suites should focus on assembly, axis mapping, mixed periodicity, and their
own interface.
Add coverage for a distinct behavior rather than duplicating an existing test.

### Add a suite

For a new suite in an existing domain, copy a nearby suite such as
[`test_grad2D.m`](operators/gradient2D/test_grad2D.m), retaining its header,
setup, and failure reporting. Rename both the file and main function, then
replace its case list and case bodies with the new tests.

For a new test area, the template below provides the portable discovery and
execution interface without depending on a domain-specific runner. Save it as
`octave/tests/<area>/test_feature.m`, replacing `<area>` with the relevant
folder. Rename the file, main function, and cases to describe the feature.

**The placeholder case deliberately fails. Replace its `error(...)` call with
real test assertions before submitting the suite.** Rewrite the PURPOSE and
DESCRIPTION text for the feature; keep the header layout and license block.

```octave
function [passed, total, testFunctions] = test_feature(runTests)
% PURPOSE
% Test feature behavior.
%
% SYNTAX
% test_feature()
% [passed, total] = test_feature()
% [~, total, testFunctions] = test_feature(false)
%
% DESCRIPTION
% Runs named cases in GNU Octave (MATLAB compatible) and reports every result.
% Passing false lists case handles without executing them.
% Without output arguments, raises MOLETests:Failed if any case fails.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1
        runTests = true;
    elseif ~islogical(runTests) || ~isscalar(runTests)
        error('MOLETests:InvalidInput', 'runTests must be a logical scalar.');
    end

    testFunctions = {@testExpectedBehavior};
    total = numel(testFunctions);
    passed = 0;
    if ~runTests
        return;
    end

    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testExpectedBehavior()
    error('MOLETests:UnimplementedCase', ...
          'Replace this placeholder with feature-specific assertions.');
end
```

The suite contract is:

- With no input, execute the registered cases.
- With logical `false`, return `passed = 0`, the case count, and the cell array
  of zero-input case handles without executing case bodies. This mode is used
  by both the portable catalog and CI reporting.
- Compute `total` from `numel(testFunctions)` so registration and counts agree.
- Attempt every case during suite execution. When called without outputs,
  raise an error after the run if any case failed. `run_test_cases` provides
  both behaviors; do not copy its loop into the suite.

Suite filenames must follow the discovery rules above. Each combined
`suiteName_caseName` must be a valid identifier of at most 63 characters
(`namelengthmax`), so it stays portable to the CI reporting integration.
Setup needed by a case belongs in the case or its helpers: the all-tests
runner and CI adapter invoke case handles directly, bypassing the suite's
normal execution branch. Shared source and helper paths are configured by
`mole_test_setup` before those calls.

New suites are discovered recursively by the all-tests runner; no suite list
needs to be added to the catalog or CI adapter. To include a new suite in a
convenience group such as `run_grid_tests`, update that group's explicit list
and preserve its expected suite location.

### Verify registration and execution

After creating a suite, configure paths again so its folder is available.
Replace the example suite and case names below with your actual names:

```octave
addpath('octave/tests/utilities');
mole_test_setup();

[passed, total, caseFunctions] = test_feature(false);
assert(passed == 0 && total == numel(caseFunctions) && total > 0);

cases = mole_test_catalog();
assert(isfield(cases, 'test_feature_testExpectedBehavior'), ...
       'The new case was not registered.');

% Run these after implementing the placeholder case.
test_feature();
run_mole_tests();
```

Confirm that the new case appears in the all-tests output. Adding a case to a
suite's local functions or seeing it in the editor is not sufficient. An
Octave `%!test` block alone does not register a portable case; use the function
handle interface above.

## Troubleshooting

- **Executable not found:** make the installed Octave executable available on
  `PATH`, or invoke it by its full path.
- **`run_mole_tests` is undefined:** run from the repository root and execute
  `addpath('octave/tests/utilities')` before calling it. The runner lives in
  `utilities/`, so the older `addpath('octave/tests')` no longer finds it.
- **`MOLETests:Setup`:** confirm that the current source directories, test
  helpers, and error catalog are present. Use `which('grad')`,
  `which('validateGrid')`, or `which('MOLE_errors')` to inspect resolved files.
- **`MOLETests:UnsupportedSuite`:** update the indicated suite to expose the
  three-output `suite(false)` discovery interface.
- **`MOLETests:DuplicateName`:** two `.m` files share a name; the diagnostic
  lists both paths. Keep one copy, moving it to `utilities/` if several test
  areas use it, or rename one of them.
- **`MOLETests:InvalidCase`:** use unique case identifiers of at most 63
  characters; inspect the identifier in the diagnostic. For a name that is
  too long, shorten the suite filename or the case function name.
- **`Undefined function` for `mole_test_setup`, `run_test_cases`, or
  `expect_mole_error`:** run `addpath('octave/tests/utilities'); mole_test_setup();`
  from the repository root before calling a suite or group runner directly.
- **Missing cases or `MOLETests:CountMismatch`:** inspect the suite's
  `testFunctions` list and confirm `total` matches its length. Check filename
  discovery rules and the new case's catalog key. Discovery errors stop the
  run before normal case execution. A group runner also compares a suite's
  registered cases with its `function testName()` declarations, so a case
  that is declared but not registered raises this error (the grid runner
  reports that suite as blocked instead).
- **XML files are missing:** Octave writes `octave-results.xml` only when
  `run_mole_tests` receives a file path. For the CI `results.xml` and
  `coverage.xml`, check that the separate CI reporting integration is enabled
  and reached its reporting stage. Inspect its discovery/setup diagnostics and
  artifact-upload logs. A report left from an earlier run does not prove that
  the latest run completed.
- **Unexpected coverage scope:** compare the YAML `source-folder` setting with
  the intended current source folders; the standalone reporting runner uses
  the `sourceFiles` field returned by `mole_test_setup` as its source list.

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
