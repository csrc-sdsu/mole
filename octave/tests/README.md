# GNU Octave tests (fully MATLAB compatible)

This directory contains the GNU Octave tests for MOLE error logging, grid
construction and validation, and operators. The portable runner executes the
same registered case functions used by CI. Directories named `old_version`
are excluded from the current test run.

[Run tests](#quick-start) · [Add tests](#add-or-maintain-tests) · [CI and reports](#how-ci-works)

## Requirements

- A repository checkout containing both `octave/tests` and `octave/src`.
- GNU Octave. The portable runner has been exercised with GNU Octave 9.4.
- The current source files and `octave/src/sys/errors.json` in their repository
  locations. The setup helpers configure source and test-helper paths.
- For shell commands, the `octave` executable must be on the system `PATH`.
- For Octave line coverage only: Bash, Git, and the pinned MOcov checkout
  described in [Octave line coverage](#octave-line-coverage).

Run the following commands from the **repository root**, the directory that
contains `octave/`. No C++ build is required by the current shared test suites.

## Test layout

- `errors/`: error catalog, logging, and exception behavior.
- `grids/`: grid construction, validation, and inferred attributes.
- `operators/gradient/`: one-dimensional gradient operators.
- `operators/gradient2D/`: two-dimensional gradient assembly and interface.
- `operators/gradient3D/`: three-dimensional gradient assembly and interface.
- `operators/divergence/`: one-dimensional divergence operators.
- `operators/divergence2D/`: two-dimensional divergence assembly and interface.
- `operators/divergence3D/`: three-dimensional divergence assembly and interface.
- `reporting/`: JUnit XML serialization used by the Octave runner.
- `utilities/`: helpers shared by more than one test area; see
  [Shared helpers](#shared-helpers).
- `ci/`: CI reporting adapters, XML-reporting entry points, and the MOcov
  patch used for Octave coverage.
- `mole_test_setup.m`, `mole_test_catalog.m`, `run_mole_tests.m`, and
  `write_mole_junit.m`: shared path setup, case discovery, execution, and
  JUnit output.

## Quick start

Run shell commands in a system terminal and enter test-runner calls in the
Octave command window. Save the new-suite template as an `.m` file, as
instructed below. Examples start from the repository root unless another
working directory is specified.

### Run all tests in Octave

```sh
octave --no-gui --quiet --eval "addpath('octave/tests'); run_mole_tests();"
```

### Run interactively in Octave

From the repository root in the Octave command window:

```octave
addpath('octave/tests');
run_mole_tests();
```

This prints individual case results and a final total to the console. To
also write JUnit XML, pass a file path; missing parent folders are created:

```octave
run_mole_tests('test-results/octave-results.xml');
```

CI produces two coverage reports: Octave line coverage through the entry point
described in [Octave line coverage](#octave-line-coverage), and MATLAB
coverage through the MATLAB reporting integration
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
relies on this step: it puts `mole_test_setup` itself, the suites, and the
shared `utilities/` helpers on the path.

```octave
addpath('octave/tests');
mole_test_setup();
```

Choose one of the following commands for the scope you want to run:

```octave
test_errors();              % Error-logging tests.
run_grid_tests(true);       % Grid suites, with individual diagnostics.
run_gradient_tests(true);   % The one-dimensional gradient suites.
test_grad2D();              % Two-dimensional gradient assembly and interface.
test_grad3D();              % Three-dimensional gradient assembly and interface.
run_divergence_tests(true); % The one-dimensional divergence suites.
test_div2D();               % Two-dimensional divergence assembly and interface.
test_div3D();               % Three-dimensional divergence assembly and interface.
```

`run_gradient_tests` and `run_divergence_tests` cover their 1D suites only;
`run_mole_tests` includes the 1D, 2D, and 3D suites automatically. Group
runners are convenient subsets and are not executed again by the all-tests
runner. Their suite lists are explicit;
update the relevant group runner if a new suite should belong to that subset.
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

[`mole_test_setup.m`](mole_test_setup.m) recursively scans the current test and
source trees. [`mole_test_catalog.m`](mole_test_catalog.m) obtains the case
handles from every discovered portable suite.

The discovery rules are:

- A suite is an `.m` file whose basename starts or ends with `test`, ignoring
  case. Examples include `test_grid1D.m` and `testMakeGrid.m`.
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
- Hidden entries are skipped. The top-level `ci/` directory is reserved for
  reporting infrastructure and is excluded from portable suite discovery.
- Empty suites, invalid handles, duplicate case names, and unsupported suite
  interfaces cause an error instead of being silently skipped.

Setup also removes existing project search-path entries under `old_version`
and does not add those directories again.

**Helpers should have names that do not start or end with `test`, so they are not mistaken for suites.**

## Shared helpers

Helpers live in exactly one place, chosen by who uses them:

- **`utilities/`** holds helpers used by more than one test area. Every
  folder here is on the path after `mole_test_setup`, so suites call these
  helpers by name without any `addpath` of their own.
- **A domain folder** (for example `grids/` or `operators/gradient/`) holds
  helpers used only by the suites in that area, such as
  [`validate_clean`](grids/validate_clean.m) and
  [`gradient_test_grid`](operators/gradient/gradient_test_grid.m). Move a
  helper to `utilities/` when a second area needs it, rather than copying it.
- **A local function** inside the suite file holds a helper used by one
  suite only, such as the grid fixtures in `test_grad2D.m`.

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

## How CI works

The [workflow configuration](../../.github/workflows) defines the jobs, test
commands, and uploaded artifacts. For Octave, the workflow installs Octave,
checks out MOcov at a pinned commit into `.ci-mocov`, applies
[`ci/mocov-otherwise.patch`](ci/mocov-otherwise.patch), and runs the suite
once through the coverage entry point:

```yaml
- name: Run Octave tests with line coverage
  env:
    MOCOV_ROOT: ${{ github.workspace }}/.ci-mocov
  run: >-
    octave --no-gui --quiet --eval
    "addpath('octave/tests/ci');
    run_mole_octave_coverage(getenv('MOCOV_ROOT'));"
```

The test step follows this sequence:

1. `run_mole_octave_coverage` has MOcov copy every current `.m` file under
   `octave/src` to a temporary folder, adding a call that counts each
   executable line.
2. It places those copies, `errors.json`, and a copy of `tests` side by side
   in another temporary folder. `mole_test_setup` looks for `src` next to its
   own folder, so it puts the counting copies on the path.
3. `mole_test_setup` adds current source and helper directories to the path,
   excluding `old_version` and the CI reporting adapters.
4. `mole_test_catalog` discovers the portable suites and obtains their named
   case handles without executing the case bodies.
5. `run_mole_tests` executes each case and records its status, duration, and
   failure details. It prints individual results and a final total, writes
   the JUnit file, and returns its report instead of raising.
6. MOcov writes the coverage file. If any case failed, the entry point then
   raises `MOLETests:Failed`, which gives the Octave process a nonzero exit
   status and fails the CI step. Both reports are written before that error.

MOcov is not part of this repository. The workflow pins commit
`6cb29e52660b95964ee9f955d1fe9ec5234fa40f` and applies the patch, which stops
MOcov from adding its counting call to a bare `otherwise` label. Without the
patch, the call lands in front of the `otherwise` in `validateGrid.m` and runs
as the last statement of the previous `case`, so the label is reported with
that case's hits. Statements inside the `otherwise` branch are counted either
way. When changing the pinned commit, regenerate the patch against it.

Calling `test('run_mole_tests.m')` searches for built-in `%!test` blocks; call
`run_mole_tests()` directly to execute these shared suites. When checking more
than one execution environment, independent jobs allow each to report its own
result.

### Octave line coverage

To produce the coverage report locally, check out the pinned MOcov commit and
apply the patch once, in Bash from the repository root:

```sh
export MOCOV_ROOT="$(mktemp -d)/MOcov"
git clone --no-checkout https://github.com/MOxUnit/MOcov.git "$MOCOV_ROOT"
git -C "$MOCOV_ROOT" checkout --detach 6cb29e52660b95964ee9f955d1fe9ec5234fa40f
git -C "$MOCOV_ROOT" apply "$PWD/octave/tests/ci/mocov-otherwise.patch"
```

Then, in the same shell, run the suite in a new Octave process:

```sh
octave --no-gui --quiet --eval "addpath('octave/tests/ci'); run_mole_octave_coverage(getenv('MOCOV_ROOT'));"
```

`MOCOV_ROOT` is the checkout folder, which contains an inner `MOcov` folder;
the entry point adds the inner folder to the path itself. The command writes
the same two files as CI, described below, and exits with a nonzero status if
any case fails. Use a new Octave process for each coverage run. On Windows,
the run has been checked from Git Bash with GNU Octave 11.3; there the
coverage file writes paths with `\`, for example `grids\makeGrid.m`.

### XML reporting integration

The Octave runner writes JUnit results itself when given a file path, as the
Octave step above does with `test-results/octave-results.xml`. The MATLAB
coverage and JUnit reports come from a separate MATLAB reporting integration
configured through the CI reporting adapters. These adapters require the
reporting environment configured by the workflow and cannot be run directly
in Octave.

The Octave step produces these files under the repository root:

- `test-results/octave-results.xml`: JUnit results, one `testcase` per
  registered case, with status, execution time, and failure details. CI
  uploads it as the `octave-test-results` artifact.
- `code-coverage/octave-coverage.xml`: Cobertura-style line coverage of every
  current `.m` file under `octave/src`, excluding `old_version`. File names
  are relative to `octave/src`, for example `operators/grad3D.m`. CI uploads
  it as the `octave-code-coverage` artifact.

In the coverage file, each `line` element gives a source line number and a hit
count; a positive count means the line ran at least once. The totals include
only the lines MOcov treats as executable. Blank and comment lines, `function`
and `end` lines, `case`, `otherwise`, `else`, and `elseif` labels, and the
continuation lines of a statement split with `...` are not listed. Branch
counts are always zero because only line coverage is measured. The coverage
percentage is informational; no minimum is enforced.

When the MATLAB reporting integration is enabled, it produces these files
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

Selecting `octave/tests/ci/current` for the reporting integration registers all
shared cases through its adapter. The adapter uses the shared catalog, so its
case selection follows the same discovery and exclusion rules as the Octave
runner.

The reporting action's `source-folder` setting controls its coverage scope.
It lists `octave/src/operators`, `octave/src/grids`, and `octave/src/sys` in the
supplied configuration. Update that setting when adding a new top-level source
area that also needs coverage. The standalone reporting entry point obtains
its coverage file list recursively from `mole_test_setup`, excluding
`old_version` directories.

### Reporting files

- [`ci/current/MoleCITest.m`](ci/current/MoleCITest.m) registers and executes the
  shared case functions through the reporting framework. It contains no copies
  of the numerical assertions and does not write reports itself.
- [`ci/run_mole_ci.m`](ci/run_mole_ci.m) is the reporting entry point. In its
  supported reporting environment, it checks registration counts, attaches the
  JUnit and coverage plugins, runs the suite, and calls `assertSuccess` after
  reporting. Use `run_mole_tests` for Octave execution.
- [`ci/run_gradient_ci.m`](ci/run_gradient_ci.m) preserves the previous reporting
  command name by forwarding to `run_mole_ci`. It now covers all current suites,
  despite its older name.
- [`ci/run_mole_octave_coverage.m`](ci/run_mole_octave_coverage.m) is the
  Octave coverage entry point. It runs `run_mole_tests` once under MOcov and
  writes both Octave reports. Its input is the MOcov checkout folder, not the
  inner `MOcov` folder or `mocov.m`.
- [`ci/mocov-otherwise.patch`](ci/mocov-otherwise.patch) is applied to the
  pinned MOcov checkout before the coverage run; Octave does not load it.

The reporting action configures its own reports; it does not call the
standalone `run_mole_ci` function. Both reporting paths use the same adapter and
shared case catalog.

## Add or maintain tests

### Add a case to an existing suite

1. Open the appropriate suite in `errors/`, `grids/`, or `operators/`.
2. Add a local, zero-input function using the form `function testNewBehavior()`.
3. Add `@testNewBehavior` to the suite's `testFunctions` list. A local function
   alone is not registered for execution.
4. Run the affected suite, then run `run_mole_tests()` from the configured
   Octave session.

The current grid, 1D gradient, and 1D divergence group runners count
declarations of the form `function testName()`. Use this naming and declaration
style for cases, and reserve it for registered cases. Give local helpers other
names.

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

Keep 1D stencil accuracy and convergence checks in the 1D suites. The 2D suite
should focus on assembly, axis mapping, mixed periodicity, and its own interface.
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
real test assertions before submitting the suite.** Expand the file header
using the neighboring suites' documentation and license format.

```octave
function [passed, total, testFunctions] = test_feature(runTests)
% PURPOSE
% Test feature behavior.
% SYNTAX
% test_feature()
% [passed, total] = test_feature()
% [~, total, testFunctions] = test_feature(false)
% SPDX-License-Identifier: GPL-3.0-or-later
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
`suiteName_caseName` must be a valid identifier. Setup needed by a case belongs
in the case or its helpers: the all-tests runner and CI adapter invoke case
handles directly, bypassing the suite's normal execution branch. Shared source
and helper paths are configured by `mole_test_setup` before those calls.

New suites are discovered recursively by the all-tests runner; no suite list
needs to be added to the catalog or CI adapter. To include a new suite in a
convenience group such as `run_grid_tests`, update that group's explicit list
and preserve its expected suite location.

### Verify registration and execution

After creating a suite, configure paths again so its folder is available.
Replace the example suite and case names below with your actual names:

```octave
addpath('octave/tests');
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
  `addpath('octave/tests')` before calling it.
- **`MOLETests:Setup`:** confirm that the current source directories, test
  helpers, and error catalog are present. Use `which('grad')`,
  `which('validateGrid')`, or `which('MOLE_errors')` to inspect resolved files.
- **`MOLETests:UnsupportedSuite`:** update the indicated suite to expose the
  three-output `suite(false)` discovery interface.
- **`MOLETests:DuplicateName`:** two `.m` files share a name; the diagnostic
  lists both paths. Keep one copy, moving it to `utilities/` if several test
  areas use it, or rename one of them.
- **`MOLETests:InvalidCase`:** use unique case identifiers; inspect the
  identifier in the diagnostic.
- **`Undefined function` for `mole_test_setup`, `run_test_cases`, or
  `expect_mole_error`:** run `addpath('octave/tests'); mole_test_setup();`
  from the repository root before calling a suite or group runner directly.
- **Missing cases or `MOLETests:CountMismatch`:** inspect the suite's
  `testFunctions` list and confirm `total` matches its length. Check filename
  discovery rules and the new case's catalog key. Discovery errors stop the
  run before normal case execution.
- **XML files are missing:** Octave writes `octave-results.xml` only when
  `run_mole_tests` receives a file path. For the MATLAB `results.xml` and
  `coverage.xml`, check that the separate CI reporting integration is enabled
  and reached its reporting stage. Inspect its discovery/setup diagnostics and
  artifact-upload logs. A report left from an earlier run does not prove that
  the latest run completed.
- **`MOLETests:CoverageSetup` with `MOcov not found`:** set `MOCOV_ROOT` to
  the MOcov checkout folder, the one that contains the inner `MOcov` folder.
- **The `otherwise` line of `validateGrid.m` is listed in the Octave coverage
  file:** the patch is not applied to the checkout in `MOCOV_ROOT`.
- **Missing `errors.json` during an Octave coverage run:** `MOLE_errors` reads
  the file from its own folder, so check the entry point's copy into the
  staged `src/sys` folder.
- **Octave coverage shows zero hits or the wrong files:** start a new Octave
  process from the repository root. During the run, `which('run_mole_tests')`
  must point to the staged copy, and the coverage scope must be `octave/src`
  without `old_version`.
- **Octave JUnit is present but coverage is missing:** MOcov stopped while
  writing its report; inspect the first error in the log. If both files are
  missing, the run stopped before the tests finished, for example in setup or
  discovery.
- **Unexpected coverage scope:** compare the YAML `source-folder` setting with
  the intended current source folders; the standalone reporting runner uses
  the `sourceFiles` field returned by `mole_test_setup` as its source list.

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
