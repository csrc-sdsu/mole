function report = run_boundary_tests(verbose)
% PURPOSE
% Run the boundary condition suites in GNU Octave.
%
% SYNTAX
% run_boundary_tests()
% report = run_boundary_tests()
% report = run_boundary_tests(true)
%
% DESCRIPTION
% report.results contains one entry per suite: name, counts, and captured text.
% report.sources records the dependency files selected by the search path.
% report.passed, total, failed, and ok summarize all cases in these suites.
% verbose defaults to false; true also prints the captured case diagnostics.
%
% Ordinary case failures are returned as counts by the suites. Missing files,
% missing dependencies, count mismatches, and exceptions escaping a suite
% stop this runner at once. The suites in old_version are not run.
% Calling without outputs raises an error after a run containing failed cases;
% callers capturing report must check report.ok themselves.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1
        verbose = false;
    end
    % The boundary condition suites live beside this runner.
    suiteDir = fileparts(mfilename('fullpath'));
    mole_test_setup();
    % The functions under test and the functions the suites call directly.
    dependencies = {'addScalarBC1D', 'addScalarBC1Dlhs', 'addScalarBC1Drhs', ...
                    'addScalarBC2D', 'addScalarBC2Dlhs', 'addScalarBC2Drhs', ...
                    'addScalarBC3D', 'addScalarBC3Dlhs', 'addScalarBC3Drhs', ...
                    'gradNonPeriodic', 'lap', 'lap2D', 'lap3D', 'MOLE_errors', 'validateGrid'};
    % Record resolved files to identify unexpected versions on the search path.
    for i = 1:numel(dependencies)
        report.sources.(dependencies{i}) = which(dependencies{i});
        if isempty(report.sources.(dependencies{i}))
            error('MOLETests:Setup', 'Required function or class %s is not on the path.', ...
                  dependencies{i});
        end
    end
    % This explicit list selects the suites to run; add new boundary
    % condition suites here.
    names = {'test_addScalarBC1D', 'test_addScalarBC2D', 'test_addScalarBC3D'};
    results = struct('name', {}, 'passed', {}, 'total', {}, 'failed', {}, 'output', {});
    for i = 1:numel(names)
        % Require the selected suite file to exist before attempting execution.
        filename = fullfile(suiteDir, [names{i} '.m']);
        if ~isfile(filename)
            error('MOLETests:Setup', 'Missing test file: %s', filename);
        end
        % Count source declarations formatted as "function testName()".
        % This provides the expected number of cases for the count check below.
        planned = numel(regexp(fileread(filename), '(?m)^function test[A-Za-z0-9_]+\(\)\s*$', 'match'));
        % feval calls the suite by name and returns its passed/total counts.
        % evalc stores printed case output in output instead of displaying it.
        output = evalc('[passed, total] = feval(names{i});');
        % Stop if the suite reports zero cases or a different declaration count.
        if total ~= planned || total == 0
            error('MOLETests:CountMismatch', ...
                  'Expected %d cases in %s; the suite executed %d.', planned, names{i}, total);
        end
        % Retain counts and complete console text as one per-suite report entry.
        result = struct('name', names{i}, 'passed', passed, 'total', total, ...
                        'failed', total-passed, 'output', output);
        results(end+1) = result;
        fprintf('%s: %d passed, %d failed (of %d)\n', ...
                result.name, result.passed, result.failed, result.total);
        % The suite summary is always printed; detailed case text is optional.
        if verbose
            fprintf('%s', output);
        end
    end
    % Sum cases across suites; these totals do not count individual assertions.
    report.results = results;
    report.passed = sum([results.passed]);
    report.total = sum([results.total]);
    report.failed = sum([results.failed]);
    report.ok = report.failed == 0;
    fprintf('TOTAL: %d tests; %d passed, %d failed.\n', ...
            report.total, report.passed, report.failed);
    % A call with no output must fail the CLI after all suite summaries print.
    % report = run_boundary_tests(...) returns status for the caller to check.
    if nargout == 0 && ~report.ok
        error('MOLETests:Failed', '%d boundary condition test cases failed.', report.failed);
    end
end
