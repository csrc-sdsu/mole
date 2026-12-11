function report = run_grid_tests(verbose)
% PURPOSE
% Run the grid validation and construction suites in GNU Octave.
%
% SYNTAX
% run_grid_tests()
% report = run_grid_tests()
% report = run_grid_tests(true)   % also display individual case results
%
% DESCRIPTION
% Checks that MOLE_errors, validateGrid, and makeGrid load before running
% the suites. A suite whose dependency cannot be loaded, or whose run fails
% inside the test infrastructure, is counted as blocked rather than failed.
% report.preflight records dependency checks and report.sources the
% resolved implementation files. Calling without an output raises
% MOLETests:Incomplete if any case fails or is blocked.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1
        verbose = false;
    end
    % The grid suites live beside this runner.
    suiteDir = fileparts(mfilename('fullpath'));
    mole_test_setup();
    % Check each dependency once and record the file that was resolved.
    report.preflight.MOLE_errors = check_logger();
    report.preflight.validateGrid = check_function('validateGrid');
    report.preflight.makeGrid = check_function('makeGrid');
    report.sources.validateGrid = report.preflight.validateGrid.path;
    report.sources.makeGrid = report.preflight.makeGrid.path;
    report.sources.MOLE_errors = report.preflight.MOLE_errors.path;

    % Report failed dependency checks before any suite output.
    labels = {'MOLE_errors', 'validateGrid', 'makeGrid'};
    for i = 1:numel(labels)
        status = report.preflight.(labels{i});
        if ~status.ok
            fprintf('BLOCKED %s: %s\n', labels{i}, status.reason);
        end
    end

    % This explicit list selects the grid suites in this folder.
    names = {'test_grid1D', 'test_grid2D', 'test_grid3D', ...
         'test_grid_inferred', 'test_makeGrid', 'testMakeGrid', 'testValidateGridInputs'};
    results = struct('name', {}, 'total', {}, 'passed', {}, 'failed', {}, ...
                     'blocked', {}, 'reason', {}, 'details', {});
    for i = 1:numel(names)
        file = fullfile(suiteDir, [names{i} '.m']);
        % Count declarations of the form "function testName()". A blocked
        % suite cannot report its own count, so this is the expected total.
        planned = numel(regexp(fileread(file), '(?m)^function test[A-Za-z0-9_]+\(\)\s*$', 'match'));
        if planned == 0
            error('MOLETests:NoTests', 'No test functions were found in %s.', names{i});
        end
        result = struct('name', names{i}, 'total', planned, 'passed', 0, ...
                        'failed', 0, 'blocked', 0, 'reason', '', 'details', '');
        % Every suite needs MOLE_errors and validateGrid; only the makeGrid
        % suites also need makeGrid.
        reasons = {};
        if ~report.preflight.MOLE_errors.ok
            reasons{end+1} = ['MOLE_errors: ' report.preflight.MOLE_errors.reason];
        end
        if ~report.preflight.validateGrid.ok
            reasons{end+1} = ['validateGrid: ' report.preflight.validateGrid.reason];
        end
        if any(strcmp(names{i}, {'test_makeGrid', 'testMakeGrid'})) && ~report.preflight.makeGrid.ok
            reasons{end+1} = ['makeGrid: ' report.preflight.makeGrid.reason];
        end
        if ~isempty(reasons)
            result.blocked = planned;
            result.reason = strjoin(reasons, ' | ');
        else
            % Ordinary case failures come back as counts. An exception here
            % means the suite itself could not run, so its cases are blocked.
            try
                result.details = evalc('[passed, total] = feval(names{i});');
                if total ~= planned
                    error('MOLETests:CountMismatch', 'Expected %d cases in %s; the suite executed %d.', planned, names{i}, total);
                end
                result.passed = passed;
                result.failed = total - passed;
            catch err
                result.blocked = planned;
                result.reason = ['Test infrastructure: ' err.message];
            end
        end
        results(end+1) = result;
        fprintf('%s: %d passed, %d failed, %d blocked (of %d)\n', ...
                result.name, result.passed, result.failed, result.blocked, result.total);
        if verbose && ~isempty(result.details)
            fprintf('%s', result.details);
        end
        if verbose && ~isempty(result.reason)
            fprintf('%s\n', result.reason);
        end
    end
    % Sum cases across suites; these totals do not count individual assertions.
    report.results = results;
    report.total = sum([results.total]);
    report.passed = sum([results.passed]);
    report.failed = sum([results.failed]);
    report.blocked = sum([results.blocked]);
    report.ok = report.failed == 0 && report.blocked == 0;
    fprintf('TOTAL: %d tests; %d passed, %d failed, %d blocked.\n', ...
            report.total, report.passed, report.failed, report.blocked);
    % A call with no output must fail the CLI after all suite summaries print.
    if nargout == 0 && ~report.ok
        error('MOLETests:Incomplete', '%d tests failed and %d tests were blocked. See the report above.', report.failed, report.blocked);
    end
end

function status = check_function(name)
    % A function loads if it is on the path and its file parses; nargin
    % parses the file without calling it.
    status = struct('ok', false, 'reason', '', 'path', '');
    try
        status.path = which(name);
        nargin(name);
        status.ok = true;
    catch err
        status.reason = err.message;
    end
end

function status = check_logger()
    % The grid suites rely on the logger's counts, so check that logging one
    % error prints a report and updates both counts, not just that it loads.
    status = struct('ok', false, 'reason', '', 'path', '');
    try
        status.path = which('MOLE_errors');
        probe = MOLE_errors();
        assert(isequal(probe.getNumErrors(), 0), 'A new logger must have zero errors.');
        output = evalc('probe.log_error(''MOLE_ERR_INVALID_GRID_SPACING'',''test preflight'',false,''dx = -1'');');
        assert(~isempty(output));
        assert(isequal(probe.getNumErrors(), 1), 'Logging must increment the error count.');
        assert(isequal(probe.haveErrors(), true), 'Logging must set the recorded-error status.');
        status.ok = true;
    catch err
        status.reason = err.message;
    end
end
