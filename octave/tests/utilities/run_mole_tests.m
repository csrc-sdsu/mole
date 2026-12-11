function report = run_mole_tests(junitFile)
% PURPOSE
% Run current MOLE test cases in GNU Octave and optionally write JUnit XML.
%
% SYNTAX
% run_mole_tests()
% run_mole_tests('test-results/octave-results.xml')
% report = run_mole_tests()
% report = run_mole_tests(junitFile)
%
% DESCRIPTION
% Recursively discovers suites under tests, excluding old_version and utilities.
% Attempts every discovered case and prints its result. Calling without
% output raises an error after the run when any case fails.
% junitFile is an optional character vector; empty disables XML output.
% Relative paths use the current working directory. Missing parent folders
% are created. The report is written before raising the final test-failure
% exception. Discovery/setup failures occur before a report can be produced.
% Capturing the output requires the caller to check report.ok explicitly.
% report.results holds one entry per case: name, passed, duration in
% seconds, identifier, and message. report.total, passed, failed, and ok
% summarize the run.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Default to console output; validate any requested XML path before setup.
    if nargin < 1
        junitFile = '';
    elseif ~ischar(junitFile) || (~isempty(junitFile) && ~isrow(junitFile))
        error('MOLETests:InvalidInput', 'junitFile must be a character vector.');
    end
    % Discover the mapping of unique case names to zero-input test handles.
    % Setup/discovery exceptions occur outside the per-case catch below.
    cases = mole_test_catalog();
    names = fieldnames(cases);
    % Keep one result per case function, not per assertion or loop iteration.
    report.results = struct('name', {}, 'passed', {}, 'duration', {}, ...
                            'identifier', {}, 'message', {});
    report.passed = 0;
    report.total = numel(names);
    for i = 1:numel(names)
        % Select the handle associated with this catalog field.
        currentTest = cases.(names{i});
        % Begin with a failed result; mark it passed after the call returns.
        result = struct('name', names{i}, 'passed', false, 'duration', 0, ...
                        'identifier', '', 'message', '');
        % Time this case call and the status printing inside the try/catch.
        started = tic;
        try
            % A case passes by returning normally and assertions throw on failure.
            currentTest();
            result.passed = true;
            report.passed = report.passed+1;
            fprintf('%s: passed\n', names{i});
        catch err
            % Retain failure diagnostics and continue with the remaining cases.
            result.identifier = err.identifier;
            result.message = err.message;
            fprintf('%s: failed [%s]\n%s\n', names{i}, err.identifier, err.message);
        end
        % Store elapsed seconds and append the completed result to the report.
        result.duration = toc(started);
        report.results(end+1) = result;
    end
    % Compute the aggregate status after all discovered cases were attempted.
    report.failed = report.total-report.passed;
    report.ok = report.failed == 0;
    fprintf('TOTAL: %d tests; %d passed, %d failed.\n', ...
            report.total, report.passed, report.failed);
    % Export the recorded results before the final test-failure exception,
    % allowing CI to retain a report from a run containing failed cases.
    if ~isempty(junitFile)
        write_mole_junit(report, junitFile);
    end
    % Raise for failed cases when the caller did not request a report.
    % With report = run_mole_tests(...), the caller must check report.ok.
    if nargout == 0 && ~report.ok
        error('MOLETests:Failed', '%d of %d tests failed.', report.failed, report.total);
    end
end
