function [passed, total] = run_test_cases(testFunctions, raiseOnFailure)
% PURPOSE
% Run a suite's registered case functions and report every result.
%
% SYNTAX
% [passed, total] = run_test_cases(testFunctions)
% [passed, total] = run_test_cases(testFunctions, raiseOnFailure)
%
% DESCRIPTION
% testFunctions  : Cell array of zero-input function handles, one per case.
% raiseOnFailure : Optional logical scalar, false by default. When true,
%                  raises MOLETests:Failed after the summary if any case
%                  failed.
%
% Every case is attempted. A case passes by returning normally; any
% exception marks it failed, prints its identifier and message, and
% execution continues with the next case. Prints one line per case and a
% final summary, then returns the passed and total case counts.
%
% Suites pass nargout == 0 as raiseOnFailure, so a command-line call fails
% while a caller requesting [passed, total] checks the counts itself.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 2
        raiseOnFailure = false;
    elseif ~islogical(raiseOnFailure) || ~isscalar(raiseOnFailure)
        error('MOLETests:InvalidInput', 'raiseOnFailure must be a logical scalar.');
    end
    % Validate before running so a malformed list is not reported as failures.
    if ~iscell(testFunctions) || ...
            ~all(cellfun(@(f) isa(f, 'function_handle'), testFunctions))
        error('MOLETests:InvalidInput', ...
              'testFunctions must be a cell array of function handles.');
    end
    passed = 0;
    total = numel(testFunctions);
    for index = 1:total
        currentTest = testFunctions{index};
        testName = func2str(currentTest);
        try
            currentTest();
            passed = passed + 1;
            fprintf('%s: passed\n', testName);
        catch err
            % Record the failure and continue with the remaining cases.
            fprintf('%s: failed [%s]\n%s\n', testName, err.identifier, err.message);
        end
    end
    fprintf('Passed %d of %d tests.\n', passed, total);
    if raiseOnFailure && passed ~= total
        error('MOLETests:Failed', '%d of %d tests failed.', total - passed, total);
    end
end
