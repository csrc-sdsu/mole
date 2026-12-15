function [passed, total, testFunctions] = test_validateGridInputs(runTests)
% PURPOSE
% Test the input forms validateGrid accepts and rejects.
%
% SYNTAX
% test_validateGridInputs()
% [passed, total] = test_validateGridInputs()
% [~, total, testFunctions] = test_validateGridInputs(false)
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
    testFunctions = { ...
        @testGridOnly, ...
        @testAllowPartial, ...
        @testErrorLogger, ...
        @testInvalidInputTypes};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testGridOnly()
    % Accept validateGrid(grid), the grid struct alone.
    p = struct('topology', 'uniform', 'm', 5, 'dx', .5);
    g = validateGrid(p);
    assert(isequal(g.valid, true), 'Unexpected value for g.valid.');
end

function testAllowPartial()
    % Accept validateGrid(grid, allowPartial).
    p = struct('topology', 'uniform', 'm', 5, 'dx', .5);
    g = validateGrid(p, true);
    assert(isequal(g.valid, true), 'Unexpected value for g.valid.');
end

function testErrorLogger()
    % Accept validateGrid(grid, errorObj), with the logger second.
    p = struct('topology', 'uniform', 'm', 5, 'dx', .5);
    errorObj = MOLE_errors();
    g = validateGrid(p, errorObj);
    assert(isequal(g.valid, true), 'Unexpected value for g.valid.');
end

function testInvalidInputTypes()
    % Reject a number as the second input, a non-logger as the third, and a
    % logger in both positions.
    p = struct('topology', 'uniform', 'm', 5, 'dx', .5);
    errorObj = MOLE_errors();
    expect_mole_error(@() validateGrid(p, 56), 'MOLE_ERR_INVALID_INPUT_TYPE');
    expect_mole_error(@() validateGrid(p, false, true), 'MOLE_ERR_INVALID_INPUT_TYPE');
    expect_mole_error(@() validateGrid(p, errorObj, errorObj), 'MOLE_ERR_INVALID_INPUT_TYPE');
end

