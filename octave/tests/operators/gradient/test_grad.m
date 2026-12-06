function [passed, total, testFunctions] = test_grad(runTests)
% PURPOSE
% Test that grad returns the periodic or nonperiodic gradient and reports
% input errors.
% SYNTAX
% test_grad()
% [passed, total] = test_grad()
% [~, total, testFunctions] = test_grad(false)
% DESCRIPTION
% Checks that grad returns gradPeriodic or gradNonPeriodic based on
% grid.bc.isPeriodic, with and without an error object, for grids built by
% hand and by validateGrid. Also checks the errors for an invalid order of
% accuracy, too few cells, and an invalid grid.
% Runs named cases in MATLAB or GNU Octave and reports every result.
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
        @testNonperiodicDispatch, ...
        @testExplicitLogger, ...
        @testPeriodicDispatch, ...
        @testExplicitPeriodicLogger, ...
        @testValidatedNonperiodicGrid, ...
        @testOddOrder, ...
        @testUnsupportedEvenOrder, ...
        @testInsufficientCells, ...
        @testInvalidGrid, ...
        @testValidatedPeriodicGrid};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testNonperiodicDispatch()
    % A nonperiodic grid makes grad return gradNonPeriodic at every order.
    grid = gradient_test_grid(17, .125, false);
    for k = [2, 4, 6, 8]
        output = evalc('G = grad(k, grid);');
        expected = gradNonPeriodic(k, grid);
        assert(isequal(size(G), [18, 19]), 'Unexpected value for size(G).');
        assert(isequal(G, expected), 'Unexpected value for G.');
        assert(isempty(output), ['Unexpected gradient output: ' output]);
    end
end

function testExplicitLogger()
    % With an error object and a valid grid, grad records no errors and
    % prints nothing.
    grid = gradient_test_grid(17, .125, false);
    errors = MOLE_errors();
    output = evalc('G = grad(4, grid, errors);');
    assert(isequal(size(G), [18, 19]), 'Unexpected value for size(G).');
    assert(isequal(errors.getNumErrors(), 0), 'Unexpected value for errors.getNumErrors().');
    assert(isequal(errors.haveErrors(), false), 'Unexpected value for errors.haveErrors().');
    assert(isempty(output), ['Unexpected gradient output: ' output]);
end

function testPeriodicDispatch()
    % A periodic grid makes grad return gradPeriodic at every order.
    grid = gradient_test_grid(17, .125, true);
    for k = [2, 4, 6, 8]
        output = evalc('G = grad(k, grid);');
        expected = gradPeriodic(k, grid);
        assert(isequal(size(G), [17, 17]), 'Unexpected value for size(G).');
        assert(isequal(G, expected), 'Unexpected value for G.');
        assert(isempty(output), ['Unexpected gradient output: ' output]);
    end
end

function testExplicitPeriodicLogger()
    % With an error object and a periodic grid, grad returns gradPeriodic,
    % records no errors, and prints nothing.
    grid = gradient_test_grid(17, .125, true);
    errors = MOLE_errors();
    output = evalc('G = grad(4, grid, errors);');
    expected = gradPeriodic(4, grid);
    assert(isequal(G, expected), 'Unexpected value for G.');
    assert(isequal(errors.getNumErrors(), 0), 'Unexpected value for errors.getNumErrors().');
    assert(isequal(errors.haveErrors(), false), 'Unexpected value for errors.haveErrors().');
    assert(isempty(output), ['Unexpected gradient output: ' output]);
end

function testValidatedNonperiodicGrid()
    % Accept a default nonperiodic grid returned by validateGrid.
    grid = validateGrid(struct('topology', 'uniform', 'm', 17, 'dx', .125));
    output = evalc('G = grad(4, grid);');
    expected = gradNonPeriodic(4, grid);
    assert(isequal(size(G), [18, 19]), 'Unexpected value for size(G).');
    assert(isequal(G, expected), 'Unexpected value for G.');
    assert(isempty(output), ['Unexpected gradient output: ' output]);
end

function testOddOrder()
    % Reject an odd order of accuracy and record it in the error object.
    grid = gradient_test_grid(17, .125, false);
    errors = MOLE_errors();
    expect_mole_error(@() grad(3, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testUnsupportedEvenOrder()
    % Reject k = 10, an even order of accuracy that is not implemented.
    grid = gradient_test_grid(21, .125, false);
    errors = MOLE_errors();
    expect_mole_error(@() grad(10, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testInsufficientCells()
    % Reject m = 7 for k = 4: the gradient needs at least 2*k = 8 cells.
    grid = gradient_test_grid(7, .125, false);
    errors = MOLE_errors();
    expect_mole_error(@() grad(4, grid, errors), 'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
end

function testInvalidGrid()
    % Reject a grid with valid = false and record it in the error object.
    grid = gradient_test_grid(17, .125, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() grad(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testValidatedPeriodicGrid()
    % All-zero dc and nc coefficients make validateGrid mark the grid
    % periodic, so grad must return gradPeriodic.
    bc = struct('dc', zeros(2, 1), 'nc', zeros(2, 1));
    params = struct('topology', 'uniform', 'm', 17, 'dx', .125, 'bc', bc);
    grid = validateGrid(params);
    output = evalc('G = grad(4, grid);');
    expected = gradPeriodic(4, grid);
    assert(isequal(size(G), [17, 17]), 'Unexpected value for size(G).');
    assert(isequal(G, expected), 'Unexpected value for G.');
    assert(isempty(output), ['Unexpected gradient output: ' output]);
end
