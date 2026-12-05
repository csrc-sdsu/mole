function [passed, total, testFunctions] = test_div(runTests)
% PURPOSE
% Test one-dimensional divergence dispatch and error reporting.
% SYNTAX
% test_div()
% [passed, total] = test_div()
% [~, total, testFunctions] = test_div(false)
% DESCRIPTION
% Exercises periodic and nonperiodic dispatch on grid.bc.isPeriodic,
% optional logger arguments, integration with validateGrid, and the input
% errors div raises before dispatching. Stencil values are checked by
% test_divPeriodic and test_divNonPeriodic, not repeated here.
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
        @testPeriodicDispatch, ...
        @testLoggerForms, ...
        @testValidatedNonperiodicGrid, ...
        @testValidatedPeriodicGrid, ...
        @testInsufficientCells, ...
        @testInvalidOrder, ...
        @testInvalidGrid, ...
        @testMissingGrid};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testNonperiodicDispatch()
    % A nonperiodic flag selects divNonPeriodic at every supported order.
    % m = 17 is the minimum count for k = 8 (2*k + 1), so all orders apply.
    grid = grid_fixture(17, .125, false);
    for k = [2, 4, 6, 8]
        output = evalc('D = div(k, grid);');
        expected = divNonPeriodic(k, grid);
        % Rows: m centers plus two boundary values; columns: m+1 faces.
        assert(isequal(size(D), [19, 18]), sprintf('Unexpected size(D) for k = %d.', k));
        assert(isequal(D, expected), sprintf('div did not return divNonPeriodic for k = %d.', k));
        assert(isempty(output), ['Unexpected divergence output: ' output]);
    end
end

function testPeriodicDispatch()
    % A periodic flag selects divPeriodic at every supported order.
    grid = grid_fixture(17, .125, true);
    for k = [2, 4, 6, 8]
        output = evalc('D = div(k, grid);');
        expected = divPeriodic(k, grid);
        % Periodic faces and centers are both represented once: m by m.
        assert(isequal(size(D), [17, 17]), sprintf('Unexpected size(D) for k = %d.', k));
        assert(isequal(D, expected), sprintf('div did not return divPeriodic for k = %d.', k));
        assert(isempty(output), ['Unexpected divergence output: ' output]);
    end
end

function testLoggerForms()
    % An explicit logger must not change either operator or record errors.
    for isPeriodic = [false, true]
        grid = grid_fixture(17, .125, isPeriodic);
        errors = MOLE_errors();
        defaultOutput = evalc('reference = div(4, grid);');
        explicitOutput = evalc('D = div(4, grid, errors);');
        assert(isequal(D, reference), 'The optional logger must not change the operator.');
        assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
        assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
        assert(isempty(defaultOutput), ['Unexpected divergence output: ' defaultOutput]);
        assert(isempty(explicitOutput), ['Unexpected divergence output: ' explicitOutput]);
    end
end

function testValidatedNonperiodicGrid()
    % validateGrid's default boundary conditions are nonperiodic.
    grid = validateGrid(struct('topology', 'uniform', 'm', 17, 'dx', .125));
    output = evalc('D = div(4, grid);');
    expected = divNonPeriodic(4, grid);
    assert(isequal(size(D), [19, 18]), 'Unexpected value for size(D).');
    assert(isequal(D, expected), 'Unexpected value for D.');
    assert(isempty(output), ['Unexpected divergence output: ' output]);
end

function testValidatedPeriodicGrid()
    % Zero Dirichlet and Neumann coefficients make validateGrid mark the
    % axis periodic, which div must route to divPeriodic.
    bc = struct('dc', zeros(2, 1), 'nc', zeros(2, 1));
    params = struct('topology', 'uniform', 'm', 17, 'dx', .125, 'bc', bc);
    grid = validateGrid(params);
    output = evalc('D = div(4, grid);');
    expected = divPeriodic(4, grid);
    assert(isequal(size(D), [17, 17]), 'Unexpected value for size(D).');
    assert(isequal(D, expected), 'Unexpected value for D.');
    assert(isempty(output), ['Unexpected divergence output: ' output]);
end

function testInsufficientCells()
    % The divergence needs 2*k + 1 cells, one more than the gradient, so
    % m = 2*k is the largest count that must still be rejected.
    grid = grid_fixture(8, .125, false);
    errors = MOLE_errors();
    expect_mole_error(@() div(4, grid, errors), 'MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    % m = 21 satisfies the cell count for k = 10, isolating the order check.
    grid = grid_fixture(21, .125, false);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() div(k, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid flagged as invalid through the supplied logger.
    grid = grid_fixture(17, .125, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() div(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testMissingGrid()
    % No explicit logger can be passed when the required grid is absent.
    expect_mole_error(@() div(4), 'MOLE_ERR_INVALID_ARGS');
end

function grid = grid_fixture(m, dx, isPeriodic)
    % Supply only the fields div reads, isolating it from grid validation.
    grid = struct('m', m, 'dx', dx, 'valid', true, ...
                  'bc', struct('isPeriodic', isPeriodic));
end
