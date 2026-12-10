function [passed, total, testFunctions] = test_lap(runTests)
% PURPOSE
% Test that lap returns the periodic or nonperiodic Laplacian and reports
% input errors.
% SYNTAX
% test_lap()
% [passed, total] = test_lap()
% [~, total, testFunctions] = test_lap(false)
% DESCRIPTION
% Checks that lap returns lapPeriodic or lapNonPeriodic based on
% grid.bc.isPeriodic, with and without an error object, for grids built by
% hand and by validateGrid, and the input errors lap reports itself. The
% operator values are tested by test_lapPeriodic and test_lapNonPeriodic.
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
    % A nonperiodic flag selects lapNonPeriodic at every supported order.
    % m = 17 is the minimum count for k = 8 (2*k + 1), so all orders apply.
    grid = grid_fixture(17, .125, false);
    for k = [2, 4, 6, 8]
        output = evalc('L = lap(k, grid);');
        expected = lapNonPeriodic(k, grid);
        % Rows and columns: m centers plus the two boundary values.
        assert(isequal(size(L), [19, 19]), sprintf('Unexpected size(L) for k = %d.', k));
        assert(isequal(L, expected), sprintf('lap did not return lapNonPeriodic for k = %d.', k));
        assert(isempty(output), ['Unexpected Laplacian output: ' output]);
    end
end

function testPeriodicDispatch()
    % A periodic flag selects lapPeriodic at every supported order.
    grid = grid_fixture(17, .125, true);
    for k = [2, 4, 6, 8]
        output = evalc('L = lap(k, grid);');
        expected = lapPeriodic(k, grid);
        % A periodic grid has only its m cell centers, so L is m by m.
        assert(isequal(size(L), [17, 17]), sprintf('Unexpected size(L) for k = %d.', k));
        assert(isequal(L, expected), sprintf('lap did not return lapPeriodic for k = %d.', k));
        assert(isempty(output), ['Unexpected Laplacian output: ' output]);
    end
end

function testLoggerForms()
    % For both grids, a call with an error object returns the same operator
    % as a call without one, records no errors, and prints nothing.
    for isPeriodic = [false, true]
        grid = grid_fixture(17, .125, isPeriodic);
        errors = MOLE_errors();
        defaultOutput = evalc('reference = lap(4, grid);');
        explicitOutput = evalc('L = lap(4, grid, errors);');
        assert(isequal(L, reference), 'The optional logger must not change the operator.');
        assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
        assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
        assert(isempty(defaultOutput), ['Unexpected Laplacian output: ' defaultOutput]);
        assert(isempty(explicitOutput), ['Unexpected Laplacian output: ' explicitOutput]);
    end
end

function testValidatedNonperiodicGrid()
    % validateGrid's default boundary conditions are nonperiodic.
    grid = validateGrid(struct('topology', 'uniform', 'm', 17, 'dx', .125));
    output = evalc('L = lap(4, grid);');
    expected = lapNonPeriodic(4, grid);
    assert(isequal(size(L), [19, 19]), 'Unexpected value for size(L).');
    assert(isequal(L, expected), 'Unexpected value for L.');
    assert(isempty(output), ['Unexpected Laplacian output: ' output]);
end

function testValidatedPeriodicGrid()
    % Zero Dirichlet and Neumann coefficients make validateGrid mark the
    % grid periodic, so lap must return lapPeriodic.
    bc = struct('dc', zeros(2, 1), 'nc', zeros(2, 1));
    params = struct('topology', 'uniform', 'm', 17, 'dx', .125, 'bc', bc);
    grid = validateGrid(params);
    output = evalc('L = lap(4, grid);');
    expected = lapPeriodic(4, grid);
    assert(isequal(size(L), [17, 17]), 'Unexpected value for size(L).');
    assert(isequal(L, expected), 'Unexpected value for L.');
    assert(isempty(output), ['Unexpected Laplacian output: ' output]);
end

function testInsufficientCells()
    % The Laplacian needs 2*k + 1 cells. m = 2*k is enough for the gradient,
    % and the divergence would reject it with its own error, so lap must
    % report the Laplacian error itself.
    for isPeriodic = [false, true]
        grid = grid_fixture(8, .125, isPeriodic);
        errors = MOLE_errors();
        expect_mole_error(@() lap(4, grid, errors), 'MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', errors);
    end
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    % m = 21 satisfies the cell count for k = 10, isolating the order check.
    grid = grid_fixture(21, .125, false);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() lap(k, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid with valid = false and record it in the error object.
    grid = grid_fixture(17, .125, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() lap(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testMissingGrid()
    % Without a grid no error object can be passed, so only the ID is checked.
    expect_mole_error(@() lap(4), 'MOLE_ERR_INVALID_ARGS');
end

function grid = grid_fixture(m, dx, isPeriodic)
    % Only the fields lap needs, so these tests do not depend on validateGrid.
    grid = struct('m', m, 'dx', dx, 'valid', true, ...
                  'bc', struct('isPeriodic', isPeriodic));
end
