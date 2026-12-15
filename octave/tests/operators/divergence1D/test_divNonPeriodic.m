function [passed, total, testFunctions] = test_divNonPeriodic(runTests)
% PURPOSE
% Test nonperiodic divergence structure, accuracy, and input errors.
%
% SYNTAX
% test_divNonPeriodic()
% [passed, total] = test_divNonPeriodic()
% [~, total, testFunctions] = test_divNonPeriodic(false)
%
% DESCRIPTION
% Exercises orders 2, 4, 6, and 8. D maps the m+1 face values to the left
% boundary point, the m cell centers, and the right boundary point; both
% boundary rows must be zero. Checks polynomial divergence at every center,
% including the one-sided rows near the boundary. Constant fields are
% tested by test_divNullity.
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
        @testSparseStructure, ...
        @testPolynomialDivergence, ...
        @testLoggerForms, ...
        @testInsufficientCells, ...
        @testInvalidOrder, ...
        @testInvalidGrid};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testSparseStructure()
    % At the minimum m = 2*k + 1 cells, D must be sparse and m+2 by m+1.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        D = divNonPeriodic(k, grid);
        assert(issparse(D), sprintf('D must be sparse for k = %d.', k));
        assert(isequal(size(D), [m+2, m+1]), sprintf('Unexpected size(D) for k = %d.', k));
        % Rows 1 and m+2 (the boundary points) must be zero.
        assert(nnz(D([1, end], :)) == 0, ...
               sprintf('Boundary rows of D must be zero for k = %d.', k));
        % Every cell-center row must have nonzero coefficients.
        assert(all(any(D(2:end-1, :), 2)), ...
               sprintf('A center row of D is empty for k = %d.', k));
    end
end

function testPolynomialDivergence()
    % An order-k divergence is exact for polynomials of degree 1 through k.
    % At m = 2*k + 1 this includes the one-sided rows (k >= 4) at each end.
    for k = [2, 4, 6, 8]
        m = 2*k + 1; dx = 1/m;
        grid = struct('m', m, 'dx', dx, 'valid', true);
        D = divNonPeriodic(k, grid);
        faces = (0:m)'*dx;
        centers = ((1:m)' - .5)*dx;
        for degree = 1:k
            values = faces.^degree;
            % The two zeros are the expected values in the boundary rows.
            expected = [0; degree*centers.^(degree-1); 0];
            difference = norm(D*values - expected, inf);
            tolerance = 256*eps*max(1, norm(D, inf)*norm(values, inf));
            assert(difference <= tolerance, ...
                   sprintf('Degree %d differs by %.3g for k = %d; tolerance %.3g.', ...
                           degree, difference, k, tolerance));
        end
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same D,
    % records no errors, and prints nothing.
    grid = struct('m', 17, 'dx', .125, 'valid', true);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = divNonPeriodic(8, grid);');
    explicitOutput = evalc('D = divNonPeriodic(8, grid, errors);');
    assert(isequal(D, reference), 'The optional logger must not change the operator.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected divergence output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected divergence output: ' explicitOutput]);
end

function testInsufficientCells()
    % m = 2*k is one cell short of the divergence minimum for k = 4.
    grid = struct('m', 8, 'dx', 1, 'valid', true);
    errors = MOLE_errors();
    expect_mole_error(@() divNonPeriodic(4, grid, errors), ...
                      'MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    grid = struct('m', 21, 'dx', 1, 'valid', true);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() divNonPeriodic(k, grid, errors), ...
                          'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid flagged as invalid.
    grid = struct('m', 17, 'dx', .125, 'valid', false);
    errors = MOLE_errors();
    expect_mole_error(@() divNonPeriodic(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end
