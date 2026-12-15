function [passed, total, testFunctions] = test_lapNonPeriodic(runTests)
% PURPOSE
% Test nonperiodic Laplacian structure, accuracy, and input errors.
%
% SYNTAX
% test_lapNonPeriodic()
% [passed, total] = test_lapNonPeriodic()
% [~, total, testFunctions] = test_lapNonPeriodic(false)
%
% DESCRIPTION
% Exercises orders 2, 4, 6, and 8. L maps the left boundary value, the m
% cell centers, and the right boundary value to the same m+2 points; both
% boundary rows must be zero. Checks polynomial second derivatives at every
% center, including the one-sided rows near the boundary. Constant fields
% are tested by test_lapNullity.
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
        @testPolynomialLaplacian, ...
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
    % At the minimum m = 2*k + 1 cells, L must be sparse and m+2 by m+2.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        L = lapNonPeriodic(k, grid);
        assert(issparse(L), sprintf('L must be sparse for k = %d.', k));
        assert(isequal(size(L), [m+2, m+2]), sprintf('Unexpected size(L) for k = %d.', k));
        % Rows 1 and m+2 (the boundary points) must be zero.
        assert(nnz(L([1, end], :)) == 0, ...
               sprintf('Boundary rows of L must be zero for k = %d.', k));
        % Every cell-center row must have nonzero coefficients.
        assert(all(any(L(2:end-1, :), 2)), ...
               sprintf('A center row of L is empty for k = %d.', k));
    end
end

function testPolynomialLaplacian()
    % The gradient and divergence of order k are exact for polynomials up to
    % degree k, so L is too: x^d gives d*(d-1)*x^(d-2) for d = 1 to k. At
    % m = 2*k + 1 this includes the one-sided rows (k >= 4) at each end.
    for k = [2, 4, 6, 8]
        m = 2*k + 1; dx = 1/m;
        grid = struct('m', m, 'dx', dx, 'valid', true);
        L = lapNonPeriodic(k, grid);
        centers = ((1:m)' - .5)*dx;
        points = [0; centers; 1];  % left boundary, cell centers, right boundary
        for degree = 1:k
            values = points.^degree;
            % The two zeros are the expected values in the boundary rows.
            expected = [0; degree*(degree-1)*centers.^(degree-2); 0];
            difference = norm(L*values - expected, inf);
            tolerance = 256*eps*max(1, norm(L, inf)*norm(values, inf));
            assert(difference <= tolerance, ...
                   sprintf('Degree %d differs by %.3g for k = %d; tolerance %.3g.', ...
                           degree, difference, k, tolerance));
        end
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same L,
    % records no errors, and prints nothing.
    grid = struct('m', 17, 'dx', .125, 'valid', true);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = lapNonPeriodic(8, grid);');
    explicitOutput = evalc('L = lapNonPeriodic(8, grid, errors);');
    assert(isequal(L, reference), 'The optional logger must not change the operator.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected Laplacian output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected Laplacian output: ' explicitOutput]);
end

function testInsufficientCells()
    % m = 2*k is one cell short of the Laplacian minimum for k = 4.
    grid = struct('m', 8, 'dx', 1, 'valid', true);
    errors = MOLE_errors();
    expect_mole_error(@() lapNonPeriodic(4, grid, errors), ...
                      'MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    grid = struct('m', 21, 'dx', 1, 'valid', true);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() lapNonPeriodic(k, grid, errors), ...
                          'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid flagged as invalid.
    grid = struct('m', 17, 'dx', .125, 'valid', false);
    errors = MOLE_errors();
    expect_mole_error(@() lapNonPeriodic(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end
