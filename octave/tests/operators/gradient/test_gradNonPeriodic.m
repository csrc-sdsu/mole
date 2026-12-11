function [passed, total, testFunctions] = test_gradNonPeriodic(runTests)
% PURPOSE
% Test nonperiodic gradient dimensions, accuracy, and input errors.
%
% SYNTAX
% test_gradNonPeriodic()
% [passed, total] = test_gradNonPeriodic()
% [~, total, testFunctions] = test_gradNonPeriodic(false)
%
% DESCRIPTION
% Exercises orders 2, 4, 6, and 8. G takes m+2 values (the m cell centers
% with a boundary value at each end) and returns the derivative at the m+1
% faces. Checks polynomial derivatives at the boundary and interior faces.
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
        @testSparseMatrixDimensions, ...
        @testConstantDerivative, ...
        @testPolynomialDerivatives, ...
        @testConvergence, ...
        @testLoggerForms, ...
        @testInsufficientCells, ...
        @testOddOrder, ...
        @testUnsupportedEvenOrder, ...
        @testOrderBelowTwo, ...
        @testInvalidGrid};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testSparseMatrixDimensions()
    % At the minimum m = 2*k, G must be sparse, m+1 by m+2, and nonzero.
    for k = [2, 4, 6, 8]
        m = 2*k;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        output = evalc('G = gradNonPeriodic(k, grid);');
        assert(issparse(G));
        assert(isequal(size(G), [m+1, m+2]), 'Unexpected value for size(G).');
        assert(nnz(G) > 0);
    end
end

function testConstantDerivative()
    % The derivative of a constant is zero at every face, boundaries included.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', .125, 'valid', true);
        output = evalc('G = gradNonPeriodic(k, grid);');
        tolerance = 64*eps*max(1, norm(G, inf));
        assert_gradient_close(G*ones(m+2, 1), zeros(m+1, 1), tolerance);
    end
end

function testPolynomialDerivatives()
    % An order-k gradient is exact for polynomials of degree 1 through k.
    for k = [2, 4, 6, 8]
        m = 2*k; dx = 1/m;
        grid = struct('m', m, 'dx', dx, 'valid', true);
        centers = [0; ((1:m)' - .5)*dx; m*dx];
        nodes = (0:m)'*dx;
        output = evalc('G = gradNonPeriodic(k, grid);');
        for degree = 1:k
            values = centers.^degree;
            expected = degree*nodes.^(degree-1);
            tolerance = 256*eps*max(1, norm(G, inf)*norm(values, inf));
            assert_gradient_close(G*values, expected, tolerance);
        end
    end
end

function testConvergence()
    % Halving dx must reduce the largest error over all faces, boundary
    % faces included, by more than a factor of 2^(k-1).
    for k = [2, 4, 6, 8]
        derivativeError = zeros(1, 2);
        for level = 1:2
            m = 32*2^(level-1); dx = 1/m;
            grid = struct('m', m, 'dx', dx, 'valid', true);
            centers = [0; ((1:m)' - .5)*dx; m*dx];
            nodes = (0:m)'*dx;
            output = evalc('G = gradNonPeriodic(k, grid);');
            derivativeError(level) = max(abs(G*sin(2*pi*centers) - 2*pi*cos(2*pi*nodes)));
        end
        assert(all(isfinite(derivativeError)));
        assert(derivativeError(1) > 0);
        assert(derivativeError(2) < derivativeError(1)/2^(k-1), ...
               sprintf('Nonperiodic gradient did not converge at order %d.', k));
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same G,
    % records no errors, and prints nothing.
    grid = struct('m', 17, 'dx', .125, 'valid', true);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = gradNonPeriodic(8, grid);');
    explicitOutput = evalc('G = gradNonPeriodic(8, grid, errors);');
    assert(isequal(G, reference), 'Unexpected value for G.');
    assert(isequal(errors.getNumErrors(), 0), 'Unexpected value for errors.getNumErrors().');
    assert(isequal(errors.haveErrors(), false), 'Unexpected value for errors.haveErrors().');
    assert(isempty(defaultOutput), ['Unexpected gradient output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected gradient output: ' explicitOutput]);
end

function testInsufficientCells()
    % Reject m = 7 for k = 4: the gradient needs at least 2*k = 8 cells.
    errors = MOLE_errors();
    grid = struct('m', 7, 'dx', 1, 'valid', true);
    expect_mole_error(@() gradNonPeriodic(4, grid, errors), 'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
end

function testOddOrder()
    % Reject an odd accuracy order.
    errors = MOLE_errors();
    grid = struct('m', 16, 'dx', 1, 'valid', true);
    expect_mole_error(@() gradNonPeriodic(3, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testUnsupportedEvenOrder()
    % Reject an unimplemented even accuracy order.
    errors = MOLE_errors();
    grid = struct('m', 21, 'dx', 1, 'valid', true);
    expect_mole_error(@() gradNonPeriodic(10, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testOrderBelowTwo()
    % Reject an accuracy order below two.
    errors = MOLE_errors();
    grid = struct('m', 16, 'dx', 1, 'valid', true);
    expect_mole_error(@() gradNonPeriodic(0, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testInvalidGrid()
    % Reject a grid flagged as invalid.
    grid = grid_fixture1D(17, .125, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() gradNonPeriodic(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end
