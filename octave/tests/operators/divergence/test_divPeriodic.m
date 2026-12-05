function [passed, total, testFunctions] = test_divPeriodic(runTests)
% PURPOSE
% Test periodic divergence dimensions, accuracy, conservation, and errors.
% SYNTAX
% test_divPeriodic()
% [passed, total] = test_divPeriodic()
% [~, total, testFunctions] = test_divPeriodic(false)
% DESCRIPTION
% Exercises orders 2, 4, 6, and 8 on m unique periodic faces, where face j
% lies at (j-1)*dx and center j at (j-1/2)*dx, so center j sits between
% faces j and j+1 and face m+1 wraps around to face 1. Checks the seam
% stencil, convergence against an analytical periodic field, and the
% discrete divergence theorem. Also checks the 2*k + 1 cell minimum that
% divPeriodic enforces itself, since gradPeriodic accepts 2*k cells.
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
        @testSparseMatrixDimensions, ...
        @testConstantDivergence, ...
        @testPeriodicWraparound, ...
        @testConvergence, ...
        @testDiscreteConservation, ...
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

function testSparseMatrixDimensions()
    % Construct sparse square matrices at the accepted minimum cell count.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        D = divPeriodic(k, grid);
        assert(issparse(D), sprintf('D must be sparse for k = %d.', k));
        assert(isequal(size(D), [m, m]), sprintf('Unexpected size(D) for k = %d.', k));
        assert(nnz(D) > 0, sprintf('D has no stencil entries for k = %d.', k));
    end
end

function testConstantDivergence()
    % A constant field has zero divergence at every periodic center.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        D = divPeriodic(k, grid);
        residual = norm(D*ones(m, 1), inf);
        tolerance = 64*eps*max(1, norm(D, inf));
        assert(residual <= tolerance, ...
               sprintf('Constant divergence is %.3g for k = %d; tolerance %.3g.', ...
                       residual, k, tolerance));
    end
end

function testPeriodicWraparound()
    % At second order, center j differences faces j+1 and j; the last
    % center must take its right face from face 1 across the seam.
    m = 8; dx = .25;
    grid = struct('m', m, 'dx', dx, 'valid', true);
    D = divPeriodic(2, grid);
    u = sin((1:m)') + cos(2*(1:m)');
    expected = (circshift(u, -1) - u)/dx;
    difference = norm(D*u - expected, inf);
    tolerance = 64*eps*max(1, norm(D, inf)*norm(u, inf));
    assert(difference <= tolerance, ...
           sprintf('Second-order periodic stencil differs by %.3g; tolerance %.3g.', ...
                   difference, tolerance));
end

function testConvergence()
    % Halving dx must reduce the error by more than 2^(k-1) for order k.
    for k = [2, 4, 6, 8]
        divergenceError = zeros(1, 2);
        for level = 1:2
            m = 32*2^(level-1); dx = 1/m;
            grid = struct('m', m, 'dx', dx, 'valid', true);
            faces = (0:m-1)'*dx;
            centers = ((0:m-1)' + .5)*dx;
            D = divPeriodic(k, grid);
            divergenceError(level) = max(abs(D*sin(2*pi*faces) - 2*pi*cos(2*pi*centers)));
        end
        assert(all(isfinite(divergenceError)), ...
               sprintf('Nonfinite divergence error for k = %d.', k));
        % A zero coarse error would make the ratio check below meaningless.
        assert(divergenceError(1) > 0, sprintf('Coarse error is zero for k = %d.', k));
        assert(divergenceError(2) < divergenceError(1)/2^(k-1), ...
               sprintf('Periodic divergence did not converge at order %d.', k));
    end
end

function testDiscreteConservation()
    % On a closed periodic domain every face flux leaves one cell and enters
    % its neighbor, so each column of D must sum to zero. Then sum(D*u) = 0
    % for any face field u: the discrete divergence theorem with no boundary.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        D = divPeriodic(k, grid);
        columnSums = full(sum(D, 1));
        tolerance = 64*eps*max(1, norm(D, 1));
        assert(norm(columnSums, inf) <= tolerance, ...
               sprintf('Column sums reach %.3g for k = %d; tolerance %.3g.', ...
                       norm(columnSums, inf), k, tolerance));
    end
end

function testLoggerForms()
    % Valid calls accept either logger form and remain quiet.
    grid = struct('m', 17, 'dx', .125, 'valid', true);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = divPeriodic(8, grid);');
    explicitOutput = evalc('D = divPeriodic(8, grid, errors);');
    assert(isequal(D, reference), 'The optional logger must not change the operator.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected divergence output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected divergence output: ' explicitOutput]);
end

function testInsufficientCells()
    % gradPeriodic accepts m = 2*k, so divPeriodic must reject that count
    % itself before reusing the gradient.
    grid = struct('m', 8, 'dx', 1, 'valid', true);
    errors = MOLE_errors();
    expect_mole_error(@() divPeriodic(4, grid, errors), ...
                      'MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    grid = struct('m', 21, 'dx', 1, 'valid', true);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() divPeriodic(k, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid flagged as invalid.
    grid = struct('m', 17, 'dx', .125, 'valid', false);
    errors = MOLE_errors();
    expect_mole_error(@() divPeriodic(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end
