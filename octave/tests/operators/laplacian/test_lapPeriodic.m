function [passed, total, testFunctions] = test_lapPeriodic(runTests)
% PURPOSE
% Test periodic Laplacian dimensions, accuracy, symmetry, and errors.
%
% SYNTAX
% test_lapPeriodic()
% [passed, total] = test_lapPeriodic()
% [~, total, testFunctions] = test_lapPeriodic(false)
%
% DESCRIPTION
% Exercises orders 2, 4, 6, and 8 on m cell centers, where center m is next
% to center 1. Checks the wraparound, convergence, the symmetry that comes
% from L = -G'*G, and the 2*k + 1 cell minimum, which lapPeriodic checks
% itself so that a short grid gives a Laplacian error.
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
        @testConstantLaplacian, ...
        @testPeriodicWraparound, ...
        @testConvergence, ...
        @testSymmetry, ...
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
    % At the minimum m = 2*k + 1, L must be sparse, m by m, and nonzero.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        L = lapPeriodic(k, grid);
        assert(issparse(L), sprintf('L must be sparse for k = %d.', k));
        assert(isequal(size(L), [m, m]), sprintf('Unexpected size(L) for k = %d.', k));
        assert(nnz(L) > 0, sprintf('L has no stencil entries for k = %d.', k));
    end
end

function testConstantLaplacian()
    % A constant field has zero second derivative at every periodic center.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        L = lapPeriodic(k, grid);
        residual = norm(L*ones(m, 1), inf);
        tolerance = 64*eps*max(1, norm(L, inf));
        assert(residual <= tolerance, ...
               sprintf('Constant Laplacian is %.3g for k = %d; tolerance %.3g.', ...
                       residual, k, tolerance));
    end
end

function testPeriodicWraparound()
    % At k = 2, center j gives (u(j-1) - 2*u(j) + u(j+1))/dx^2, and the
    % first and last centers use each other as neighbors.
    m = 8; dx = .25;
    grid = struct('m', m, 'dx', dx, 'valid', true);
    L = lapPeriodic(2, grid);
    u = sin((1:m)') + cos(2*(1:m)');
    expected = (circshift(u, 1) - 2*u + circshift(u, -1))/dx^2;
    difference = norm(L*u - expected, inf);
    tolerance = 64*eps*max(1, norm(L, inf)*norm(u, inf));
    assert(difference <= tolerance, ...
           sprintf('Second-order periodic stencil differs by %.3g; tolerance %.3g.', ...
                   difference, tolerance));
end

function testConvergence()
    % Halving dx must reduce the error by more than 2^(k-1) for order k.
    for k = [2, 4, 6, 8]
        laplacianError = zeros(1, 2);
        for level = 1:2
            m = 32*2^(level-1); dx = 1/m;
            grid = struct('m', m, 'dx', dx, 'valid', true);
            centers = ((0:m-1)' + .5)*dx;
            L = lapPeriodic(k, grid);
            % The second derivative of sin(2*pi*x) is -(2*pi)^2*sin(2*pi*x).
            laplacianError(level) = max(abs(L*sin(2*pi*centers) + (2*pi)^2*sin(2*pi*centers)));
        end
        assert(all(isfinite(laplacianError)), ...
               sprintf('Nonfinite Laplacian error for k = %d.', k));
        % A zero coarse error would make the ratio check below meaningless.
        assert(laplacianError(1) > 0, sprintf('Coarse error is zero for k = %d.', k));
        assert(laplacianError(2) < laplacianError(1)/2^(k-1), ...
               sprintf('Periodic Laplacian did not converge at order %d.', k));
    end
end

function testSymmetry()
    % L = D*G with D = -G', so L = -G'*G must equal its own transpose.
    for k = [2, 4, 6, 8]
        m = 2*k + 1;
        grid = struct('m', m, 'dx', 1/m, 'valid', true);
        L = lapPeriodic(k, grid);
        asymmetry = norm(L - L.', inf);
        tolerance = 64*eps*max(1, norm(L, inf));
        assert(asymmetry <= tolerance, ...
               sprintf('L differs from its transpose by %.3g for k = %d; tolerance %.3g.', ...
                       asymmetry, k, tolerance));
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same L,
    % records no errors, and prints nothing.
    grid = struct('m', 17, 'dx', .125, 'valid', true);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = lapPeriodic(8, grid);');
    explicitOutput = evalc('L = lapPeriodic(8, grid, errors);');
    assert(isequal(L, reference), 'The optional logger must not change the operator.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid grid must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected Laplacian output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected Laplacian output: ' explicitOutput]);
end

function testInsufficientCells()
    % divPeriodic would reject m = 2*k with a divergence error, so
    % lapPeriodic must report the Laplacian error before reusing it.
    grid = struct('m', 8, 'dx', 1, 'valid', true);
    errors = MOLE_errors();
    expect_mole_error(@() lapPeriodic(4, grid, errors), ...
                      'MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    grid = struct('m', 21, 'dx', 1, 'valid', true);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() lapPeriodic(k, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testInvalidGrid()
    % Reject a grid flagged as invalid.
    grid = struct('m', 17, 'dx', .125, 'valid', false);
    errors = MOLE_errors();
    expect_mole_error(@() lapPeriodic(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end
