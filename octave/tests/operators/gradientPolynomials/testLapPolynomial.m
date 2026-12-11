function [passed, total, testFunctions] = testLapPolynomial(runTests)
% PURPOSE
% Test that the 1D, 2D, and 3D Laplacians differentiate polynomials exactly.
%
% SYNTAX
% testLapPolynomial()
% [passed, total] = testLapPolynomial()
% [~, total, testFunctions] = testLapPolynomial(false)
%
% DESCRIPTION
% Applies lap, lap2D, and lap3D at orders 2, 4, 6, and 8 to the scalar
% fields x^k, x^k + y^k, and x^k + y^k + z^k on the unit interval, square,
% and cube. A mimetic Laplacian of order k takes the second derivative of
% a degree-k polynomial exactly, so each cell center must match the sum of
% k*(k-1)*x^(k-2) terms up to round-off. Every axis is nonperiodic; the
% zero boundary rows are skipped in 1D and compared with zero in 2D and 3D.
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
    % Register case handles for direct execution and CI discovery.
    testFunctions = { ...
        @testLapOfPolynomial1D, ...
        @testLapOfPolynomial2D, ...
        @testLapOfPolynomial3D};
    total = numel(testFunctions);
    % Discovery returns the case list without constructing operators.
    if ~runTests
        passed = 0;
        return;
    end
    % Configure source paths, then collect the per-case results.
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testLapOfPolynomial1D()
    % Take the second derivative of x^k on [x1, x2] with the 1D lap.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-10;
    x1 = 0;
    x2 = 1;

    for k = ks
        % lap requires at least 2*k + 1 cells; this is that minimum.
        m = 2 * k + 1;
        dx = (x2 - x1) / m;

        % A nonperiodic grid makes lap return the (m+2) x (m+2) operator.
        L = lap(k, polynomial_test_grid(m, dx));

        % sfield: the boundary points and cell centers. L takes its input
        % and returns its values at these same points.
        sfield = [x1, x1+dx/2:dx:x2-dx/2, x2]';

        approx = L * sfield.^k;
        analytic = k * (k-1) * sfield.^(k-2);

        % L is zero at the boundary points, so compare the cell centers only.
        err = approx(2:end-1) - analytic(2:end-1);

        assert(norm(err) < tol, ...
               sprintf('1D polynomial Laplacian failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testLapOfPolynomial2D()
    % Apply lap2D to the scalar field x^k + y^k on the unit square.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-10;
    x1 = 0;
    x2 = 1;
    y1 = 0;
    y2 = 1;

    for k = ks
        % Unequal cell counts and spacings make swapped x/y axes observable.
        m = 2 * k + 1;
        dx = (x2 - x1) / m;
        n = m + 2;
        dy = (y2 - y1) / n;

        % lap2D reads the counts and spacings for both axes from the grid.
        L = lap2D(k, polynomial_test_grid(m, dx, n, dy));

        % Cell-center positions along each axis.
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';

        % Coordinates where L takes and returns values: cell centers plus
        % boundary points, an (m+2) x (n+2) array.
        % meshgrid(Y, X) puts x along the first array dimension, matching the
        % column-major ordering lap2D uses.
        [sfield_y, sfield_x] = meshgrid([y1,centers_y',y2]', [x1,centers_x',x2]');

        % Compute the approximate and analytical solutions.
        approx = L * (sfield_x(:).^k + sfield_y(:).^k);
        analytic = k * (k-1) * sfield_x.^(k-2) + ...
                   k * (k-1) * sfield_y.^(k-2);

        % Use the exact Laplacian only at the cell centers.
        % The operator's boundary rows are zero, so zero the analytic values
        % there too; this also checks that the boundary rows stay zero.
        analytic_int = zeros(m+2, n+2);
        analytic_int(2:end-1, 2:end-1) = analytic(2:end-1, 2:end-1);
        analytic_int = reshape(analytic_int, [], 1);

        err = approx - analytic_int;

        assert(norm(err) < tol, ...
               sprintf('2D polynomial Laplacian failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testLapOfPolynomial3D()
    % Apply lap3D to the scalar field x^k + y^k + z^k on the unit cube.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-10;
    x1 = 0;
    x2 = 1;
    y1 = 0;
    y2 = 1;
    z1 = 0;
    z2 = 1;

    for k = ks
        % Distinct counts and spacings on every axis expose axis-ordering errors.
        m = 2 * k + 1;
        dx = (x2 - x1) / m;
        n = m + 2;
        dy = (y2 - y1) / n;
        o = n + 2;
        dz = (z2 - z1) / o;

        % lap3D reads the counts and spacings for all three axes from the grid.
        L = lap3D(k, polynomial_test_grid(m, dx, n, dy, o, dz));

        % Cell-center positions along each axis.
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';
        centers_z = (z1+dz/2:dz:z2-dz/2)';

        % Coordinates where L takes and returns values: cell centers plus
        % boundary points, an (m+2) x (n+2) x (o+2) array.
        % meshgrid(Y, X, Z) orders the arrays x, y, z, matching the
        % column-major ordering lap3D uses.
        [sfield_y, sfield_x, sfield_z] = meshgrid([y1,centers_y',y2]', ...
                   [x1,centers_x',x2]', [z1,centers_z',z2]');

        % Compute the approximate and analytical solutions.
        approx = L * (sfield_x(:).^k + sfield_y(:).^k + sfield_z(:).^k);
        analytic = k * (k-1) * sfield_x.^(k-2) + ...
                   k * (k-1) * sfield_y.^(k-2) + ...
                   k * (k-1) * sfield_z.^(k-2);

        % Use the exact Laplacian only at the cell centers.
        % The operator's boundary rows are zero, so zero the analytic values
        % there too; this also checks that the boundary rows stay zero.
        analytic_int = zeros(m+2, n+2, o+2);
        analytic_int(2:end-1, 2:end-1, 2:end-1) = analytic(2:end-1, 2:end-1, 2:end-1);
        analytic_int = reshape(analytic_int, [], 1);

        err = approx - analytic_int;

        assert(norm(err) < tol, ...
               sprintf('3D polynomial Laplacian failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end
