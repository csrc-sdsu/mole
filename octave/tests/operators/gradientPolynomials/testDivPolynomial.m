function [passed, total, testFunctions] = testDivPolynomial(runTests)
% PURPOSE
% Test that the 1D, 2D, and 3D divergences differentiate polynomials exactly.
%
% SYNTAX
% testDivPolynomial()
% [passed, total] = testDivPolynomial()
% [~, total, testFunctions] = testDivPolynomial(false)
%
% DESCRIPTION
% Applies div, div2D, and div3D at orders 2, 4, 6, and 8 to a face field
% whose components are x^k, y^k, and z^k, on the unit interval, square,
% and cube. A mimetic divergence of order k differentiates a degree-k
% polynomial exactly, so each cell center must match the sum of
% k*x^(k-1) terms up to round-off. Every axis is nonperiodic; the zero
% boundary rows are skipped in 1D and compared with zero in 2D and 3D.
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
        @testDivOfPolynomial1D, ...
        @testDivOfPolynomial2D, ...
        @testDivOfPolynomial3D};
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

function testDivOfPolynomial1D()
    % Differentiate x^k on [x1, x2] with the 1D div.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-11;
    x1 = 0;
    x2 = 1;

    for k = ks
        % div requires at least 2*k + 1 cells; this is that minimum.
        m = 2 * k + 1;
        dx = (x2 - x1) / m;

        % A nonperiodic grid makes div return the (m+2) x (m+1) operator.
        D = div(k, polynomial_test_grid(m, dx));

        % vfield: the m+1 faces (nodes), where D takes its input.
        % sfield: boundary points and cell centers, where D returns values.
        sfield = [x1, x1+dx/2:dx:x2-dx/2, x2]';
        vfield = (x1:dx:x2)';

        approx = D * vfield.^k;
        analytic = k * sfield.^(k-1);

        % D is zero at the boundary points, so compare the cell centers only.
        err = approx(2:end-1) - analytic(2:end-1);

        assert(norm(err) < tol, ...
               sprintf('1D polynomial divergence failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testDivOfPolynomial2D()
    % Apply div2D to the face field (x^k, y^k) on the unit square.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-11;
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

        % div2D reads the counts and spacings for both axes from the grid.
        D = div2D(k, polynomial_test_grid(m, dx, n, dy));

        % Face (node) and cell-center positions along each axis.
        nodes_x = (x1:dx:x2)';
        nodes_y = (y1:dy:y2)';
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';

        % Face coordinates of D's input values.
        % meshgrid(Y, X) puts x along the first array dimension, matching the
        % column-major ordering of the x-face and y-face inputs of div2D.
        [~, vfield_x] = meshgrid(centers_y, nodes_x);
        vfield_x = reshape(vfield_x, [], 1);
        [vfield_y, ~] = meshgrid(nodes_y, centers_x);
        vfield_y = reshape(vfield_y, [], 1);

        % Coordinates where D returns values: cell centers plus boundary
        % points, the (m+2) x (n+2) array div2D returns.
        [sfield_y, sfield_x] = meshgrid([y1,centers_y',y2]', [x1,centers_x',x2]');

        % Compute the approximate and analytical solutions.
        % div2D takes all x-face values followed by all y-face values.
        approx = D * [vfield_x; vfield_y].^k;
        analytic = k * sfield_x.^(k-1) + k * sfield_y.^(k-1);

        % Use the exact divergence only at the cell centers.
        % The operator's boundary rows are zero, so zero the analytic values
        % there too; this also checks that the boundary rows stay zero.
        analytic_int = zeros(m+2, n+2);
        analytic_int(2:end-1, 2:end-1) = analytic(2:end-1, 2:end-1);
        analytic_int = reshape(analytic_int, [], 1);

        err = approx - analytic_int;

        assert(norm(err) < tol, ...
               sprintf('2D polynomial divergence failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testDivOfPolynomial3D()
    % Apply div3D to the face field (x^k, y^k, z^k) on the unit cube.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-11;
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

        % div3D reads the counts and spacings for all three axes from the grid.
        D = div3D(k, polynomial_test_grid(m, dx, n, dy, o, dz));

        % Face (node) and cell-center positions along each axis.
        nodes_x = (x1:dx:x2)';
        nodes_y = (y1:dy:y2)';
        nodes_z = (z1:dz:z2)';
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';
        centers_z = (z1+dz/2:dz:z2-dz/2)';

        % Face coordinates of D's input values.
        % meshgrid(Y, X, Z) orders the arrays x, y, z, matching the
        % column-major ordering of the x-, y-, and z-face inputs of div3D.
        [~, vfield_x, ~] = meshgrid(centers_y, nodes_x, centers_z);
        vfield_x = reshape(vfield_x, [], 1);
        [vfield_y, ~, ~] = meshgrid(nodes_y, centers_x, centers_z);
        vfield_y = reshape(vfield_y, [], 1);
        [~, ~, vfield_z] = meshgrid(centers_y, centers_x, nodes_z);
        vfield_z = reshape(vfield_z, [], 1);

        % Coordinates where D returns values: cell centers plus boundary
        % points, the (m+2) x (n+2) x (o+2) array div3D returns.
        [sfield_y, sfield_x, sfield_z] = meshgrid([y1,centers_y',y2]', ...
                   [x1,centers_x',x2]', [z1,centers_z',z2]');

        % Compute the approximate and analytical solutions.
        % div3D takes the x-face, then y-face, then z-face values.
        approx = D * [vfield_x; vfield_y; vfield_z].^k;
        analytic = k * sfield_x.^(k-1) + k * sfield_y.^(k-1) + ...
                   k * sfield_z.^(k-1);

        % Use the exact divergence only at the cell centers.
        % The operator's boundary rows are zero, so zero the analytic values
        % there too; this also checks that the boundary rows stay zero.
        analytic_int = zeros(m+2, n+2, o+2);
        analytic_int(2:end-1, 2:end-1, 2:end-1) = analytic(2:end-1, 2:end-1, 2:end-1);
        analytic_int = reshape(analytic_int, [], 1);

        err = approx - analytic_int;

        assert(norm(err) < tol, ...
               sprintf('3D polynomial divergence failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end
