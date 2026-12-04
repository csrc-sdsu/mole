function [passed, total, testFunctions] = testGradPolynomial(runTests)
% PURPOSE
% Test that the 1D, 2D, and 3D gradients differentiate polynomials exactly.
%
% SYNTAX
% testGradPolynomial()
% [passed, total] = testGradPolynomial()
% [~, total, testFunctions] = testGradPolynomial(false)
%
% DESCRIPTION
% Applies grad, grad2D, and grad3D at orders 2, 4, 6, and 8 to x^k, summed
% over every axis in 2D and 3D, on the unit interval, square, and cube.
% A mimetic operator of order k differentiates a degree-k polynomial
% exactly, so each result must match k*x^(k-1) at the faces up to
% round-off. Every axis is nonperiodic, so the scalar field includes the
% boundary values. One-dimensional convergence and lower-degree
% polynomials are covered by test_gradNonPeriodic.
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
        @testGradOfPolynomial1D, ...
        @testGradOfPolynomial2D, ...
        @testGradOfPolynomial3D};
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

function testGradOfPolynomial1D()
    % Differentiate x^k on [x1, x2] through the 1D grad dispatcher.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-11;
    x1 = 0;
    x2 = 1;

    for k = ks
        % grad requires at least 2*k cells; 2*k + 1 meets that minimum.
        m = 2 * k + 1;
        dx = (x2-x1) / m;

        % A nonperiodic grid makes grad return the (m+1) x (m+2) operator.
        G = grad(k, grid_fixture(m, dx));

        % The scalar field holds both boundary values around the m cell
        % centers; the vector field holds the m+1 face (node) positions.
        sfield = [x1, x1+dx/2:dx:x2-dx/2, x2]';
        vfield = (x1:dx:x2)';

        approx = G * sfield.^k;
        analytic = k * vfield.^(k-1);

        err = approx - analytic;

        assert(norm(err) < tol, ...
               sprintf('1D polynomial gradient failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testGradOfPolynomial2D()
    % Differentiate x^k + y^k on the unit square through grad2D.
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

        % grad2D reads the counts and spacings for both axes from the grid.
        G = grad2D(k, grid_fixture(m, dx, n, dy));

        % staggered grid components
        nodes_x = (x1:dx:x2)';
        nodes_y = (y1:dy:y2)';
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';

        % set up vector field
        % meshgrid(Y, X) puts x along the first array dimension, matching the
        % column-major ordering of the x-face and y-face blocks of grad2D.
        [~, vfield_x] = meshgrid(centers_y, nodes_x);
        vfield_x = reshape(vfield_x, [], 1);
        [vfield_y, ~] = meshgrid(nodes_y, centers_x);
        vfield_y = reshape(vfield_y, [], 1);

        % set up scalar field
        % Each nonperiodic axis carries its two boundary values, giving the
        % (m+2) x (n+2) input that grad2D expects.
        [sfield_y, sfield_x] = meshgrid([y1,centers_y',y2]', [x1,centers_x',x2]');
        sfield_x = reshape(sfield_x, [], 1);
        sfield_y = reshape(sfield_y, [], 1);

        % compute approximate and analytical solutions
        % grad2D returns all x-face derivatives followed by all y-face ones.
        approx = G * (sfield_x.^k + sfield_y.^k);
        analytic_x = k * vfield_x.^(k-1);
        analytic_y = k * vfield_y.^(k-1);
        analytic_combined = [analytic_x; analytic_y];

        err = approx - analytic_combined;

        assert(norm(err) < tol, ...
               sprintf('2D polynomial gradient failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function testGradOfPolynomial3D()
    % Differentiate x^k + y^k + z^k on the unit cube through grad3D.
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

        % grad3D reads the counts and spacings for all three axes from the grid.
        G = grad3D(k, grid_fixture(m, dx, n, dy, o, dz));

        % staggered grid components
        nodes_x = (x1:dx:x2)';
        nodes_y = (y1:dy:y2)';
        nodes_z = (z1:dz:z2)';
        centers_x = (x1+dx/2:dx:x2-dx/2)';
        centers_y = (y1+dy/2:dy:y2-dy/2)';
        centers_z = (z1+dz/2:dz:z2-dz/2)';

        % set up vector field
        % meshgrid(Y, X, Z) orders the arrays x, y, z, matching the
        % column-major ordering of the x-, y-, and z-face blocks of grad3D.
        [~, vfield_x, ~] = meshgrid(centers_y, nodes_x, centers_z);
        vfield_x = reshape(vfield_x, [], 1);
        [vfield_y, ~, ~] = meshgrid(nodes_y, centers_x, centers_z);
        vfield_y = reshape(vfield_y, [], 1);
        [~, ~, vfield_z] = meshgrid(centers_y, centers_x, nodes_z);
        vfield_z = reshape(vfield_z, [], 1);

        % set up scalar field
        % Each nonperiodic axis carries its two boundary values, giving the
        % (m+2) x (n+2) x (o+2) input that grad3D expects.
        [sfield_y, sfield_x, sfield_z] = meshgrid([y1,centers_y',y2]', ...
                   [x1,centers_x',x2]', [z1,centers_z',z2]');
        sfield_x = reshape(sfield_x, [], 1);
        sfield_y = reshape(sfield_y, [], 1);
        sfield_z = reshape(sfield_z, [], 1);

        % compute approximate and analytical solutions
        % grad3D returns the x-face, then y-face, then z-face derivatives.
        approx = G * (sfield_x.^k + sfield_y.^k + sfield_z.^k);
        analytic_x = k * vfield_x.^(k-1);
        analytic_y = k * vfield_y.^(k-1);
        analytic_z = k * vfield_z.^(k-1);
        analytic_combined = [analytic_x; analytic_y; analytic_z];

        err = approx - analytic_combined;

        assert(norm(err) < tol, ...
               sprintf('3D polynomial gradient failed for k = %d: norm(err) = %.3g, tol = %.3g.', ...
                       k, norm(err), tol));
    end
end

function grid = grid_fixture(m, dx, n, dy, o, dz)
    % Supply the uniform grid metadata read by grad, grad2D, and grad3D.
    % Arguments follow the legacy grad(k, m, dx, n, dy, o, dz) order, so the
    % number of count/spacing pairs supplied selects the dimension.
    % Coordinate arrays are not generated: the cases build their own fields.
    dim = nargin / 2;
    % The legacy operators were nonperiodic, so every axis is flagged false.
    grid = struct('dim', dim, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'dx', dx, ...
                  'bc', struct('isPeriodic', false(1, dim)));
    if dim >= 2
        grid.n = n;
        grid.dy = dy;
    end
    if dim == 3
        grid.o = o;
        grid.dz = dz;
    end
end
