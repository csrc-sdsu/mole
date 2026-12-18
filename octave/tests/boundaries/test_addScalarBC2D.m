function [passed, total, testFunctions] = test_addScalarBC2D(runTests)
% PURPOSE
% Test that addScalarBC2D, addScalarBC2Dlhs, and addScalarBC2Drhs add 2D
% boundary conditions to a linear system and report input errors.
%
% SYNTAX
% test_addScalarBC2D()
% [passed, total] = test_addScalarBC2D()
% [~, total, testFunctions] = test_addScalarBC2D(false)
%
% DESCRIPTION
% addScalarBC2D: checks that a grid with both axes periodic leaves A and b
% unchanged, that a nonperiodic grid replaces the rows of A and entries of
% b at the boundary points, that a row vector b keeps its shape, that
% boundary-value problems with nonperiodic and partly periodic axes
% converge, and the input errors it reports or passes on.
% addScalarBC2Dlhs: checks which rows each edge matrix fills, corners
% included, the scalar 0 returned for a periodic axis, and its input errors.
% addScalarBC2Drhs: checks that the boundary values are placed at the given
% indices of b on nonperiodic axes only, and its input errors.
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
        @testPeriodicSystemUnchanged, ...
        @testRobinSystem, ...
        @testRowVectorB, ...
        @testPoissonConvergence, ...
        @testLoggerForms, ...
        @testInvalidGrid, ...
        @testCoefficientSizes, ...
        @testBoundaryValueType, ...
        @testEdgeValueSizes, ...
        @testNonSquareMatrix, ...
        @testMismatchedVector, ...
        @testSystemSizeMismatch, ...
        @testInvalidOrder, ...
        @testLhsEdgeRows, ...
        @testLhsPeriodicAxis, ...
        @testLhsLoggerForms, ...
        @testLhsInvalidGrid, ...
        @testLhsCoefficientSizes, ...
        @testRhsEdgeValues, ...
        @testRhsLoggerForms, ...
        @testRhsInvalidGrid, ...
        @testRhsCellInputs};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

% Cases for addScalarBC2D

function testPeriodicSystemUnchanged()
    % With every coefficient zero both axes are periodic, so A and b are
    % returned unchanged and the boundary values in v are not read. The
    % system holds only the m*n cell centers.
    grid = bc_grid2D(9, 11, zeros(4, 1), zeros(4, 1));
    [A, b] = sample_system(9*11);
    output = evalc('[A1, b1] = addScalarBC2D(A, b, 4, grid, {[]; []; []; []});');
    assert(isequal(A1, A), 'A must be unchanged when both axes are periodic.');
    assert(isequal(b1, b), 'b must be unchanged when both axes are periodic.');
    assert(isempty(output), ['Unexpected boundary output: ' output]);
end

function testRobinSystem()
    % With both axes nonperiodic, U is m+2 by n+2 with x along the first
    % dimension. The left and right points are the first and last x points
    % at the n y cell centers. The bottom and top points are the first and
    % last y points at every x point, so they include the four corners.
    % Their rows of A become the boundary rows and their entries of b
    % become v, in the order of v. Every other row and entry is kept.
    [grid, A, b, v] = robin_case();
    m = grid.m;
    n = grid.n;
    mx = m + 2;
    ny = n + 2;
    [A1, b1] = addScalarBC2D(A, b, 4, grid, v);

    [leftRow, rightRow] = boundary_rows(4, m, grid.dx, grid.bc.dc(1:2), grid.bc.nc(1:2));
    [bottomRow, topRow] = boundary_rows(4, n, grid.dy, grid.bc.dc(3:4), grid.bc.nc(3:4));
    % Point (i, j) of U is entry i + (j-1)*mx of U(:).
    point = @(i, j) i + (j - 1)*mx;
    expectedA = A;
    expectedB = b;
    % kron(ey, row) places a 1D x row at y point j; kron(row, ex) places a
    % 1D y row at x point i.
    for j = 2:n+1
        ey = sparse(1, j, 1, 1, ny);
        expectedA(point(1, j), :) = full(kron(ey, leftRow));
        expectedA(point(mx, j), :) = full(kron(ey, rightRow));
        expectedB(point(1, j)) = v{1}(j - 1);
        expectedB(point(mx, j)) = v{2}(j - 1);
    end
    for i = 1:mx
        ex = sparse(1, i, 1, 1, mx);
        expectedA(point(i, 1), :) = full(kron(bottomRow, ex));
        expectedA(point(i, ny), :) = full(kron(topRow, ex));
        expectedB(point(i, 1)) = v{3}(i);
        expectedB(point(i, ny)) = v{4}(i);
    end
    assert(isequal(full(A1), expectedA), 'Unexpected A with both axes nonperiodic.');
    assert(isequal(b1, expectedB), 'Unexpected b with both axes nonperiodic.');
end

function testRowVectorB()
    % b may be a row vector, as in addScalarBC1D. It stays a row vector and
    % gets the same entries as the column vector b.
    [grid, A, b, v] = robin_case();
    [~, columnB] = addScalarBC2D(A, b, 4, grid, v);
    [~, rowB] = addScalarBC2D(A, b', 4, grid, v);
    assert(isequal(size(rowB), size(b')), 'A row vector b must stay a row vector.');
    assert(isequal(rowB', columnB), 'A row vector b must get the same entries as a column vector.');
end

function testPoissonConvergence()
    % Solve lap(u) = f on [0, 1]^2 with a Robin condition a0 u + b0 du/dn = g
    % on each nonperiodic edge, for three setups: both axes nonperiodic, the
    % x-axis periodic, and the y-axis periodic (see poisson_error). The
    % solution is only right if every outward normal sign, the corners, the
    % ordering of v, and the periodic axis are handled correctly.
    % Doubling m and n must reduce the largest error by more than 2^(k-1).
    for k = [2, 4]
        for setup = 1:3
            solutionError = zeros(1, 2);
            for level = 1:2
                solutionError(level) = poisson_error(k, 20*2^(level-1), setup);
            end
            assert(all(isfinite(solutionError)));
            assert(solutionError(1) > 0);
            assert(solutionError(2) < solutionError(1)/2^(k-1), ...
                   sprintf('Setup %d did not converge at order %d.', setup, k));
        end
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same system,
    % records no errors, and prints nothing.
    [grid, A, b, v] = robin_case();
    errors = MOLE_errors();
    defaultOutput = evalc('[referenceA, referenceB] = addScalarBC2D(A, b, 4, grid, v);');
    explicitOutput = evalc('[A1, b1] = addScalarBC2D(A, b, 4, grid, v, errors);');
    assert(isequal(A1, referenceA), 'The optional logger must not change A.');
    assert(isequal(b1, referenceB), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testInvalidGrid()
    % Reject a grid with valid = false before reading its other fields. Its
    % coefficients are also unusable here, so a later check would raise a
    % different error.
    [grid, A, b, v] = robin_case();
    grid.valid = false;
    grid.bc.dc = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(A, b, 4, grid, v, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testCoefficientSizes()
    % Reject the two coefficients of a 1D grid and the six of a 3D grid, so
    % neither is misread as one value per edge.
    [grid, A, b, v] = robin_case();
    badGrids = {grid, grid};
    badGrids{1}.bc.dc = [2; 3];
    badGrids{2}.bc.nc = (1:6)';
    for i = 1:numel(badGrids)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC2D(A, b, 4, badGrids{i}, v, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testBoundaryValueType()
    % v must be a 4x1 cell array with one vector per edge: reject a 4x1
    % numeric vector and a 1x4 cell array.
    [grid, A, b, v] = robin_case();
    for badV = {ones(4, 1), v'}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC2D(A, b, 4, grid, badV{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testEdgeValueSizes()
    % Each edge needs one value per boundary point: n on the left and right,
    % and on the bottom and top m+2 (corners included) when the x-axis is
    % nonperiodic or m when it is periodic. Reject a short right edge, a
    % top edge of m values on a nonperiodic x-axis, and bottom and top
    % edges of m+2 values on a periodic x-axis.
    [grid, A, b, v] = robin_case();
    shortRight = v;
    shortRight{2} = ones(grid.n - 1, 1);
    shortTop = v;
    shortTop{4} = ones(grid.m, 1);
    for badV = {shortRight, shortTop}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC2D(A, b, 4, grid, badV{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
    % With a periodic x-axis U has m*(n+2) points.
    periodicX = bc_grid2D(9, 11, [0; 0; 4; 5], [0; 0; 8; 9]);
    [Ax, bx] = sample_system(9*13);
    longBottomTop = {[]; []; ones(11, 1); ones(11, 1)};
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(Ax, bx, 4, periodicX, longBottomTop, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testNonSquareMatrix()
    % Reject a non-square A. b matches the columns of A, so only the square
    % check can fail.
    [grid, A, ~, v] = robin_case();
    N = size(A, 1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(ones(N, N-1), ones(N-1, 1), 4, grid, v, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testMismatchedVector()
    % Reject a b whose length differs from the number of columns of A.
    [grid, A, ~, v] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(A, ones(size(A, 2) - 1, 1), 4, grid, v, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testSystemSizeMismatch()
    % A must have one row per point of U, (m+2)*(n+2) here. A square system
    % for m = 10 is rejected on a grid with m = 9; b matches A and v matches
    % the grid, so only the size check can fail.
    [grid, ~, ~, v] = robin_case();
    [A, b] = sample_system(12*13);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(A, b, 4, grid, v, errors), ...
                      'MOLE_ERR_OP_INPUT_SIZE_MISMATCH', errors);
end

function testInvalidOrder()
    % addScalarBC2D does not check k itself. gradNonPeriodic, reached through
    % addScalarBC2Dlhs and addScalarBC1Dlhs, rejects k = 3. The error must be
    % recorded on the caller's error object, which shows that the object is
    % passed on.
    [grid, A, b, v] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2D(A, b, 3, grid, v, errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBC2Dlhs

function testLhsEdgeRows()
    % With both axes nonperiodic, each output is a sparse N by N matrix,
    % N = (m+2)*(n+2), that is nonzero only in the rows of its own edge. The
    % left and right edges have one row per y cell center and leave out the
    % corners. The bottom and top edges have one row per x point, corners
    % included, so no row belongs to two edges.
    grid = robin_case();
    mx = grid.m + 2;
    ny = grid.n + 2;
    [Abcl, Abcr, Abcb, Abct] = addScalarBC2Dlhs(4, grid);
    point = @(i, j) i + (j - 1)*mx;
    outputs = {Abcl, Abcr, Abcb, Abct};
    expectedRows = {point(1, 2:ny-1), point(mx, 2:ny-1), point(1:mx, 1), point(1:mx, ny)};
    edges = {'left', 'right', 'bottom', 'top'};
    for s = 1:4
        assert(issparse(outputs{s}) && isequal(size(outputs{s}), [mx*ny, mx*ny]), ...
               sprintf('The %s matrix must be sparse and %d by %d.', edges{s}, mx*ny, mx*ny));
        assert(isequal(find(any(outputs{s}, 2))', expectedRows{s}), ...
               sprintf('The %s matrix must be nonzero only in the %s edge rows.', edges{s}, edges{s}));
    end
end

function testLhsPeriodicAxis()
    % A periodic axis has no boundary, so its two outputs are the scalar 0.
    % The other pair is N by N, where the periodic axis has only its cell
    % centers and no corners: every point along it gets a boundary row.
    m = 9;
    n = 11;
    periodicX = bc_grid2D(m, n, [0; 0; 4; 5], [0; 0; 8; 9]);
    [Abcl, Abcr, Abcb, Abct] = addScalarBC2Dlhs(4, periodicX);
    N = m*(n + 2);
    assert(isequal(Abcl, 0) && isequal(Abcr, 0), ...
           'The left and right outputs must be 0 on a periodic x-axis.');
    assert(isequal(size(Abcb), [N, N]) && isequal(size(Abct), [N, N]), ...
           'The bottom and top matrices must be m*(n+2) square on a periodic x-axis.');
    assert(isequal(find(any(Abcb, 2))', 1:m), ...
           'The bottom edge must have one row per x cell center.');

    periodicY = bc_grid2D(m, n, [2; 3; 0; 0], [6; 7; 0; 0]);
    [Abcl, Abcr, Abcb, Abct] = addScalarBC2Dlhs(4, periodicY);
    N = (m + 2)*n;
    assert(isequal(Abcb, 0) && isequal(Abct, 0), ...
           'The bottom and top outputs must be 0 on a periodic y-axis.');
    assert(isequal(size(Abcl), [N, N]) && isequal(size(Abcr), [N, N]), ...
           'The left and right matrices must be (m+2)*n square on a periodic y-axis.');
    assert(isequal(find(any(Abcl, 2))', 1 + (0:n-1)*(m + 2)), ...
           'The left edge must have one row per y cell center.');
end

function testLhsLoggerForms()
    % With or without an error object, a valid call returns the same
    % matrices, records no errors, and prints nothing.
    grid = robin_case();
    errors = MOLE_errors();
    defaultOutput = evalc('[refL, refR, refB, refT] = addScalarBC2Dlhs(4, grid);');
    explicitOutput = evalc('[Abcl, Abcr, Abcb, Abct] = addScalarBC2Dlhs(4, grid, errors);');
    assert(isequal({Abcl, Abcr, Abcb, Abct}, {refL, refR, refB, refT}), ...
           'The optional logger must not change the edge matrices.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testLhsInvalidGrid()
    % Reject a grid with valid = false before reading its other fields, as
    % in testInvalidGrid.
    grid = robin_case();
    grid.valid = false;
    grid.bc.dc = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2Dlhs(4, grid, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testLhsCoefficientSizes()
    % Reject the two coefficients of a 1D grid and the six of a 3D grid.
    grid = robin_case();
    badGrids = {grid, grid};
    badGrids{1}.bc.dc = [2; 3];
    badGrids{2}.bc.nc = (1:6)';
    for i = 1:numel(badGrids)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC2Dlhs(4, badGrids{i}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

% Cases for addScalarBC2Drhs

function testRhsEdgeValues()
    % b(rows{s}) becomes v{s} for each side of a nonperiodic axis, and every
    % other entry is kept. The indices and values of a periodic axis are not
    % used, so the 0 indices and [] values that addScalarBC2D passes for a
    % periodic axis leave b unchanged there.
    [b, rows, v] = rhs_case();
    grid = robin_case();
    expected = b;
    expected(vertcat(rows{:})) = vertcat(v{:});
    assert(isequal(addScalarBC2Drhs(b, grid, v, rows), expected), ...
           'Unexpected b with both axes nonperiodic.');

    periodicX = bc_grid2D(9, 11, [0; 0; 4; 5], [0; 0; 8; 9]);
    expected = b;
    expected([rows{3}; rows{4}]) = [v{3}; v{4}];
    b1 = addScalarBC2Drhs(b, periodicX, {[]; []; v{3}; v{4}}, {0; 0; rows{3}; rows{4}});
    assert(isequal(b1, expected), 'Only the bottom and top values may be set on a periodic x-axis.');
end

function testRhsLoggerForms()
    % With or without an error object, a valid call returns the same b,
    % records no errors, and prints nothing.
    [b, rows, v] = rhs_case();
    grid = robin_case();
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBC2Drhs(b, grid, v, rows);');
    explicitOutput = evalc('b1 = addScalarBC2Drhs(b, grid, v, rows, errors);');
    assert(isequal(b1, reference), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testRhsInvalidGrid()
    % Reject a grid with valid = false and record it in the error object.
    [b, rows, v] = rhs_case();
    grid = robin_case();
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2Drhs(b, grid, v, rows, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testRhsCellInputs()
    % v and rows must each be a 4x1 cell array with one vector per edge:
    % reject a numeric v and rows given as a 1x4 cell array.
    [b, rows, v] = rhs_case();
    grid = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2Drhs(b, grid, [21; 23; 27; 30], rows, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC2Drhs(b, grid, v, rows', errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

% Local helpers

function grid = bc_grid2D(m, n, dc, nc)
    % 2D grid on [0, 1]^2 built by validateGrid, which sets the periodic
    % flags the boundary functions read: an axis is periodic when the
    % coefficients of both of its edges are zero.
    params = struct('m', m, 'n', n, 'dx', 1/m, 'dy', 1/n, ...
                    'bc', struct('dc', dc, 'nc', nc));
    grid = validateGrid(params);
end

function [grid, A, b, v] = robin_case()
    % The common case: m = 9 and n = 11 (m ~= n, so swapped axes show), both
    % axes nonperiodic with the coefficients of the old 2D test, a matching
    % system, and distinct values for every edge point.
    m = 9;
    n = 11;
    grid = bc_grid2D(m, n, [2; 3; 4; 5], [6; 7; 8; 9]);
    [A, b] = sample_system((m + 2)*(n + 2));
    v = {(1:n)' + 10; (1:n)' + 20; (1:m+2)' + 30; (1:m+2)' + 40};
end

function [A, b] = sample_system(N)
    % Deterministic stand-ins for an operator and right-hand side with N
    % unknowns. Every entry is distinct and nonzero, so a row or entry that
    % is wrongly kept or wrongly cleared changes the result.
    A = reshape(1:N^2, N, N)/N^2;
    b = (1:N)'/N;
end

function [b, rows, v] = rhs_case()
    % A small right-hand side with distinct indices and values for each edge,
    % ordered [left; right; bottom; top]. addScalarBC2Drhs reads only valid
    % and bc.isPeriodic from the grid, so the rhs cases pair this b with the
    % grid of robin_case.
    b = (1:12)';
    rows = {[1; 4]; [3; 6]; [7; 8; 9]; [10; 11; 12]};
    v = {[21; 24]; [23; 26]; [27; 28; 29]; [30; 31; 32]};
end

function [firstRow, lastRow] = boundary_rows(k, m, dx, dc, nc)
    % Expected 1D boundary rows along one axis with m cells of size dx, for
    % a0 u + b0 du/dn = g, where dc and nc hold a0 and b0 at the first and
    % last boundary. du/dn is the outward normal derivative: minus the first
    % gradient row at the first boundary and the last gradient row at the last.
    G = gradNonPeriodic(k, struct('valid', true, 'm', m, 'dx', dx));
    p = m + 2;
    firstRow = sparse(1, 1, dc(1), 1, p) - nc(1)*G(1, :);
    lastRow = sparse(1, p, dc(2), 1, p) + nc(2)*G(end, :);
end

function solutionError = poisson_error(k, m, setup)
    % Largest error of lap(u) = f on an m by m grid with a Robin condition
    % a0 u + b0 du/dn = g on each nonperiodic edge, where du/dn is -du/dx on
    % the left, du/dx on the right, -du/dy at the bottom, and du/dy at the
    % top. Each exact u is periodic along its periodic axis:
    %   setup 1, both axes nonperiodic: u = exp(x + y)
    %   setup 2, x-axis periodic:       u = sin(2*pi*x)*exp(y)
    %   setup 3, y-axis periodic:       u = exp(x)*sin(2*pi*y)
    % a0 differs from b0 on every edge, so g varies along the edge and a
    % wrongly ordered v changes the solution.
    switch setup
        case 1
            u = @(x, y) exp(x + y);
            ux = u;
            uy = u;
            f = @(x, y) 2*exp(x + y);
            onEdge = [true; true; true; true];
        case 2
            u = @(x, y) sin(2*pi*x).*exp(y);
            ux = @(x, y) 2*pi*cos(2*pi*x).*exp(y);
            uy = u;
            f = @(x, y) (1 - 4*pi^2)*u(x, y);
            onEdge = [false; false; true; true];
        otherwise
            u = @(x, y) exp(x).*sin(2*pi*y);
            ux = u;
            uy = @(x, y) 2*pi*exp(x).*cos(2*pi*y);
            f = @(x, y) (1 - 4*pi^2)*u(x, y);
            onEdge = [true; true; false; false];
    end
    % All-zero coefficients make an axis periodic.
    dc = [2; 3; 4; 5].*onEdge;
    nc = [1; 1; 1; 1].*onEdge;
    grid = bc_grid2D(m, m, dc, nc);
    % A periodic axis has only its cell centers; a nonperiodic axis also has
    % its two boundary points, where u is unknown.
    centers = ((1:m)' - .5)/m;
    x = centers;
    y = centers;
    if ~grid.bc.isPeriodic(1)
        x = [0; x; 1];
    end
    if ~grid.bc.isPeriodic(2)
        y = [0; y; 1];
    end
    [X, Y] = ndgrid(x, y);
    % g at the y cell centers on the left and right, and at every x point of
    % U at the bottom and top, as addScalarBC2D documents.
    v = {dc(1)*u(0, centers) - nc(1)*ux(0, centers); ...
         dc(2)*u(1, centers) + nc(2)*ux(1, centers); ...
         dc(3)*u(x, 0) - nc(3)*uy(x, 0); ...
         dc(4)*u(x, 1) + nc(4)*uy(x, 1)};
    % The values of a periodic axis are not read.
    v(~onEdge) = {[]};
    [A, b] = addScalarBC2D(lap2D(k, grid), f(X(:), Y(:)), k, grid, v);
    solutionError = max(abs(A\b - u(X(:), Y(:))));
end
