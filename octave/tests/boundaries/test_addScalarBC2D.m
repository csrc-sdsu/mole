function [passed, total, testFunctions] = test_addScalarBC2D(runTests)
% PURPOSE
% Test that makeBC, addScalarBC, addScalarBClhs, and addScalarBCrhs add
% boundary conditions on a 2D grid to a linear system and report input
% errors.
%
% SYNTAX
% test_addScalarBC2D()
% [passed, total] = test_addScalarBC2D()
% [~, total, testFunctions] = test_addScalarBC2D(false)
%
% DESCRIPTION
% makeBC and addScalarBC: check that a grid with both axes periodic leaves
% A and b unchanged, that a nonperiodic grid replaces the rows of A and
% entries of b at the boundary points, that a row vector b keeps its shape,
% that boundary-value problems with nonperiodic and partly periodic axes
% converge, and the input errors they report or pass on, including an edge
% with dc = 0 and nc = 0.
% addScalarBClhs: checks which rows each edge matrix fills, corners
% included, the scalar 0 returned for a periodic axis, and its input errors,
% including k and the cell count of each axis.
% addScalarBCrhs: checks that the boundary values are placed at the given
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
        @testIncompleteSide, ...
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
        @testLhsInsufficientCells, ...
        @testLhsInvalidOrder, ...
        @testRhsEdgeValues, ...
        @testRhsLoggerForms, ...
        @testRhsInvalidGrid, ...
        @testRhsCellInputs, ...
        @testRhsIndexCount};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

% Cases for makeBC and addScalarBC

function testPeriodicSystemUnchanged()
    % With every coefficient zero both axes are periodic, so A and b are
    % returned unchanged and the boundary values in v are not read. The
    % system holds only the m*n cell centers. The sizes are those of
    % robin_case.
    robinGrid = robin_case();
    m = robinGrid.m;
    n = robinGrid.n;
    grid = bc_grid2D(m, n, zeros(4, 1), zeros(4, 1));
    [A, b] = sample_system(m*n);
    output = evalc('[A1, b1] = addScalarBC(A, b, 4, makeBC(grid), {[]; []; []; []});');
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
    [A1, b1] = addScalarBC(A, b, 4, makeBC(grid), v);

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
    % b may be a row vector, as in 1D. It stays a row vector and
    % gets the same entries as the column vector b.
    [grid, A, b, v] = robin_case();
    [~, columnB] = addScalarBC(A, b, 4, makeBC(grid), v);
    [~, rowB] = addScalarBC(A, b', 4, makeBC(grid), v);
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
    % With or without an error object, a valid call of makeBC and
    % addScalarBC returns the same system, records no errors, and prints
    % nothing.
    [grid, A, b, v] = robin_case();
    errors = MOLE_errors();
    defaultOutput = evalc('[referenceA, referenceB] = addScalarBC(A, b, 4, makeBC(grid), v);');
    explicitOutput = evalc('[A1, b1] = addScalarBC(A, b, 4, makeBC(grid, errors), v, errors);');
    assert(isequal(A1, referenceA), 'The optional logger must not change A.');
    assert(isequal(b1, referenceB), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testInvalidGrid()
    % Reject a grid with valid = false in makeBC, and a bcObj with
    % valid = false in addScalarBC, before reading their other fields.
    % Their coefficients are also unusable here, so a later check would
    % raise a different error.
    [grid, A, b, v] = robin_case();
    bcObj = makeBC(grid);
    bcObj.valid = false;
    bcObj.dc = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bcObj, v, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
    grid.valid = false;
    grid.bc.dc = [];
    errors = MOLE_errors();
    expect_mole_error(@() makeBC(grid, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testCoefficientSizes()
    % makeBC rejects the two coefficients of a 1D grid, too few for four
    % edges, which would stop with an index error instead of a MOLE error,
    % and the six of a 3D grid, which would be misread as one value per
    % edge. It also rejects four dc and then four nc values held in a
    % 3-dimensional array. validateGrid rejects such coefficients, so they
    % are set after robin_case builds the grid.
    grid = robin_case();
    badGrids = {grid, grid, grid, grid};
    badGrids{1}.bc.dc = [2; 3];
    badGrids{2}.bc.nc = (1:6)';
    badGrids{3}.bc.dc = reshape(grid.bc.dc, 1, 1, 4);
    badGrids{4}.bc.nc = reshape(grid.bc.nc, 1, 1, 4);
    for i = 1:numel(badGrids)
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(badGrids{i}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testIncompleteSide()
    % On a nonperiodic axis each edge needs a nonzero dc or nc. The bottom
    % edge has both, so the y-axis is not periodic, and makeBC rejects the
    % top edge, where both are zero, and names it.
    grid = bc_grid2D(9, 11, [2; 3; 4; 0], [6; 7; 8; 0]);
    errors = MOLE_errors();
    caught = expect_mole_error(@() makeBC(grid, errors), ...
                               'MOLE_ERR_BC_INCOMPLETE_SIDE', errors);
    assert(~isempty(strfind(caught.message, 'side 4 (top)')), ...
           'The error must name the top edge.');
end

function testBoundaryValueType()
    % v must be a 4x1 cell array with one vector per edge: reject a 4x1
    % numeric vector, a 1x4 cell array, and a 4x1x2 cell array.
    [grid, A, b, v] = robin_case();
    for badV = {ones(4, 1), v', cat(3, v, v)}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC(A, b, 4, makeBC(grid), badV{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testEdgeValueSizes()
    % Each edge needs one value per boundary point, in a column vector: n on
    % the left and right, and on the bottom and top m+2 (corners included)
    % when the x-axis is nonperiodic or m when it is periodic. Reject a
    % short right edge, a top edge of m values on a nonperiodic x-axis,
    % left and bottom edges whose values are held in 3-dimensional arrays,
    % and bottom and top edges of m+2 values on a periodic x-axis.
    % addScalarBCrhs also rejects a wrong count, but it takes a value of
    % the right count in any shape, so only the 3-dimensional values show
    % that addScalarBC checks the edge values itself. One loop checks the
    % left and right edges and another the bottom and top, so one such
    % value for each loop covers them.
    [grid, A, b, v] = robin_case();
    shortRight = v;
    shortRight{2} = ones(grid.n - 1, 1);
    shortTop = v;
    shortTop{4} = ones(grid.m, 1);
    deepLeft = v;
    deepLeft{1} = reshape(v{1}, 1, 1, grid.n);
    deepBottom = v;
    deepBottom{3} = reshape(v{3}, 1, 1, grid.m + 2);
    for badV = {shortRight, shortTop, deepLeft, deepBottom}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC(A, b, 4, makeBC(grid), badV{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
    % With a periodic x-axis U has m*(n+2) points.
    periodicX = bc_grid2D(grid.m, grid.n, [0; 0; grid.bc.dc(3:4)], [0; 0; grid.bc.nc(3:4)]);
    [Ax, bx] = sample_system(grid.m*(grid.n + 2));
    longBottomTop = {[]; []; ones(grid.m + 2, 1); ones(grid.m + 2, 1)};
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(Ax, bx, 4, makeBC(periodicX), longBottomTop, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testNonSquareMatrix()
    % Reject a non-square A. b matches the columns of A, so only the square
    % check can fail.
    [grid, A, ~, v] = robin_case();
    N = size(A, 1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(ones(N, N-1), ones(N-1, 1), 4, makeBC(grid), v, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testMismatchedVector()
    % Reject a b whose length differs from the number of columns of A.
    [grid, A, ~, v] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, ones(size(A, 2) - 1, 1), 4, makeBC(grid), v, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testSystemSizeMismatch()
    % A must have one row per point of U, (m+2)*(n+2) here. A square system
    % for m+1 x cells, (m+3)*(n+2), is rejected on the grid of robin_case;
    % b matches A and v matches the grid, so only the size check can fail.
    [grid, ~, ~, v] = robin_case();
    [A, b] = sample_system((grid.m + 3)*(grid.n + 2));
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, makeBC(grid), v, errors), ...
                      'MOLE_ERR_OP_INPUT_SIZE_MISMATCH', errors);
end

function testInvalidOrder()
    % addScalarBC does not check k itself. addScalarBClhs rejects k = 3.
    % The error must be recorded on the caller's error object, which shows
    % that the object is passed on.
    [grid, A, b, v] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 3, makeBC(grid), v, errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBClhs

function testLhsEdgeRows()
    % addScalarBClhs returns a 4x1 cell array, one entry per edge. With both
    % axes nonperiodic, each entry is a sparse N by N matrix,
    % N = (m+2)*(n+2), that is nonzero only in the rows of its own edge. The
    % left and right edges have one row per y cell center and leave out the
    % corners. The bottom and top edges have one row per x point, corners
    % included, so no row belongs to two edges.
    grid = robin_case();
    mx = grid.m + 2;
    ny = grid.n + 2;
    outputs = addScalarBClhs(4, makeBC(grid));
    assert(iscell(outputs) && isequal(size(outputs), [4, 1]), 'The output must be a 4x1 cell array.');
    point = @(i, j) i + (j - 1)*mx;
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
    % Each axis is made periodic in turn on the grid of robin_case.
    grid = robin_case();
    m = grid.m;
    n = grid.n;
    periodicX = bc_grid2D(m, n, [0; 0; grid.bc.dc(3:4)], [0; 0; grid.bc.nc(3:4)]);
    Abc = addScalarBClhs(4, makeBC(periodicX));
    [Abcl, Abcr, Abcb, Abct] = Abc{:};
    N = m*(n + 2);
    assert(isequal(Abcl, 0) && isequal(Abcr, 0), ...
           'The left and right outputs must be 0 on a periodic x-axis.');
    assert(isequal(size(Abcb), [N, N]) && isequal(size(Abct), [N, N]), ...
           'The bottom and top matrices must be m*(n+2) square on a periodic x-axis.');
    assert(isequal(find(any(Abcb, 2))', 1:m), ...
           'The bottom edge must have one row per x cell center.');

    periodicY = bc_grid2D(m, n, [grid.bc.dc(1:2); 0; 0], [grid.bc.nc(1:2); 0; 0]);
    Abc = addScalarBClhs(4, makeBC(periodicY));
    [Abcl, Abcr, Abcb, Abct] = Abc{:};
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
    bcObj = makeBC(robin_case());
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBClhs(4, bcObj);');
    explicitOutput = evalc('Abc = addScalarBClhs(4, bcObj, errors);');
    assert(isequal(Abc, reference), ...
           'The optional logger must not change the edge matrices.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testLhsInvalidGrid()
    % Reject a bcObj with valid = false before reading its other fields, as
    % in testInvalidGrid.
    bcObj = makeBC(robin_case());
    bcObj.valid = false;
    bcObj.dc = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, bcObj, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testLhsInsufficientCells()
    % Each nonperiodic axis needs at least 2*k cells. With k = 4, x and y
    % are given 7 cells in turn. The error must name that axis, not the m
    % of the 1D grid that gradNonPeriodic sees for every axis. A periodic
    % axis builds no boundary rows, so a short periodic y-axis is accepted.
    grid = robin_case();
    cells = [grid.m, grid.n];
    axisNames = 'mn';
    for a = 1:2
        shortCells = cells;
        shortCells(a) = 7;
        shortGrid = bc_grid2D(shortCells(1), shortCells(2), grid.bc.dc, grid.bc.nc);
        errors = MOLE_errors();
        caught = expect_mole_error(@() addScalarBClhs(4, makeBC(shortGrid), errors), ...
                                   'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
        assert(~isempty(strfind(caught.message, ['grid.' axisNames(a)])), ...
               sprintf('The error for a short axis must name grid.%s.', axisNames(a)));
    end
    shortPeriodicY = bc_grid2D(cells(1), 3, [grid.bc.dc(1:2); 0; 0], [grid.bc.nc(1:2); 0; 0]);
    Abc = addScalarBClhs(4, makeBC(shortPeriodicY));
    [~, ~, Abcb, Abct] = Abc{:};
    assert(isequal(Abcb, 0) && isequal(Abct, 0), ...
           'A short periodic y-axis must be accepted and give 0 bottom and top outputs.');
end

function testLhsInvalidOrder()
    % k is checked before the cell counts, so k = 10 is reported as an
    % invalid order although both axes have fewer than 2*k = 20 cells.
    grid = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(10, makeBC(grid), errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBCrhs

function testRhsEdgeValues()
    % b(rows{s}) becomes v{s} for each side of a nonperiodic axis, and every
    % other entry is kept. The indices and values of a periodic axis are not
    % used, so the 0 indices that addScalarBC passes for a periodic axis,
    % with the [] values a caller gives there, leave b unchanged.
    [b, rows, v] = rhs_case();
    grid = robin_case();
    expected = b;
    expected(vertcat(rows{:})) = vertcat(v{:});
    assert(isequal(addScalarBCrhs(b, makeBC(grid), v, rows), expected), ...
           'Unexpected b with both axes nonperiodic.');

    periodicX = bc_grid2D(grid.m, grid.n, [0; 0; grid.bc.dc(3:4)], [0; 0; grid.bc.nc(3:4)]);
    expected = b;
    expected([rows{3}; rows{4}]) = [v{3}; v{4}];
    b1 = addScalarBCrhs(b, makeBC(periodicX), {[]; []; v{3}; v{4}}, {0; 0; rows{3}; rows{4}});
    assert(isequal(b1, expected), 'Only the bottom and top values may be set on a periodic x-axis.');
end

function testRhsLoggerForms()
    % With or without an error object, a valid call returns the same b,
    % records no errors, and prints nothing.
    [b, rows, v] = rhs_case();
    bcObj = makeBC(robin_case());
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBCrhs(b, bcObj, v, rows);');
    explicitOutput = evalc('b1 = addScalarBCrhs(b, bcObj, v, rows, errors);');
    assert(isequal(b1, reference), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testRhsInvalidGrid()
    % Reject a bcObj with valid = false and record it in the error object.
    [b, rows, v] = rhs_case();
    bcObj = makeBC(robin_case());
    bcObj.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, v, rows, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testRhsCellInputs()
    % v and rows must each be a 4x1 cell array with one vector per edge:
    % reject a numeric v, rows given as a 1x4 cell array, and v and then
    % rows given as a 4x1x2 cell array.
    [b, rows, v] = rhs_case();
    bcObj = makeBC(robin_case());
    % Each row holds the v and rows of one call, one of them malformed.
    badInputs = {[21; 23; 27; 30], rows; ...
                 v, rows'; ...
                 cat(3, v, v), rows; ...
                 v, cat(3, rows, rows)};
    for i = 1:size(badInputs, 1)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs(b, bcObj, badInputs{i, 1}, badInputs{i, 2}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testRhsIndexCount()
    % Each index in rows{s} takes one value of v{s}, so an edge of a
    % nonperiodic axis with one index too few is rejected.
    [b, rows, v] = rhs_case();
    bcObj = makeBC(robin_case());
    rows{3} = rows{3}(1:end-1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, v, rows, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

% Local helpers

function grid = bc_grid2D(m, n, dc, nc)
    % 2D grid on [0, 1]^2 built by validateGrid, which sets the periodic
    % flags that makeBC copies into bcObj: an axis is periodic when the
    % coefficients of both of its edges are zero.
    params = struct('m', m, 'n', n, 'dx', 1/m, 'dy', 1/n, ...
                    'bc', struct('dc', dc, 'nc', nc));
    grid = validateGrid(params);
end

function [grid, A, b, v] = robin_case()
    % The common case: m = 9 and n = 11 (m ~= n, so swapped axes show), both
    % axes nonperiodic with different Robin coefficients on each edge, a
    % matching system, and distinct values for every edge point.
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
    % ordered [left; right; bottom; top]. addScalarBCrhs reads only valid,
    % dim, and isPeriodic from bcObj, so the rhs cases pair this b with the
    % bcObj of larger grids: that of robin_case and, in testRhsEdgeValues,
    % one with a periodic x-axis.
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
    % Along each nonperiodic axis u grows as exp(s), so g = (a0 - b0)*u on
    % the first edge of that axis and (a0 + b0)*u on the last. The
    % coefficients keep g from being zero on any edge, so g varies along
    % each edge as u does and a wrongly ordered v changes the solution.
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
    % U at the bottom and top, as addScalarBC documents.
    v = {dc(1)*u(0, centers) - nc(1)*ux(0, centers); ...
         dc(2)*u(1, centers) + nc(2)*ux(1, centers); ...
         dc(3)*u(x, 0) - nc(3)*uy(x, 0); ...
         dc(4)*u(x, 1) + nc(4)*uy(x, 1)};
    % The values of a periodic axis are not read.
    v(~onEdge) = {[]};
    [A, b] = addScalarBC(lap2D(k, grid), f(X(:), Y(:)), k, makeBC(grid), v);
    solutionError = max(abs(A\b - u(X(:), Y(:))));
end
