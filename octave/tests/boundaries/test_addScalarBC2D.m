function [passed, total, testFunctions] = test_addScalarBC2D(runTests)
% PURPOSE
% Test that makeBC, makeBCValues, addScalarBC, addScalarBClhs, and
% addScalarBCrhs add boundary conditions on a 2D grid to a linear system
% and report input errors.
%
% SYNTAX
% test_addScalarBC2D()
% [passed, total] = test_addScalarBC2D()
% [~, total, testFunctions] = test_addScalarBC2D(false)
%
% DESCRIPTION
% makeBC, makeBCValues and addScalarBC: check that a grid with both axes
% periodic leaves A and b unchanged whatever its coefficients are, that a
% nonperiodic grid replaces the rows of A and entries of b at the boundary
% points, that a row vector b keeps its shape, that boundary-value problems
% with nonperiodic and partly periodic axes converge, and the input errors
% they report or pass on, including an edge with alpha = 0 and beta = 0.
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
        @testPeriodicIgnoresCoefficients, ...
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

% Cases for makeBC, makeBCValues and addScalarBC

function testPeriodicSystemUnchanged()
    % With both axes periodic there is no boundary, so A and b are returned
    % unchanged and the boundary values in v are not read. The system holds
    % only the m*n cell centers. The sizes are those of robin_case.
    robinGrid = robin_case();
    m = robinGrid.m;
    n = robinGrid.n;
    grid = bc_grid2D(m, n, [true; true]);
    [A, b] = sample_system(m*n);
    bcObj = makeBC(zeros(4, 1), zeros(4, 1), grid);
    valuesObj = makeBCValues({[]; []; []; []}, grid);
    output = evalc('[A1, b1] = addScalarBC(A, b, 4, bcObj, valuesObj);');
    assert(isequal(A1, A), 'A must be unchanged when both axes are periodic.');
    assert(isequal(b1, b), 'b must be unchanged when both axes are periodic.');
    assert(isempty(output), ['Unexpected boundary output: ' output]);
end

function testPeriodicIgnoresCoefficients()
    % Periodicity comes from the grid, never from the coefficients, so a
    % grid with both axes periodic is left alone even with the nonzero
    % coefficients and nonempty values of robin_case, which do change the
    % system on the nonperiodic grid of that case.
    [robinGrid, robinA, robinB, v, alpha, beta] = robin_case();
    m = robinGrid.m;
    n = robinGrid.n;
    grid = bc_grid2D(m, n, [true; true]);
    [A, b] = sample_system(m*n);
    bcObj = makeBC(alpha, beta, grid);
    % Every point of a periodic axis is a cell center, so each edge takes
    % the cell-center count of the other axis.
    valuesObj = makeBCValues({(1:n)'; (1:n)'; (1:m)'; (1:m)'}, grid);
    [A1, b1] = addScalarBC(A, b, 4, bcObj, valuesObj);
    assert(isequal(A1, A), 'A must be unchanged when both axes are periodic.');
    assert(isequal(b1, b), 'b must be unchanged when both axes are periodic.');

    [A2, b2] = addScalarBC(robinA, robinB, 4, makeBC(alpha, beta, robinGrid), ...
                           makeBCValues(v, robinGrid));
    assert(~isequal(A2, robinA) && ~isequal(b2, robinB), ...
           'The same coefficients must change the system on a nonperiodic grid.');
end

function testRobinSystem()
    % With both axes nonperiodic, U is m+2 by n+2 with x along the first
    % dimension. The left and right points are the first and last x points
    % at the n y cell centers. The bottom and top points are the first and
    % last y points at every x point, so they include the four corners.
    % Their rows of A become the boundary rows and their entries of b
    % become v, in the order of v. Every other row and entry is kept.
    [grid, A, b, v, alpha, beta] = robin_case();
    m = grid.m;
    n = grid.n;
    mx = m + 2;
    ny = n + 2;
    [A1, b1] = addScalarBC(A, b, 4, makeBC(alpha, beta, grid), ...
                           makeBCValues(v, grid));

    [leftRow, rightRow] = boundary_rows(4, m, grid.dx, alpha(1:2), beta(1:2));
    [bottomRow, topRow] = boundary_rows(4, n, grid.dy, alpha(3:4), beta(3:4));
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
    [grid, A, b, v, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(v, grid);
    [~, columnB] = addScalarBC(A, b, 4, bcObj, valuesObj);
    [~, rowB] = addScalarBC(A, b', 4, bcObj, valuesObj);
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
    % With or without an error object, a valid call of makeBC, makeBCValues
    % and addScalarBC returns the same system, records no errors, and prints
    % nothing.
    [grid, A, b, v, alpha, beta] = robin_case();
    errors = MOLE_errors();
    defaultOutput = evalc(['[referenceA, referenceB] = addScalarBC(A, b, 4, ' ...
                           'makeBC(alpha, beta, grid), makeBCValues(v, grid));']);
    explicitOutput = evalc(['[A1, b1] = addScalarBC(A, b, 4, ' ...
                            'makeBC(alpha, beta, grid, errors), ' ...
                            'makeBCValues(v, grid, errors), errors);']);
    assert(isequal(A1, referenceA), 'The optional logger must not change A.');
    assert(isequal(b1, referenceB), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testInvalidGrid()
    % Reject a grid with valid = false in makeBC and in makeBCValues, and a
    % bcObj with valid = false in addScalarBC, before reading their other
    % fields. Their coefficients are also unusable here, so a later check
    % would raise a different error.
    [grid, A, b, v, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(v, grid);
    bcObj.valid = false;
    bcObj.alpha = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bcObj, valuesObj, errors), ...
                      'MOLE_ERR_BC_NOT_APPLIED', errors);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() makeBC([], [], grid, errors), ...
                      'MOLE_ERR_BC_GRID_HAS_ERRORS', errors);
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues({}, grid, errors), ...
                      'MOLE_ERR_BC_GRID_HAS_ERRORS', errors);
end

function testCoefficientSizes()
    % makeBC needs one coefficient per edge: reject the two of a 1D grid,
    % too few for four edges, which would stop with an index error instead
    % of a MOLE error, and the six of a 3D grid, which would be misread as
    % one value per edge. It also rejects four alpha and then four beta
    % values held in a 3-dimensional array.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    badPairs = {{[2; 3], beta}, ...
                {alpha, (1:6)'}, ...
                {reshape(alpha, 1, 1, 4), beta}, ...
                {alpha, reshape(beta, 1, 1, 4)}};
    for i = 1:numel(badPairs)
        pair = badPairs{i};
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(pair{1}, pair{2}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testIncompleteSide()
    % On a nonperiodic axis each edge needs a nonzero alpha or beta. makeBC
    % rejects the top edge, where both are zero, and names it.
    grid = bc_grid2D(9, 11, [false; false]);
    errors = MOLE_errors();
    caught = expect_mole_error(@() makeBC([2; 3; 4; 0], [6; 7; 8; 0], grid, errors), ...
                               'MOLE_ERR_BC_INCOMPLETE_SIDE', errors);
    assert(~isempty(strfind(caught.message, 'side 4 (top)')), ...
           'The error must name the top edge.');
end

function testBoundaryValueType()
    % v must be a 4x1 cell array with one vector per edge: reject a 4x1
    % numeric vector, a 1x4 cell array, and a 4x1x2 cell array.
    [grid, ~, ~, v] = robin_case();
    for badV = {ones(4, 1), v', cat(3, v, v)}
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues(badV{1}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testEdgeValueSizes()
    % Each edge needs one value per boundary point, in a column vector: n on
    % the left and right, and on the bottom and top m+2 (corners included)
    % when the x-axis is nonperiodic or m when it is periodic. Reject a
    % short right edge, a top edge of m values on a nonperiodic x-axis,
    % left and bottom edges whose values are held in 3-dimensional arrays,
    % and bottom and top edges of m+2 values on a periodic x-axis.
    % makeBCValues reports all of these, so a bad set is caught when the
    % values are built rather than when they are applied. One loop checks
    % the left and right edges and another the bottom and top, so one such
    % value for each loop covers them.
    [grid, ~, ~, v] = robin_case();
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
        expect_mole_error(@() makeBCValues(badV{1}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
    % With a periodic x-axis U has m*(n+2) points, so the bottom and top
    % edges take m values each.
    periodicX = bc_grid2D(grid.m, grid.n, [true; false]);
    longBottomTop = {[]; []; ones(grid.m + 2, 1); ones(grid.m + 2, 1)};
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues(longBottomTop, periodicX, errors), ...
                      'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
end

function testNonSquareMatrix()
    % Reject a non-square A. b matches the columns of A, so only the square
    % check can fail.
    [grid, A, ~, v, alpha, beta] = robin_case();
    N = size(A, 1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(ones(N, N-1), ones(N-1, 1), 4, ...
                                      makeBC(alpha, beta, grid), ...
                                      makeBCValues(v, grid), errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testMismatchedVector()
    % Reject a b whose length differs from the number of columns of A.
    [grid, A, ~, v, alpha, beta] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, ones(size(A, 2) - 1, 1), 4, ...
                                      makeBC(alpha, beta, grid), ...
                                      makeBCValues(v, grid), errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testSystemSizeMismatch()
    % A must have one row per point of U, (m+2)*(n+2) here. A square system
    % for m+1 x cells, (m+3)*(n+2), is rejected on the grid of robin_case;
    % b matches A and v matches the grid, so only the size check can fail.
    [grid, ~, ~, v, alpha, beta] = robin_case();
    [A, b] = sample_system((grid.m + 3)*(grid.n + 2));
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, makeBC(alpha, beta, grid), ...
                                      makeBCValues(v, grid), errors), ...
                      'MOLE_ERR_OP_INPUT_SIZE_MISMATCH', errors);
end

function testInvalidOrder()
    % addScalarBC does not check k itself. addScalarBClhs rejects k = 3.
    % The error must be recorded on the caller's error object, which shows
    % that the object is passed on.
    [grid, A, b, v, alpha, beta] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 3, makeBC(alpha, beta, grid), ...
                                      makeBCValues(v, grid), errors), ...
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
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    mx = grid.m + 2;
    ny = grid.n + 2;
    outputs = addScalarBClhs(4, makeBC(alpha, beta, grid));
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
    % A periodic axis has no boundary, so its two outputs are the scalar 0,
    % whatever its coefficients are. The other pair is N by N, where the
    % periodic axis has only its cell centers and no corners: every point
    % along it gets a boundary row. Each axis is made periodic in turn on
    % the grid of robin_case, keeping its coefficients to show they are not
    % what makes an axis periodic.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    m = grid.m;
    n = grid.n;
    periodicX = bc_grid2D(m, n, [true; false]);
    Abc = addScalarBClhs(4, makeBC(alpha, beta, periodicX));
    [Abcl, Abcr, Abcb, Abct] = Abc{:};
    N = m*(n + 2);
    assert(isequal(Abcl, 0) && isequal(Abcr, 0), ...
           'The left and right outputs must be 0 on a periodic x-axis.');
    assert(isequal(size(Abcb), [N, N]) && isequal(size(Abct), [N, N]), ...
           'The bottom and top matrices must be m*(n+2) square on a periodic x-axis.');
    assert(isequal(find(any(Abcb, 2))', 1:m), ...
           'The bottom edge must have one row per x cell center.');

    periodicY = bc_grid2D(m, n, [false; true]);
    Abc = addScalarBClhs(4, makeBC(alpha, beta, periodicY));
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
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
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
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    bcObj.valid = false;
    bcObj.alpha = [];
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, bcObj, errors), ...
                      'MOLE_ERR_BC_NOT_APPLIED', errors);
end

function testLhsInsufficientCells()
    % Each nonperiodic axis needs at least 2*k cells. With k = 4, x and y
    % are given 7 cells in turn. The error must name that axis, not the m
    % of the 1D grid that gradNonPeriodic sees for every axis. A periodic
    % axis builds no boundary rows, so a short periodic y-axis is accepted.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    cells = [grid.m, grid.n];
    axisNames = 'mn';
    for a = 1:2
        shortCells = cells;
        shortCells(a) = 7;
        shortGrid = bc_grid2D(shortCells(1), shortCells(2), [false; false]);
        errors = MOLE_errors();
        caught = expect_mole_error(@() addScalarBClhs(4, makeBC(alpha, beta, shortGrid), errors), ...
                                   'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
        assert(~isempty(strfind(caught.message, ['grid.' axisNames(a)])), ...
               sprintf('The error for a short axis must name grid.%s.', axisNames(a)));
    end
    shortPeriodicY = bc_grid2D(cells(1), 3, [false; true]);
    Abc = addScalarBClhs(4, makeBC(alpha, beta, shortPeriodicY));
    [~, ~, Abcb, Abct] = Abc{:};
    assert(isequal(Abcb, 0) && isequal(Abct, 0), ...
           'A short periodic y-axis must be accepted and give 0 bottom and top outputs.');
end

function testLhsInvalidOrder()
    % k is checked before the cell counts, so k = 10 is reported as an
    % invalid order although both axes have fewer than 2*k = 20 cells.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(10, makeBC(alpha, beta, grid), errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBCrhs

function testRhsEdgeValues()
    % b(rows{s}) becomes v{s} for each side of a nonperiodic axis, and every
    % other entry is kept. The indices and values of a periodic axis are not
    % used, so the 0 indices that addScalarBC passes for a periodic axis,
    % with the [] values a caller gives there, leave b unchanged.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    % The rhs cases use their own small b, rows and v, so the values of the
    % object are replaced after makeBCValues has checked the real ones.
    valuesObj = makeBCValues(robinV, grid);
    valuesObj.v = v;
    expected = b;
    expected(vertcat(rows{:})) = vertcat(v{:});
    assert(isequal(addScalarBCrhs(b, bcObj, valuesObj, rows), expected), ...
           'Unexpected b with both axes nonperiodic.');

    periodicX = bc_grid2D(grid.m, grid.n, [true; false]);
    periodicObj = makeBC(alpha, beta, periodicX);
    periodicValues = makeBCValues({[]; []; (1:grid.m)'; (1:grid.m)'}, periodicX);
    periodicValues.v = {[]; []; v{3}; v{4}};
    expected = b;
    expected([rows{3}; rows{4}]) = [v{3}; v{4}];
    b1 = addScalarBCrhs(b, periodicObj, periodicValues, {0; 0; rows{3}; rows{4}});
    assert(isequal(b1, expected), 'Only the bottom and top values may be set on a periodic x-axis.');
end

function testRhsLoggerForms()
    % With or without an error object, a valid call returns the same b,
    % records no errors, and prints nothing.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(robinV, grid);
    valuesObj.v = v;
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBCrhs(b, bcObj, valuesObj, rows);');
    explicitOutput = evalc('b1 = addScalarBCrhs(b, bcObj, valuesObj, rows, errors);');
    assert(isequal(b1, reference), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testRhsInvalidGrid()
    % Reject a bcObj with valid = false and record it in the error object.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(robinV, grid);
    valuesObj.v = v;
    bcObj.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, rows, errors), ...
                      'MOLE_ERR_BC_NOT_APPLIED', errors);
end

function testRhsCellInputs()
    % valuesObj.v and rows must each be a 4x1 cell array with one vector per
    % edge: reject a numeric v, rows given as a 1x4 cell array, and v and
    % then rows given as a 4x1x2 cell array. makeBCValues checks v, so the
    % object is edited after it to reach the check addScalarBCrhs makes of
    % its own.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    % Each row holds the v and rows of one call, one of them malformed, and
    % the error that malformed input raises: a bad v is reported as a wrong
    % side count, a bad rows as an invalid argument.
    badInputs = {[21; 23; 27; 30], rows,                'MOLE_ERR_BC_WRONG_SIDE_COUNT'; ...
                 v,               rows',               'MOLE_ERR_INVALID_ARGS'; ...
                 cat(3, v, v),    rows,                'MOLE_ERR_BC_WRONG_SIDE_COUNT'; ...
                 v,               cat(3, rows, rows),  'MOLE_ERR_INVALID_ARGS'};
    for i = 1:size(badInputs, 1)
        valuesObj = makeBCValues(robinV, grid);
        valuesObj.v = badInputs{i, 1};
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, badInputs{i, 2}, errors), ...
                          badInputs{i, 3}, errors);
    end
end

function testRhsIndexCount()
    % Each index in rows{s} takes one value of v{s}, so an edge of a
    % nonperiodic axis with one index too few is rejected.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(robinV, grid);
    valuesObj.v = v;
    rows{3} = rows{3}(1:end-1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, rows, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

% Local helpers

function grid = bc_grid2D(m, n, isPeriodic)
    % 2D grid on [0, 1]^2 built by validateGrid. Periodicity is an input of
    % the grid, one flag per axis, so it is given here rather than derived
    % from the boundary coefficients, which are no longer grid fields.
    params = struct('m', m, 'n', n, 'dx', 1/m, 'dy', 1/n, ...
                    'bc', struct('isPeriodic', isPeriodic));
    grid = validateGrid(params);
end

function [grid, A, b, v, alpha, beta] = robin_case()
    % The common case: m = 9 and n = 11 (m ~= n, so swapped axes show), both
    % axes nonperiodic with different Robin coefficients on each edge, a
    % matching system, and distinct values for every edge point.
    m = 9;
    n = 11;
    grid = bc_grid2D(m, n, [false; false]);
    alpha = [2; 3; 4; 5];
    beta = [6; 7; 8; 9];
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

function [firstRow, lastRow] = boundary_rows(k, m, dx, alpha, beta)
    % Expected 1D boundary rows along one axis with m cells of size dx, for
    % a0 u + b0 du/dn = g, where alpha and beta hold a0 and b0 at the first
    % and last boundary. du/dn is the outward normal derivative: minus the
    % first gradient row at the first boundary and the last gradient row at
    % the last.
    G = gradNonPeriodic(k, struct('valid', true, 'm', m, 'dx', dx));
    p = m + 2;
    firstRow = sparse(1, 1, alpha(1), 1, p) - beta(1)*G(1, :);
    lastRow = sparse(1, p, alpha(2), 1, p) + beta(2)*G(end, :);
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
            isPeriodic = [false; false];
        case 2
            u = @(x, y) sin(2*pi*x).*exp(y);
            ux = @(x, y) 2*pi*cos(2*pi*x).*exp(y);
            uy = u;
            f = @(x, y) (1 - 4*pi^2)*u(x, y);
            isPeriodic = [true; false];
        otherwise
            u = @(x, y) exp(x).*sin(2*pi*y);
            ux = u;
            uy = @(x, y) 2*pi*exp(x).*cos(2*pi*y);
            f = @(x, y) (1 - 4*pi^2)*u(x, y);
            isPeriodic = [false; true];
    end
    grid = bc_grid2D(m, m, isPeriodic);
    % A periodic edge takes no condition, so its coefficients are not read.
    onEdge = ~[isPeriodic(1); isPeriodic(1); isPeriodic(2); isPeriodic(2)];
    alpha = [2; 3; 4; 5].*onEdge;
    beta = [1; 1; 1; 1].*onEdge;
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
    % U at the bottom and top, as makeBCValues documents.
    v = {alpha(1)*u(0, centers) - beta(1)*ux(0, centers); ...
         alpha(2)*u(1, centers) + beta(2)*ux(1, centers); ...
         alpha(3)*u(x, 0) - beta(3)*uy(x, 0); ...
         alpha(4)*u(x, 1) + beta(4)*uy(x, 1)};
    % The values of a periodic axis are not read.
    v(~onEdge) = {[]};
    [A, b] = addScalarBC(lap2D(k, grid), f(X(:), Y(:)), k, ...
                         makeBC(alpha, beta, grid), makeBCValues(v, grid));
    solutionError = max(abs(A\b - u(X(:), Y(:))));
end
