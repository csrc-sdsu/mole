function [passed, total, testFunctions] = test_addScalarBC3D(runTests)
% PURPOSE
% Test that makeBC, makeBCValues, addScalarBC, addScalarBClhs, and
% addScalarBCrhs add boundary conditions on a 3D grid to a linear system
% and report input errors.
%
% SYNTAX
% test_addScalarBC3D()
% [passed, total] = test_addScalarBC3D()
% [~, total, testFunctions] = test_addScalarBC3D(false)
%
% DESCRIPTION
% makeBC, makeBCValues and addScalarBC: check that a grid with all three
% axes periodic leaves A and b unchanged whatever its coefficients are,
% that a nonperiodic grid replaces the rows of A
% and entries of b at the boundary points, that a row vector b keeps its
% shape, that boundary-value problems with nonperiodic and partly periodic
% axes converge, and the input errors they report or pass on, including a
% face with alpha = 0 and beta = 0.
% addScalarBClhs: checks which rows each face matrix fills, edges and
% corners included, the scalar 0 returned for a periodic axis, and its
% input errors, including k and the cell count of each axis.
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
        @testFaceValueSizes, ...
        @testNonSquareMatrix, ...
        @testMismatchedVector, ...
        @testSystemSizeMismatch, ...
        @testInvalidOrder, ...
        @testLhsFaceRows, ...
        @testLhsPeriodicAxis, ...
        @testLhsLoggerForms, ...
        @testLhsInvalidGrid, ...
        @testLhsInsufficientCells, ...
        @testLhsInvalidOrder, ...
        @testRhsFaceValues, ...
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
    % With all three axes periodic there is no boundary, so A and b are
    % returned unchanged and the boundary values in v are not read. The
    % system holds only the m*n*o cell centers. The sizes are those of
    % robin_case.
    robinGrid = robin_case();
    m = robinGrid.m;
    n = robinGrid.n;
    o = robinGrid.o;
    grid = bc_grid3D(m, n, o, true(3, 1));
    [A, b] = sample_system(m*n*o);
    bcObj = makeBC(zeros(6, 1), zeros(6, 1), grid);
    valuesObj = makeBCValues(cell(6, 1), grid);
    output = evalc('[A1, b1] = addScalarBC(A, b, 4, bcObj, valuesObj);');
    assert(isequal(A1, A), 'A must be unchanged when all axes are periodic.');
    assert(isequal(b1, b), 'b must be unchanged when all axes are periodic.');
    assert(isempty(output), ['Unexpected boundary output: ' output]);
end

function testPeriodicIgnoresCoefficients()
    % Periodicity comes from the grid, never from the coefficients, so a
    % grid with every axis periodic is left alone even with the nonzero
    % coefficients of robin_case, which do change the system on the
    % nonperiodic grid of that case.
    [robinGrid, robinA, robinB, robinV, alpha, beta] = robin_case();
    m = robinGrid.m;
    n = robinGrid.n;
    o = robinGrid.o;
    grid = bc_grid3D(m, n, o, true(3, 1));
    [A, b] = sample_system(m*n*o);
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(cell(6, 1), grid);
    [A1, b1] = addScalarBC(A, b, 4, bcObj, valuesObj);
    assert(isequal(A1, A), 'A must be unchanged when all axes are periodic.');
    assert(isequal(b1, b), 'b must be unchanged when all axes are periodic.');

    [A2, b2] = addScalarBC(robinA, robinB, 4, makeBC(alpha, beta, robinGrid), ...
                           makeBCValues(robinV, robinGrid));
    assert(~isequal(A2, robinA) && ~isequal(b2, robinB), ...
           'The same coefficients must change the system on a nonperiodic grid.');
end

function testRobinSystem()
    % With all axes nonperiodic, U is m+2 by n+2 by o+2 with x along the
    % first dimension, y along the second, and z along the third. A point
    % shared by two or three faces belongs to one face only: the front and
    % back faces have all their points, the bottom and top faces have every
    % x point at the z cell centers, and the left and right faces have the
    % y and z cell centers. Their rows of A become the boundary rows and
    % their entries of b become v, in the documented order: y then z on the
    % left and right, x then z on the bottom and top, and x then y on the
    % front and back. Every other row and entry is kept.
    [grid, A, b, v, alpha, beta] = robin_case();
    m = grid.m;
    n = grid.n;
    o = grid.o;
    mx = m + 2;
    ny = n + 2;
    nz = o + 2;
    [A1, b1] = addScalarBC(A, b, 4, makeBC(alpha, beta, grid), ...
                           makeBCValues(v, grid));

    [leftRow, rightRow] = boundary_rows(4, m, grid.dx, alpha(1:2), beta(1:2));
    [bottomRow, topRow] = boundary_rows(4, n, grid.dy, alpha(3:4), beta(3:4));
    [frontRow, backRow] = boundary_rows(4, o, grid.dz, alpha(5:6), beta(5:6));
    % Point (i, j, l) of U is entry i + (j-1)*mx + (l-1)*mx*ny of U(:).
    point = @(i, j, l) i + (j - 1)*mx + (l - 1)*mx*ny;
    % Unit row vectors that pick one point along x, y, or z. For example,
    % kron(ez(l), kron(ey(j), row)) places a 1D x row at y point j and z
    % point l.
    ex = @(i) sparse(1, i, 1, 1, mx);
    ey = @(j) sparse(1, j, 1, 1, ny);
    ez = @(l) sparse(1, l, 1, 1, nz);
    expectedA = A;
    expectedB = b;
    for l = 2:nz-1
        for j = 2:ny-1
            faceIndex = (j - 1) + (l - 2)*n;    % y fastest, then z
            expectedA(point(1, j, l), :) = full(kron(ez(l), kron(ey(j), leftRow)));
            expectedA(point(mx, j, l), :) = full(kron(ez(l), kron(ey(j), rightRow)));
            expectedB(point(1, j, l)) = v{1}(faceIndex);
            expectedB(point(mx, j, l)) = v{2}(faceIndex);
        end
        for i = 1:mx
            faceIndex = i + (l - 2)*mx;         % x fastest, then z
            expectedA(point(i, 1, l), :) = full(kron(ez(l), kron(bottomRow, ex(i))));
            expectedA(point(i, ny, l), :) = full(kron(ez(l), kron(topRow, ex(i))));
            expectedB(point(i, 1, l)) = v{3}(faceIndex);
            expectedB(point(i, ny, l)) = v{4}(faceIndex);
        end
    end
    for j = 1:ny
        for i = 1:mx
            faceIndex = i + (j - 1)*mx;         % x fastest, then y
            expectedA(point(i, j, 1), :) = full(kron(frontRow, kron(ey(j), ex(i))));
            expectedA(point(i, j, nz), :) = full(kron(backRow, kron(ey(j), ex(i))));
            expectedB(point(i, j, 1)) = v{5}(faceIndex);
            expectedB(point(i, j, nz)) = v{6}(faceIndex);
        end
    end
    assert(isequal(full(A1), expectedA), 'Unexpected A with all axes nonperiodic.');
    assert(isequal(b1, expectedB), 'Unexpected b with all axes nonperiodic.');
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
    % Solve lap(u) = f on [0, 1]^3 with a Robin condition a0 u + b0 du/dn = g
    % on each nonperiodic face, for four setups: no axis periodic, then the
    % x-, y-, or z-axis periodic (see poisson_error). The solution is only
    % right if every outward normal sign, the edges and corners, the
    % ordering of v, and the periodic axis are handled correctly.
    % Doubling m, n, and o must reduce the largest error by more than
    % 2^(k-1).
    for k = [2, 4]
        for setup = 1:4
            solutionError = zeros(1, 2);
            for level = 1:2
                solutionError(level) = poisson_error(k, 10*2^(level-1), setup);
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
    % makeBC needs one coefficient per face: reject the two of a 1D grid and
    % the four of a 2D grid. Both are too few for six faces, so they would
    % stop with an index error instead of a MOLE error. It also rejects six
    % alpha and then six beta values held in a 3-dimensional array.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    badPairs = {{[2; 3], beta}, ...
                {alpha, (1:4)'}, ...
                {reshape(alpha, 1, 1, 6), beta}, ...
                {alpha, reshape(beta, 1, 1, 6)}};
    for i = 1:numel(badPairs)
        pair = badPairs{i};
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(pair{1}, pair{2}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testIncompleteSide()
    % On a nonperiodic axis each face needs a nonzero alpha or beta. makeBC
    % rejects the back face, where both are zero, and names it.
    grid = bc_grid3D(8, 9, 10, false(3, 1));
    errors = MOLE_errors();
    caught = expect_mole_error(@() makeBC([2; 3; 4; 5; 6; 0], ...
                                          [8; 9; 10; 11; 12; 0], grid, errors), ...
                               'MOLE_ERR_BC_INCOMPLETE_SIDE', errors);
    assert(~isempty(strfind(caught.message, 'side 6 (back)')), ...
           'The error must name the back face.');
end

function testBoundaryValueType()
    % v must be a 6x1 cell array with one vector per face: reject a 6x1
    % numeric vector, a 1x6 cell array, and a 6x1x2 cell array.
    [grid, ~, ~, v] = robin_case();
    for badV = {ones(6, 1), v', cat(3, v, v)}
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues(badV{1}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testFaceValueSizes()
    % Each face needs one value per boundary point, in a column vector. With
    % no axis periodic that is n*o on the left and right, (m+2)*o on the
    % bottom and top, and (m+2)*(n+2) on the front and back. Reject a short
    % right face, a bottom face without its x end points, a front face
    % without its y end points, and a left face whose n*o values are held
    % in a 3-dimensional array. makeBCValues reports all of these, so a bad
    % set is caught when the values are built rather than when they are
    % applied.
    [grid, ~, ~, v] = robin_case();
    m = grid.m;
    n = grid.n;
    o = grid.o;
    % Each row holds a face number and the values given for it.
    badFaces = {2, ones(n*o - 1, 1); ...
                3, ones(m*o, 1); ...
                5, ones((m + 2)*n, 1); ...
                1, reshape(v{1}, n, 1, o)};
    for i = 1:size(badFaces, 1)
        badV = v;
        badV{badFaces{i, 1}} = badFaces{i, 2};
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues(badV, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
    % With a periodic x-axis U has m*(n+2)*(o+2) points, so the bottom,
    % top, front, and back faces have m points along x. goodV is accepted,
    % and each of those faces given the values of the nonperiodic case,
    % with m+2 points along x, is rejected.
    periodicX = bc_grid3D(m, n, o, [true; false; false]);
    goodV = {[]; []; ones(m*o, 1); ones(m*o, 1); ones(m*(n + 2), 1); ones(m*(n + 2), 1)};
    makeBCValues(goodV, periodicX);
    for side = 3:6
        badV = goodV;
        badV{side} = v{side};
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues(badV, periodicX, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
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
    % A must have one row per point of U, (m+2)*(n+2)*(o+2) here. A square
    % system for m+1 x cells, (m+3)*(n+2)*(o+2), is rejected on the grid of
    % robin_case; b matches A and v matches the grid, so only the size
    % check can fail.
    [grid, ~, ~, v, alpha, beta] = robin_case();
    [A, b] = sample_system((grid.m + 3)*(grid.n + 2)*(grid.o + 2));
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

function testLhsFaceRows()
    % addScalarBClhs returns a 6x1 cell array, one entry per face. With all
    % axes nonperiodic, each entry is a sparse N by N matrix,
    % N = (m+2)*(n+2)*(o+2), that is nonzero only in the rows of its own
    % face (see face_rows). Together the six matrices fill every boundary
    % point of U exactly once and no interior point.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    sz = [grid.m, grid.n, grid.o] + 2;
    N = prod(sz);
    outputs = addScalarBClhs(4, makeBC(alpha, beta, grid));
    assert(iscell(outputs) && isequal(size(outputs), [6, 1]), 'The output must be a 6x1 cell array.');
    expectedRows = face_rows(sz, false(1, 3));
    faces = face_names();
    actualRows = cell(6, 1);
    for s = 1:6
        assert(issparse(outputs{s}) && isequal(size(outputs{s}), [N, N]), ...
               sprintf('The %s matrix must be sparse and %d by %d.', faces{s}, N, N));
        actualRows{s} = find(any(outputs{s}, 2));
        assert(isequal(actualRows{s}, expectedRows{s}), ...
               sprintf('The %s matrix must be nonzero only in the %s face rows.', faces{s}, faces{s}));
    end
    U = reshape(1:N, sz);
    interior = U(2:end-1, 2:end-1, 2:end-1);
    assert(isequal(sort(vertcat(actualRows{:})), setdiff((1:N)', interior(:))), ...
           'The faces must fill every boundary point exactly once.');
end

function testLhsPeriodicAxis()
    % A periodic axis has no boundary, so its two outputs are the scalar 0,
    % whatever its coefficients are. The other four are N by N, where the
    % periodic axis has only its cell centers and no end points: every point
    % along it gets a boundary row. Each axis is made periodic in turn,
    % keeping the coefficients of robin_case to show they are not what makes
    % an axis periodic.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    cells = [grid.m, grid.n, grid.o];
    faces = face_names();
    for a = 1:3
        isPeriodic = false(1, 3);
        isPeriodic(a) = true;
        periodicGrid = bc_grid3D(cells(1), cells(2), cells(3), isPeriodic);
        sz = cells + 2*~isPeriodic;
        N = prod(sz);
        outputs = addScalarBClhs(4, makeBC(alpha, beta, periodicGrid));
        expectedRows = face_rows(sz, isPeriodic);
        for s = 1:6
            if isPeriodic(ceil(s/2))
                assert(isequal(outputs{s}, 0), ...
                       sprintf('The %s output must be 0 on a periodic axis.', faces{s}));
            else
                assert(isequal(size(outputs{s}), [N, N]) && ...
                       isequal(find(any(outputs{s}, 2)), expectedRows{s}), ...
                       sprintf('The %s matrix must fill its face rows when axis %d is periodic.', ...
                               faces{s}, a));
            end
        end
    end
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
           'The optional logger must not change the face matrices.');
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
    % Each nonperiodic axis needs at least 2*k cells. With k = 4, x, y, and
    % z are given 7 cells in turn. The error must name that axis, not the m
    % of the 1D grid that gradNonPeriodic sees for every axis. A periodic
    % axis builds no boundary rows, so a short periodic z-axis is accepted.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    cells = [grid.m, grid.n, grid.o];
    axisNames = 'mno';
    for a = 1:3
        shortCells = cells;
        shortCells(a) = 7;
        shortGrid = bc_grid3D(shortCells(1), shortCells(2), shortCells(3), ...
                              false(3, 1));
        errors = MOLE_errors();
        caught = expect_mole_error(@() addScalarBClhs(4, makeBC(alpha, beta, shortGrid), errors), ...
                                   'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
        assert(~isempty(strfind(caught.message, ['grid.' axisNames(a)])), ...
               sprintf('The error for a short axis must name grid.%s.', axisNames(a)));
    end
    shortPeriodicZ = bc_grid3D(cells(1), cells(2), 3, [false; false; true]);
    Abc = addScalarBClhs(4, makeBC(alpha, beta, shortPeriodicZ));
    [~, ~, ~, ~, Abcf, Abcz] = Abc{:};
    assert(isequal(Abcf, 0) && isequal(Abcz, 0), ...
           'A short periodic z-axis must be accepted and give 0 front and back outputs.');
end

function testLhsInvalidOrder()
    % k is checked before the cell counts, so k = 10 is reported as an
    % invalid order although every axis has fewer than 2*k = 20 cells.
    [grid, ~, ~, ~, alpha, beta] = robin_case();
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(10, makeBC(alpha, beta, grid), errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBCrhs

function testRhsFaceValues()
    % b(rows{s}) becomes v{s} for each side of a nonperiodic axis, and every
    % other entry is kept. The indices and values of a periodic axis are not
    % used, so the 0 indices that addScalarBC passes for a periodic axis,
    % with the [] values a caller gives there, leave b unchanged, although
    % their lengths differ.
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
           'Unexpected b with all axes nonperiodic.');

    m = grid.m;
    n = grid.n;
    o = grid.o;
    periodicX = bc_grid3D(m, n, o, [true; false; false]);
    periodicObj = makeBC(alpha, beta, periodicX);
    periodicValues = makeBCValues({[]; []; ones(m*o, 1); ones(m*o, 1); ...
                                   ones(m*(n + 2), 1); ones(m*(n + 2), 1)}, periodicX);
    periodicValues.v = [{[]; []}; v(3:6)];
    expected = b;
    expected(vertcat(rows{3:6})) = vertcat(v{3:6});
    b1 = addScalarBCrhs(b, periodicObj, periodicValues, [{0; 0}; rows(3:6)]);
    assert(isequal(b1, expected), ...
           'Only the bottom, top, front, and back values may be set on a periodic x-axis.');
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
    % valuesObj.v and rows must each be a 6x1 cell array with one vector per
    % face: reject a numeric v, rows given as a 1x6 cell array, and v and
    % then rows given as a 6x1x2 cell array. makeBCValues checks v, so the
    % object is edited after it to reach the check addScalarBCrhs makes of
    % its own.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    % Each row holds the v and rows of one call, one of them malformed, and
    % the error that malformed input raises: a bad v is reported as a wrong
    % side count, a bad rows as an invalid argument.
    badInputs = {(21:26)',   rows,               'MOLE_ERR_BC_WRONG_SIDE_COUNT'; ...
                 v,            rows',              'MOLE_ERR_INVALID_ARGS'; ...
                 cat(3, v, v), rows,               'MOLE_ERR_BC_WRONG_SIDE_COUNT'; ...
                 v,            cat(3, rows, rows), 'MOLE_ERR_INVALID_ARGS'};
    for i = 1:size(badInputs, 1)
        valuesObj = makeBCValues(robinV, grid);
        valuesObj.v = badInputs{i, 1};
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, badInputs{i, 2}, errors), ...
                          badInputs{i, 3}, errors);
    end
end

function testRhsIndexCount()
    % Each index in rows{s} takes one value of v{s}, so a face of a
    % nonperiodic axis with one index too few is rejected.
    [b, rows, v] = rhs_case();
    [grid, ~, ~, robinV, alpha, beta] = robin_case();
    bcObj = makeBC(alpha, beta, grid);
    valuesObj = makeBCValues(robinV, grid);
    valuesObj.v = v;
    rows{5} = rows{5}(1:end-1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, rows, errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

% Local helpers

function grid = bc_grid3D(m, n, o, isPeriodic)
    % 3D grid on [0, 1]^3 built by validateGrid. Periodicity is an input of
    % the grid, one flag per axis, so it is given here rather than derived
    % from the boundary coefficients, which are no longer grid fields.
    params = struct('m', m, 'n', n, 'o', o, 'dx', 1/m, 'dy', 1/n, 'dz', 1/o, ...
                    'bc', struct('isPeriodic', isPeriodic(:)));
    grid = validateGrid(params);
end

function [grid, A, b, v, alpha, beta] = robin_case()
    % The common case: m = 8, n = 9, and o = 10 (all different, so swapped
    % axes show), every axis nonperiodic with different Robin coefficients
    % on each face, a matching system, and distinct values for every face
    % point.
    m = 8;
    n = 9;
    o = 10;
    grid = bc_grid3D(m, n, o, false(3, 1));
    alpha = (2:7)';
    beta = (8:13)';
    [A, b] = sample_system((m + 2)*(n + 2)*(o + 2));
    % One value per point of each face, in the order of v.
    counts = [n*o; n*o; (m + 2)*o; (m + 2)*o; (m + 2)*(n + 2); (m + 2)*(n + 2)];
    v = arrayfun(@(s) (1:counts(s))' + 1000*s, (1:6)', 'UniformOutput', false);
end

function [A, b] = sample_system(N)
    % Deterministic stand-ins for an operator and right-hand side with N
    % unknowns. Every entry is distinct and nonzero, so a row or entry that
    % is wrongly kept or wrongly cleared changes the result.
    A = reshape(1:N^2, N, N)/N^2;
    b = (1:N)'/N;
end

function [b, rows, v] = rhs_case()
    % A small right-hand side with distinct indices and values for each
    % face, ordered [left; right; bottom; top; front; back]. The last two
    % entries of b are not on any face. addScalarBCrhs reads only valid,
    % dim, and isPeriodic from bcObj, so the rhs cases pair this b with the
    % bcObj of larger grids: that of robin_case and, in testRhsFaceValues,
    % one with a periodic x-axis.
    b = (1:16)';
    rows = {[1; 2]; [3; 4]; [5; 6]; [7; 8]; [9; 10; 11]; [12; 13; 14]};
    v = {[21; 22]; [23; 24]; [25; 26]; [27; 28]; [29; 30; 31]; [32; 33; 34]};
end

function names = face_names()
    % Face names in the order of v, alpha, and beta, for assertion messages.
    names = {'left', 'right', 'bottom', 'top', 'front', 'back'};
end

function rows = face_rows(sz, isPeriodic)
    % Expected rows of each face of U, an array of size sz, as a 6x1 cell
    % array of column vectors in the order [left; right; bottom; top; front;
    % back]. This writes the documented ownership as array indexing,
    % independently of the kron products in the code. Face s fixes its own
    % axis, ceil(s/2), at its first or last point. A point it shares with a
    % later axis belongs to that axis's faces, so the face leaves out the two
    % end points of every later nonperiodic axis: the left and right faces
    % those of y and z, and the bottom and top faces those of z. A periodic
    % axis has no faces, so its entries stay empty.
    U = reshape(1:prod(sz), sz);
    rows = cell(6, 1);
    for s = 1:6
        a = ceil(s/2);
        if isPeriodic(a)
            continue;
        end
        index = {':', ':', ':'};
        if mod(s, 2) == 1
            index{a} = 1;
        else
            index{a} = sz(a);
        end
        for later = a+1:3
            if ~isPeriodic(later)
                index{later} = 2:sz(later)-1;
            end
        end
        face = U(index{:});
        rows{s} = face(:);
    end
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

function [f, df, c] = axis_factor(rate, periodic)
    % One factor of the exact u along an axis, its derivative, and the
    % constant c with f'' = c*f: exp(rate*s) along a nonperiodic axis, and
    % sin(2*pi*s), which is periodic on [0, 1], along a periodic one.
    if periodic
        f = @(s) sin(2*pi*s);
        df = @(s) 2*pi*cos(2*pi*s);
        c = -4*pi^2;
    else
        f = @(s) exp(rate*s);
        df = @(s) rate*exp(rate*s);
        c = rate^2;
    end
end

function solutionError = poisson_error(k, m, setup)
    % Largest error of lap(u) = f on an m by m by m grid with a Robin
    % condition a0 u + b0 du/dn = g on each nonperiodic face, where du/dn
    % is -du/dx on the left, du/dx on the right, -du/dy at the bottom,
    % du/dy at the top, -du/dz at the front, and du/dz at the back. The
    % exact u = fx(x)*fy(y)*fz(z) (see axis_factor) grows as exp(x/2),
    % exp(y), and exp(3*z/2) along nonperiodic axes and is sin(2*pi*s)
    % along the periodic one:
    %   setup 1:       no axis periodic
    %   setup 2, 3, 4: the x-, y-, or z-axis periodic
    % The growth rates differ, so u varies differently along the two
    % directions of each face and a face read in the wrong order changes
    % the solution. The coefficients keep g from being zero on any face, so
    % g varies along each face as u does.
    isPeriodic = false(1, 3);
    if setup > 1
        isPeriodic(setup - 1) = true;
    end
    [fx, dfx, cx] = axis_factor(1/2, isPeriodic(1));
    [fy, dfy, cy] = axis_factor(1, isPeriodic(2));
    [fz, dfz, cz] = axis_factor(3/2, isPeriodic(3));
    u = @(x, y, z) fx(x).*fy(y).*fz(z);
    ux = @(x, y, z) dfx(x).*fy(y).*fz(z);
    uy = @(x, y, z) fx(x).*dfy(y).*fz(z);
    uz = @(x, y, z) fx(x).*fy(y).*dfz(z);
    % A periodic face takes no condition, so its coefficients are not read.
    onFace = ~isPeriodic(ceil((1:6)/2))';
    alpha = [2; 3; 4; 5; 6; 7].*onFace;
    beta = ones(6, 1).*onFace;
    grid = bc_grid3D(m, m, m, isPeriodic);
    % A periodic axis has only its cell centers; a nonperiodic axis also has
    % its two boundary points, where u is unknown.
    centers = ((1:m)' - .5)/m;
    x = centers;
    y = centers;
    z = centers;
    if ~grid.bc.isPeriodic(1)
        x = [0; x; 1];
    end
    if ~grid.bc.isPeriodic(2)
        y = [0; y; 1];
    end
    if ~grid.bc.isPeriodic(3)
        z = [0; z; 1];
    end
    [X, Y, Z] = ndgrid(x, y, z);
    % Face points in the order makeBCValues documents, with the first
    % coordinate changing fastest. The x faces (left and right) have the y
    % and z cell centers, the y faces (bottom and top) every x point and the
    % z cell centers, and the z faces (front and back) every x and y point.
    [xFaceY, xFaceZ] = ndgrid(centers, centers);
    [yFaceX, yFaceZ] = ndgrid(x, centers);
    [zFaceX, zFaceY] = ndgrid(x, y);
    xFaceY = xFaceY(:);
    xFaceZ = xFaceZ(:);
    yFaceX = yFaceX(:);
    yFaceZ = yFaceZ(:);
    zFaceX = zFaceX(:);
    zFaceY = zFaceY(:);
    v = {alpha(1)*u(0, xFaceY, xFaceZ) - beta(1)*ux(0, xFaceY, xFaceZ); ...
         alpha(2)*u(1, xFaceY, xFaceZ) + beta(2)*ux(1, xFaceY, xFaceZ); ...
         alpha(3)*u(yFaceX, 0, yFaceZ) - beta(3)*uy(yFaceX, 0, yFaceZ); ...
         alpha(4)*u(yFaceX, 1, yFaceZ) + beta(4)*uy(yFaceX, 1, yFaceZ); ...
         alpha(5)*u(zFaceX, zFaceY, 0) - beta(5)*uz(zFaceX, zFaceY, 0); ...
         alpha(6)*u(zFaceX, zFaceY, 1) + beta(6)*uz(zFaceX, zFaceY, 1)};
    % The values of a periodic axis are not read.
    v(~onFace) = {[]};
    % lap(u) = (cx + cy + cz)*u, since each factor satisfies f'' = c*f.
    [A, b] = addScalarBC(lap3D(k, grid), (cx + cy + cz)*u(X(:), Y(:), Z(:)), k, ...
                         makeBC(alpha, beta, grid), makeBCValues(v, grid));
    solutionError = max(abs(A\b - u(X(:), Y(:), Z(:))));
end
