function [passed, total, testFunctions] = test_addScalarBC1D(runTests)
% PURPOSE
% Test that addScalarBC1D, addScalarBC1Dlhs, and addScalarBC1Drhs add 1D
% boundary conditions to a linear system and report input errors.
%
% SYNTAX
% test_addScalarBC1D()
% [passed, total] = test_addScalarBC1D()
% [~, total, testFunctions] = test_addScalarBC1D(false)
%
% DESCRIPTION
% addScalarBC1D: checks that a periodic grid leaves A and b unchanged, that a
% nonperiodic grid replaces the first and last rows of A and entries of b,
% that a row vector b keeps its shape, that a grid from validateGrid gives
% the same system, that a boundary-value problem converges, and the input
% errors it reports or passes on.
% addScalarBC1Dlhs: checks the Robin boundary rows against gradNonPeriodic
% at orders 2, 4, 6, and 8, the Dirichlet and Neumann rows at order 4, the
% zero matrices of a periodic grid, and its input errors.
% addScalarBC1Drhs: checks that the boundary values are placed at the given
% indices of b, and its input errors.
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
        @testValidatedGrid, ...
        @testPoissonConvergence, ...
        @testLoggerForms, ...
        @testInvalidGrid, ...
        @testCoefficientSizes, ...
        @testSystemSizeMismatch, ...
        @testNonSquareMatrix, ...
        @testMismatchedVector, ...
        @testBoundaryValueSize, ...
        @testInvalidOrder, ...
        @testLhsRobinRows, ...
        @testLhsDirichlet, ...
        @testLhsNeumann, ...
        @testLhsPeriodicGrid, ...
        @testLhsLoggerForms, ...
        @testLhsInvalidGrid, ...
        @testLhsCoefficientSizes, ...
        @testLhsInvalidOrder, ...
        @testLhsInsufficientCells, ...
        @testRhsBoundaryEntries, ...
        @testRhsLoggerForms, ...
        @testRhsValueSize, ...
        @testRhsIndexCount};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

% Cases for addScalarBC1D

function testPeriodicSystemUnchanged()
    % With every coefficient zero the grid is periodic, so A and b are
    % returned unchanged and the boundary values v are not read. A periodic
    % system holds only the m = 17 cell centers: sample_system(15) has 17
    % unknowns, so this also shows the m+2 size check is skipped.
    grid = bc_grid(17, [0; 0], [0; 0]);
    [A, b] = sample_system(15);
    output = evalc('[A1, b1] = addScalarBC1D(A, b, 2, grid, []);');
    assert(isequal(A1, A), 'A must be unchanged on a periodic grid.');
    assert(isequal(b1, b), 'b must be unchanged on a periodic grid.');
    assert(isempty(output), ['Unexpected boundary output: ' output]);
end

function testRobinSystem()
    % On a nonperiodic grid the first and last rows of A become the left and
    % right boundary rows, and the first and last entries of b become v.
    % Every other row of A and entry of b is kept.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    v = [7; 8];
    for k = [2, 4, 6, 8]
        [A1, b1] = addScalarBC1D(A, b, k, grid, v);
        [leftRow, rightRow] = boundary_rows(k, grid);
        expectedA = A;
        expectedA(1, :) = full(leftRow);
        expectedA(end, :) = full(rightRow);
        expectedB = b;
        expectedB([1, end]) = v;
        assert(isequal(full(A1), expectedA), sprintf('Unexpected A for k = %d.', k));
        assert(isequal(full(b1), expectedB), sprintf('Unexpected b for k = %d.', k));
    end
end

function testRowVectorB()
    % b may be a row vector. It stays a row vector and gets the same entries
    % as the column vector b.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    [~, columnB] = addScalarBC1D(A, b, 4, grid, [7; 8]);
    [~, rowB] = addScalarBC1D(A, b', 4, grid, [7; 8]);
    assert(isequal(size(rowB), size(b')), 'A row vector b must stay a row vector.');
    assert(isequal(rowB', columnB), 'A row vector b must get the same entries as a column vector.');
end

function testValidatedGrid()
    % A complete grid built by validateGrid gives the same system as the
    % minimal grid that the other cases use.
    bc = struct('dc', [2; 3], 'nc', [4; 5]);
    params = struct('topology', 'uniform', 'm', 17, 'dx', 1/17, 'bc', bc);
    validated = validateGrid(params);
    [A, b] = sample_system(17);
    v = [7; 8];
    [A1, b1] = addScalarBC1D(A, b, 4, validated, v);
    [A2, b2] = addScalarBC1D(A, b, 4, bc_grid(17, [2; 3], [4; 5]), v);
    assert(isequal(A1, A2), 'A differs between the validated and minimal grids.');
    assert(isequal(b1, b2), 'b differs between the validated and minimal grids.');
end

function testPoissonConvergence()
    % Solve u'' = exp(x) on [0, 1] with a Robin condition u + du/dn = g at
    % each end: u(0) - u'(0) = 0 on the left, where the outward normal
    % points in -x, and u(1) + u'(1) = 2e on the right. The exact solution
    % is u = exp(x). With b0 nonzero at both ends, the solution is only
    % right if both outward normal signs are right.
    % Doubling m must reduce the largest error by more than 2^(k-1).
    for k = [2, 4]
        solutionError = zeros(1, 2);
        for level = 1:2
            m = 20*2^(level-1);
            grid = bc_grid(m, [1; 1], [1; 1]);
            % Cell centers plus the two boundary points, where u is unknown.
            x = [0; ((1:m)' - .5)/m; 1];
            [A, b] = addScalarBC1D(lap(k, grid), exp(x), k, grid, [0; 2*exp(1)]);
            solutionError(level) = max(abs(A\b - exp(x)));
        end
        assert(all(isfinite(solutionError)));
        assert(solutionError(1) > 0);
        assert(solutionError(2) < solutionError(1)/2^(k-1), ...
               sprintf('The boundary-value solution did not converge at order %d.', k));
    end
end

function testLoggerForms()
    % With or without an error object, a valid call returns the same system,
    % records no errors, and prints nothing.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    defaultOutput = evalc('[referenceA, referenceB] = addScalarBC1D(A, b, 4, grid, [7; 8]);');
    explicitOutput = evalc('[A1, b1] = addScalarBC1D(A, b, 4, grid, [7; 8], errors);');
    assert(isequal(A1, referenceA), 'The optional logger must not change A.');
    assert(isequal(b1, referenceB), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testInvalidGrid()
    % Reject a grid with valid = false, periodic or not, and record it in
    % the error object. On a periodic grid addScalarBC1Dlhs is never called,
    % so only addScalarBC1D's own check can reject it.
    [A, b] = sample_system(17);
    grids = {bc_grid(17, [0; 0], [0; 0]), bc_grid(17, [2; 3], [4; 5])};
    for i = 1:numel(grids)
        grid = grids{i};
        grid.valid = false;
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC1D(A, b, 4, grid, [7; 8], errors), ...
                          'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
    end
end

function testCoefficientSizes()
    % Reject the four coefficients of a 2D grid, which would be misread as a
    % left and right pair, and an empty coefficient vector, which would stop
    % with an index error instead of a MOLE error. All-zero 2D coefficients
    % make the grid periodic, where addScalarBC1Dlhs is never called, so
    % only addScalarBC1D's own check can reject them. Also reject two dc and
    % then two nc values held in a 3-dimensional array. validateGrid rejects
    % such coefficients, but bc_grid keeps them as given, so these cases
    % reach the boundary functions' own checks.
    [A, b] = sample_system(17);
    badGrids = {bc_grid(17, zeros(4, 1), zeros(4, 1)), ...
                bc_grid(17, [1; 1; 1; 1], [0; 0; 0; 0]), ...
                bc_grid(17, [1; 1], []), ...
                bc_grid(17, reshape([2; 3], 1, 1, 2), [4; 5]), ...
                bc_grid(17, [2; 3], reshape([4; 5], 1, 1, 2))};
    for i = 1:numel(badGrids)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC1D(A, b, 4, badGrids{i}, [7; 8], errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testSystemSizeMismatch()
    % On a nonperiodic grid A must be grid.m+2 by grid.m+2, the size of the
    % boundary matrices. A square system for m = 19 is rejected on a grid
    % with m = 17; b matches A, so only the size check can fail.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(19);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1D(A, b, 4, grid, [7; 8], errors), ...
                      'MOLE_ERR_OP_INPUT_SIZE_MISMATCH', errors);
end

function testNonSquareMatrix()
    % Reject a non-square A. b matches the columns of A, so only the square
    % check can fail.
    grid = bc_grid(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1D(ones(19, 18), ones(18, 1), 4, grid, [7; 8], errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testMismatchedVector()
    % Reject a b whose length differs from the number of columns of A.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, ~] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1D(A, ones(18, 1), 4, grid, [7; 8], errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testBoundaryValueSize()
    % On a nonperiodic grid v must be 2x1: reject three values, a row, and
    % two values held in a 3-dimensional array.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    for v = {[7; 8; 9], [7, 8], reshape([7; 8], 1, 1, 2)}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC1D(A, b, 4, grid, v{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testInvalidOrder()
    % addScalarBC1D does not check k itself. gradNonPeriodic, called through
    % addScalarBC1Dlhs, rejects k = 3. The error must be recorded on the
    % caller's error object, which shows that the object is passed on.
    grid = bc_grid(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1D(A, b, 3, grid, [7; 8], errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBC1Dlhs

function testLhsRobinRows()
    % Al and Ar are sparse m+2 by m+2 matrices. Al is nonzero only in its
    % first row and Ar only in its last, and those rows match the expected
    % boundary rows at every order.
    grid = bc_grid(17, [2; 3], [4; 5]);
    for k = [2, 4, 6, 8]
        [Al, Ar] = addScalarBC1Dlhs(k, grid);
        [leftRow, rightRow] = boundary_rows(k, grid);
        assert(issparse(Al) && issparse(Ar), 'Al and Ar must be sparse.');
        assert(isequal(size(Al), [19, 19]) && isequal(size(Ar), [19, 19]), ...
               sprintf('Unexpected size of Al or Ar for k = %d.', k));
        assert(nnz(Al(2:end, :)) == 0, sprintf('Al must be zero below row 1 for k = %d.', k));
        assert(nnz(Ar(1:end-1, :)) == 0, sprintf('Ar must be zero above the last row for k = %d.', k));
        assert(isequal(full(Al(1, :)), full(leftRow)), sprintf('Unexpected left row for k = %d.', k));
        assert(isequal(full(Ar(end, :)), full(rightRow)), sprintf('Unexpected right row for k = %d.', k));
    end
end

function testLhsDirichlet()
    % With b0 = 0 on both sides, a0 is the only entry: on the diagonal of the
    % first row of Al and of the last row of Ar.
    grid = bc_grid(17, [2; 3], [0; 0]);
    [Al, Ar] = addScalarBC1Dlhs(4, grid);
    assert(isequal(full(Al), full(sparse(1, 1, 2, 19, 19))), 'Unexpected Dirichlet Al.');
    assert(isequal(full(Ar), full(sparse(19, 19, 3, 19, 19))), 'Unexpected Dirichlet Ar.');
end

function testLhsNeumann()
    % With a0 = 0 on both sides, each boundary row is b0 times the outward
    % normal derivative: minus the first gradient row on the left, and the
    % last gradient row on the right.
    grid = bc_grid(17, [0; 0], [4; 5]);
    G = gradNonPeriodic(4, grid);
    [Al, Ar] = addScalarBC1Dlhs(4, grid);
    assert(isequal(full(Al(1, :)), full(-4*G(1, :))), ...
           'The left Neumann row must be -b0 times the first gradient row.');
    assert(isequal(full(Ar(end, :)), full(5*G(end, :))), ...
           'The right Neumann row must be b0 times the last gradient row.');
    assert(nnz(Al(2:end, :)) == 0 && nnz(Ar(1:end-1, :)) == 0, ...
           'Only the boundary rows may be nonzero.');
end

function testLhsPeriodicGrid()
    % On a periodic grid every coefficient is zero, so Al and Ar are zero
    % m+2 by m+2 matrices. addScalarBC1Dlhs uses gradNonPeriodic whatever
    % the periodic flag, so the call still succeeds without errors.
    grid = bc_grid(17, [0; 0], [0; 0]);
    errors = MOLE_errors();
    [Al, Ar] = addScalarBC1Dlhs(4, grid, errors);
    assert(isequal(size(Al), [19, 19]) && isequal(size(Ar), [19, 19]), ...
           'Unexpected size of Al or Ar.');
    assert(nnz(Al) == 0 && nnz(Ar) == 0, 'Al and Ar must be zero on a periodic grid.');
    assert(isequal(errors.getNumErrors(), 0), 'A periodic grid must not record errors.');
end

function testLhsLoggerForms()
    % With or without an error object, a valid call returns the same
    % matrices, records no errors, and prints nothing.
    grid = bc_grid(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    defaultOutput = evalc('[referenceAl, referenceAr] = addScalarBC1Dlhs(4, grid);');
    explicitOutput = evalc('[Al, Ar] = addScalarBC1Dlhs(4, grid, errors);');
    assert(isequal(Al, referenceAl), 'The optional logger must not change Al.');
    assert(isequal(Ar, referenceAr), 'The optional logger must not change Ar.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testLhsInvalidGrid()
    % Reject a grid with valid = false and record it in the error object.
    grid = bc_grid(17, [2; 3], [4; 5]);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1Dlhs(4, grid, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testLhsCoefficientSizes()
    % Reject the four coefficients of a 2D grid, which would be misread as a
    % left and right pair, an empty coefficient vector, which would stop
    % with an index error instead of a MOLE error, and two dc and then two
    % nc values held in a 3-dimensional array, as in testCoefficientSizes.
    badGrids = {bc_grid(17, [1; 1; 1; 1], [0; 0; 0; 0]), ...
                bc_grid(17, [1; 1], []), ...
                bc_grid(17, reshape([2; 3], 1, 1, 2), [4; 5]), ...
                bc_grid(17, [2; 3], reshape([4; 5], 1, 1, 2))};
    for i = 1:numel(badGrids)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC1Dlhs(4, badGrids{i}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testLhsInvalidOrder()
    % gradNonPeriodic rejects k = 3 and records it on the error object that
    % addScalarBC1Dlhs passes to it.
    grid = bc_grid(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1Dlhs(3, grid, errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testLhsInsufficientCells()
    % Reject m = 7 for k = 4: the gradient needs at least 2*k = 8 cells.
    grid = bc_grid(7, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1Dlhs(4, grid, errors), ...
                      'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
end

% Cases for addScalarBC1Drhs

function testRhsBoundaryEntries()
    % b(vec(1)) and b(vec(2)) become v(1) and v(2), and every other entry is
    % kept. The indices come from vec, not from the ends of b: checked with
    % interior indices, plain end indices, and the sparse index vector that
    % addScalarBC1D builds.
    b = (1:5)';
    sparseEnds = sparse([1; 2], [1; 1], [1; 5], 2, 1);
    indexVectors = {[2; 4], [1; 5], sparseEnds};
    expected = {[1; 7; 3; 8; 5], [7; 2; 3; 4; 8], [7; 2; 3; 4; 8]};
    for i = 1:numel(indexVectors)
        b1 = addScalarBC1Drhs(b, [7; 8], indexVectors{i});
        assert(isequal(b1, expected{i}), sprintf('Unexpected b for index vector %d.', i));
    end
end

function testRhsLoggerForms()
    % With or without an error object, a valid call returns the same b,
    % records no errors, and prints nothing.
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBC1Drhs((1:5)'', [7; 8], [1; 5]);');
    explicitOutput = evalc('b1 = addScalarBC1Drhs((1:5)'', [7; 8], [1; 5], errors);');
    assert(isequal(b1, reference), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testRhsValueSize()
    % v must be 2x1: reject three values, a row, and two values held in a
    % 3-dimensional array.
    for v = {[7; 8; 9], [7, 8], reshape([7; 8], 1, 1, 2)}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC1Drhs((1:5)', v{1}, [1; 5], errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testRhsIndexCount()
    % vec must hold exactly two indices, one per boundary.
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC1Drhs((1:5)', [7; 8], [1; 3; 5], errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

% Local helpers

function grid = bc_grid(m, dc, nc)
    % Minimal 1D grid on [0, 1] with the fields the boundary functions read:
    % valid, m, dx, bc.dc, bc.nc, and bc.isPeriodic. As in validateGrid, the
    % grid is periodic only when every coefficient is zero.
    bc = struct('dc', dc, 'nc', nc, 'isPeriodic', ~any([dc(:); nc(:)]));
    grid = struct('m', m, 'dx', 1/m, 'valid', true, 'bc', bc);
end

function [A, b] = sample_system(m)
    % Deterministic stand-ins for an operator and right-hand side with m+2
    % unknowns. Every entry is distinct and nonzero, so a row or entry that
    % is wrongly kept or wrongly cleared changes the result.
    n = m + 2;
    A = reshape(1:n^2, n, n)/n^2;
    b = (1:n)'/n;
end

function [leftRow, rightRow] = boundary_rows(k, grid)
    % Expected first row of Al and last row of Ar for a0 u + b0 du/dn = g.
    % du/dn is the outward normal derivative: -du/dx at the left boundary
    % and du/dx at the right, given by the first and last gradient rows.
    G = gradNonPeriodic(k, grid);
    n = grid.m + 2;
    leftRow = sparse(1, 1, grid.bc.dc(1), 1, n) - grid.bc.nc(1)*G(1, :);
    rightRow = sparse(1, n, grid.bc.dc(2), 1, n) + grid.bc.nc(2)*G(end, :);
end
