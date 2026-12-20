function [passed, total, testFunctions] = test_addScalarBC1D(runTests)
% PURPOSE
% Test that makeBC, makeBCValues, addScalarBC, addScalarBClhs, and
% addScalarBCrhs add boundary conditions on a 1D grid to a linear system
% and report input errors.
%
% SYNTAX
% test_addScalarBC1D()
% [passed, total] = test_addScalarBC1D()
% [~, total, testFunctions] = test_addScalarBC1D(false)
%
% DESCRIPTION
% makeBC, makeBCValues and addScalarBC: check that a periodic grid leaves A
% and b unchanged whatever its coefficients are, that a nonperiodic grid
% replaces the first and last rows of A and entries of b, that a row vector
% b keeps its shape, that a grid from validateGrid gives the same system,
% that a boundary-value problem converges, and the input errors they report
% or pass on, including a side with alpha = 0 and beta = 0 and a nonfinite
% coefficient.
% addScalarBClhs: checks the Robin boundary rows against gradNonPeriodic
% at orders 2, 4, 6, and 8, the Dirichlet and Neumann rows at order 4, the
% scalar 0 outputs of a periodic grid, and its input errors.
% addScalarBCrhs: checks that the boundary values are placed at the given
% indices of b on a nonperiodic grid only, and its input errors.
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
        @testValidatedGrid, ...
        @testPoissonConvergence, ...
        @testLoggerForms, ...
        @testInvalidGrid, ...
        @testCoefficientSizes, ...
        @testIncompleteSide, ...
        @testNonFiniteCoefficient, ...
        @testUnsupportedTopology, ...
        @testValuesDimMismatch, ...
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

% Cases for makeBC, makeBCValues and addScalarBC

function testPeriodicSystemUnchanged()
    % A periodic grid has no boundary, so A and b are returned unchanged and
    % the values in v are not read. A periodic system holds only the m = 17
    % cell centers: sample_system(15) has 17 unknowns, so this also shows
    % the m+2 size check is skipped.
    grid = bc_grid(17, true);
    [A, b] = sample_system(15);
    bcObj = makeBC([0; 0], [0; 0], grid);
    valuesObj = makeBCValues({[]; []}, grid);
    output = evalc('[A1, b1] = addScalarBC(A, b, 2, bcObj, valuesObj);');
    assert(isequal(A1, A), 'A must be unchanged on a periodic grid.');
    assert(isequal(b1, b), 'b must be unchanged on a periodic grid.');
    assert(isempty(output), ['Unexpected boundary output: ' output]);
end

function testPeriodicIgnoresCoefficients()
    % Periodicity comes from the grid, never from the coefficients, so a
    % periodic grid is left alone even with nonzero alpha and beta and
    % nonempty values. The same coefficients on a nonperiodic grid do change
    % the system, which shows they would have been used if read.
    [A, b] = sample_system(15);
    periodic = bc_grid(17, true);
    bcObj = makeBC([2; 3], [4; 5], periodic);
    valuesObj = makeBCValues({7; 8}, periodic);
    [A1, b1] = addScalarBC(A, b, 4, bcObj, valuesObj);
    assert(isequal(A1, A), 'A must be unchanged on a periodic grid.');
    assert(isequal(b1, b), 'b must be unchanged on a periodic grid.');

    [A, b] = sample_system(17);
    [A2, b2] = addScalarBC(A, b, 4, bc_obj(17, [2; 3], [4; 5]), bc_values(17, {7; 8}));
    assert(~isequal(A2, A) && ~isequal(b2, b), ...
           'The same coefficients must change the system on a nonperiodic grid.');
end

function testRobinSystem()
    % On a nonperiodic grid the first and last rows of A become the left and
    % right boundary rows, and the first and last entries of b become v{1}
    % and v{2}. Every other row of A and entry of b is kept.
    grid = bc_grid(17);
    alpha = [2; 3];
    beta = [4; 5];
    bcObj = makeBC(alpha, beta, grid);
    [A, b] = sample_system(17);
    v = {7; 8};
    valuesObj = makeBCValues(v, grid);
    for k = [2, 4, 6, 8]
        [A1, b1] = addScalarBC(A, b, k, bcObj, valuesObj);
        [leftRow, rightRow] = boundary_rows(k, grid, alpha, beta);
        expectedA = A;
        expectedA(1, :) = full(leftRow);
        expectedA(end, :) = full(rightRow);
        expectedB = b;
        expectedB([1, end]) = [v{1}; v{2}];
        assert(isequal(full(A1), expectedA), sprintf('Unexpected A for k = %d.', k));
        assert(isequal(full(b1), expectedB), sprintf('Unexpected b for k = %d.', k));
    end
end

function testRowVectorB()
    % b may be a row vector. It stays a row vector and gets the same entries
    % as the column vector b.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    valuesObj = bc_values(17, {7; 8});
    [A, b] = sample_system(17);
    [~, columnB] = addScalarBC(A, b, 4, bcObj, valuesObj);
    [~, rowB] = addScalarBC(A, b', 4, bcObj, valuesObj);
    assert(isequal(size(rowB), size(b')), 'A row vector b must stay a row vector.');
    assert(isequal(rowB', columnB), 'A row vector b must get the same entries as a column vector.');
end

function testValidatedGrid()
    % A complete grid built by validateGrid gives the same system as the
    % minimal grid that the other cases use. The coefficients are no longer
    % grid fields, so the grid is built from its geometry alone.
    params = struct('topology', 'uniform', 'm', 17, 'dx', 1/17);
    validated = validateGrid(params);
    [A, b] = sample_system(17);
    v = {7; 8};
    [A1, b1] = addScalarBC(A, b, 4, makeBC([2; 3], [4; 5], validated), ...
                           makeBCValues(v, validated));
    [A2, b2] = addScalarBC(A, b, 4, bc_obj(17, [2; 3], [4; 5]), bc_values(17, v));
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
            grid = bc_grid(m);
            % Cell centers plus the two boundary points, where u is unknown.
            x = [0; ((1:m)' - .5)/m; 1];
            [A, b] = addScalarBC(lap(k, grid), exp(x), k, ...
                                 makeBC([1; 1], [1; 1], grid), ...
                                 makeBCValues({0; 2*exp(1)}, grid));
            solutionError(level) = max(abs(A\b - exp(x)));
        end
        assert(all(isfinite(solutionError)));
        assert(solutionError(1) > 0);
        assert(solutionError(2) < solutionError(1)/2^(k-1), ...
               sprintf('The boundary-value solution did not converge at order %d.', k));
    end
end

function testLoggerForms()
    % With or without an error object, a valid call of makeBC, makeBCValues
    % and addScalarBC returns the same system, records no errors, and prints
    % nothing.
    grid = bc_grid(17);
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    defaultOutput = evalc(['[referenceA, referenceB] = addScalarBC(A, b, 4, ' ...
                           'makeBC([2; 3], [4; 5], grid), makeBCValues({7; 8}, grid));']);
    explicitOutput = evalc(['[A1, b1] = addScalarBC(A, b, 4, ' ...
                            'makeBC([2; 3], [4; 5], grid, errors), ' ...
                            'makeBCValues({7; 8}, grid, errors), errors);']);
    assert(isequal(A1, referenceA), 'The optional logger must not change A.');
    assert(isequal(b1, referenceB), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testInvalidGrid()
    % Reject a grid with valid = false in makeBC and in makeBCValues, and a
    % bcObj with valid = false in addScalarBC, periodic or not, and record
    % each in the error object.
    [A, b] = sample_system(17);
    for periodic = [false, true]
        grid = bc_grid(17, periodic);
        bcObj = makeBC([2; 3], [4; 5], grid);
        valuesObj = makeBCValues({7; 8}, grid);
        bcObj.valid = false;
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC(A, b, 4, bcObj, valuesObj, errors), ...
                          'MOLE_ERR_BC_NOT_APPLIED', errors);
        grid.valid = false;
        errors = MOLE_errors();
        expect_mole_error(@() makeBC([2; 3], [4; 5], grid, errors), ...
                          'MOLE_ERR_BC_GRID_HAS_ERRORS', errors);
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues({7; 8}, grid, errors), ...
                          'MOLE_ERR_BC_GRID_HAS_ERRORS', errors);
    end
end

function testCoefficientSizes()
    % makeBC needs one coefficient per side of the grid: reject the four
    % coefficients of a 2D grid, which would be misread as a left and right
    % pair, an empty coefficient vector, which would stop with an index
    % error instead of a MOLE error, a row pair, and two values held in a
    % 3-dimensional array. alpha and beta are checked separately, so a bad
    % one is reported wherever it is.
    grid = bc_grid(17);
    badPairs = {{zeros(4, 1), zeros(4, 1)}, ...
                {[1; 1; 1; 1], [0; 0; 0; 0]}, ...
                {[1; 1], []}, ...
                {[], [1; 1]}, ...
                {[2, 3], [4; 5]}, ...
                {reshape([2; 3], 1, 1, 2), [4; 5]}, ...
                {[2; 3], reshape([4; 5], 1, 1, 2)}};
    for i = 1:numel(badPairs)
        pair = badPairs{i};
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(pair{1}, pair{2}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testIncompleteSide()
    % On a nonperiodic grid each side needs a nonzero alpha or beta. The
    % right side has both, so makeBC rejects the left side, where both are
    % zero, and names it.
    errors = MOLE_errors();
    caught = expect_mole_error(@() makeBC([0; 3], [0; 5], bc_grid(17), errors), ...
                               'MOLE_ERR_BC_INCOMPLETE_SIDE', errors);
    assert(~isempty(strfind(caught.message, 'side 1 (left)')), ...
           'The error must name the left side.');
end

function testNonFiniteCoefficient()
    % A nonfinite coefficient on a nonperiodic side would spread NaN or Inf
    % through its boundary row, so makeBC rejects it in alpha and in beta.
    badPairs = {{[NaN; 3], [4; 5]}, {[2; Inf], [4; 5]}, ...
                {[2; 3], [NaN; 5]}, {[2; 3], [4; -Inf]}};
    for i = 1:numel(badPairs)
        pair = badPairs{i};
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(pair{1}, pair{2}, bc_grid(17), errors), ...
                          'MOLE_ERR_BC_INCOMPLETE_SIDE', errors);
    end
end

function testUnsupportedTopology()
    % The boundary rows come from the nonperiodic gradient of a uniform
    % axis, so addScalarBC rejects any other topology.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    bcObj.topology = 'curvilinear';
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bcObj, bc_values(17, {7; 8}), errors), ...
                      'MOLE_ERR_BC_UNSUPPORTED_TOPOLOGY', errors);
end

function testValuesDimMismatch()
    % The coefficients and the values must describe grids of the same
    % dimension, so that their side orders agree.
    valuesObj = bc_values(17, {7; 8});
    valuesObj.dim = 2;
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bc_obj(17, [2; 3], [4; 5]), ...
                                      valuesObj, errors), ...
                      'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
end

function testSystemSizeMismatch()
    % On a nonperiodic grid A must be bcObj.m+2 by bcObj.m+2, the size of
    % the boundary matrices. A square system for m = 19 is rejected on a
    % grid with m = 17; b matches A, so only the size check can fail.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    [A, b] = sample_system(19);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bcObj, bc_values(17, {7; 8}), errors), ...
                      'MOLE_ERR_OP_INPUT_SIZE_MISMATCH', errors);
end

function testNonSquareMatrix()
    % Reject a non-square A. b matches the columns of A, so only the square
    % check can fail.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(ones(19, 18), ones(18, 1), 4, bcObj, ...
                                      bc_values(17, {7; 8}), errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testMismatchedVector()
    % Reject a b whose length differs from the number of columns of A.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    [A, ~] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, ones(18, 1), 4, bcObj, ...
                                      bc_values(17, {7; 8}), errors), ...
                      'MOLE_ERR_INVALID_ARGS', errors);
end

function testBoundaryValueSize()
    % v must be a 2x1 cell array with one value for each side of the
    % nonperiodic grid: reject three values, a 1x2 cell array, two values
    % held in a 3-dimensional cell array, a numeric 2x1 vector, and two
    % values for the left side. makeBCValues reports all of these, so a bad
    % set is caught when the values are built rather than when they are
    % applied.
    grid = bc_grid(17);
    for v = {{7; 8; 9}, {7, 8}, reshape({7; 8}, 1, 1, 2), [7; 8], {[7; 9]; 8}}
        errors = MOLE_errors();
        expect_mole_error(@() makeBCValues(v{1}, grid, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testInvalidOrder()
    % addScalarBC does not check k itself. addScalarBClhs rejects k = 3.
    % The error must be recorded on the caller's error object, which shows
    % that the object is passed on.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    [A, b] = sample_system(17);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 3, bcObj, bc_values(17, {7; 8}), errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

% Cases for addScalarBClhs

function testLhsRobinRows()
    % addScalarBClhs returns a 2x1 cell array. Its left and right entries
    % are sparse m+2 by m+2 matrices: the left one is nonzero only in its
    % first row and the right one only in its last, and those rows match
    % the expected boundary rows at every order.
    grid = bc_grid(17);
    alpha = [2; 3];
    beta = [4; 5];
    bcObj = makeBC(alpha, beta, grid);
    for k = [2, 4, 6, 8]
        Abc = addScalarBClhs(k, bcObj);
        assert(iscell(Abc) && isequal(size(Abc), [2, 1]), 'The output must be a 2x1 cell array.');
        Al = Abc{1};
        Ar = Abc{2};
        [leftRow, rightRow] = boundary_rows(k, grid, alpha, beta);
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
    Abc = addScalarBClhs(4, bc_obj(17, [2; 3], [0; 0]));
    assert(isequal(full(Abc{1}), full(sparse(1, 1, 2, 19, 19))), 'Unexpected Dirichlet Al.');
    assert(isequal(full(Abc{2}), full(sparse(19, 19, 3, 19, 19))), 'Unexpected Dirichlet Ar.');
end

function testLhsNeumann()
    % With a0 = 0 on both sides, each boundary row is b0 times the outward
    % normal derivative: minus the first gradient row on the left, and the
    % last gradient row on the right.
    grid = bc_grid(17);
    G = gradNonPeriodic(4, grid);
    Abc = addScalarBClhs(4, makeBC([0; 0], [4; 5], grid));
    Al = Abc{1};
    Ar = Abc{2};
    assert(isequal(full(Al(1, :)), full(-4*G(1, :))), ...
           'The left Neumann row must be -b0 times the first gradient row.');
    assert(isequal(full(Ar(end, :)), full(5*G(end, :))), ...
           'The right Neumann row must be b0 times the last gradient row.');
    assert(nnz(Al(2:end, :)) == 0 && nnz(Ar(1:end-1, :)) == 0, ...
           'Only the boundary rows may be nonzero.');
end

function testLhsPeriodicGrid()
    % A periodic grid has no boundary, so both outputs are the scalar 0, as
    % for a periodic axis in 2D and 3D, and the call records no errors.
    bcObj = makeBC([0; 0], [0; 0], bc_grid(17, true));
    errors = MOLE_errors();
    Abc = addScalarBClhs(4, bcObj, errors);
    assert(isequal(Abc, {0; 0}), 'Both outputs must be 0 on a periodic grid.');
    assert(isequal(errors.getNumErrors(), 0), 'A periodic grid must not record errors.');
end

function testLhsLoggerForms()
    % With or without an error object, a valid call returns the same
    % matrices, records no errors, and prints nothing.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBClhs(4, bcObj);');
    explicitOutput = evalc('Abc = addScalarBClhs(4, bcObj, errors);');
    assert(isequal(Abc, reference), 'The optional logger must not change Al or Ar.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testLhsInvalidGrid()
    % Reject a bcObj with valid = false and record it in the error object.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    bcObj.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, bcObj, errors), ...
                      'MOLE_ERR_BC_NOT_APPLIED', errors);
end

function testLhsInvalidOrder()
    % addScalarBClhs rejects k = 3 and records it on the error object
    % passed to it.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(3, bcObj, errors), ...
                      'MOLE_ERR_OP_INVALID_ORDER', errors);
end

function testLhsInsufficientCells()
    % Reject m = 7 for k = 4: the gradient needs at least 2*k = 8 cells.
    bcObj = bc_obj(7, [2; 3], [4; 5]);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, bcObj, errors), ...
                      'MOLE_ERR_OP_INSUFFICIENT_CELLS', errors);
end

% Cases for addScalarBCrhs

function testRhsBoundaryEntries()
    % b(rows{1}) and b(rows{2}) become v{1} and v{2}, and every other entry
    % is kept. The indices come from rows, not from the ends of b: checked
    % with interior indices and plain end indices. addScalarBCrhs reads
    % only valid, dim, and isPeriodic from bcObj, so a short b is paired
    % with the bcObj of a larger grid. On a periodic grid nothing is set.
    b = (1:5)';
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    valuesObj = bc_values(17, {7; 8});
    indexSets = {{2; 4}, {1; 5}};
    expected = {[1; 7; 3; 8; 5], [7; 2; 3; 4; 8]};
    for i = 1:numel(indexSets)
        b1 = addScalarBCrhs(b, bcObj, valuesObj, indexSets{i});
        assert(isequal(b1, expected{i}), sprintf('Unexpected b for index set %d.', i));
    end
    periodic = bc_grid(17, true);
    periodicObj = makeBC([0; 0], [0; 0], periodic);
    periodicValues = makeBCValues({[]; []}, periodic);
    assert(isequal(addScalarBCrhs(b, periodicObj, periodicValues, {0; 0}), b), ...
           'b must be unchanged on a periodic grid.');
end

function testRhsLoggerForms()
    % With or without an error object, a valid call returns the same b,
    % records no errors, and prints nothing.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    valuesObj = bc_values(17, {7; 8});
    errors = MOLE_errors();
    defaultOutput = evalc('reference = addScalarBCrhs((1:5)'', bcObj, valuesObj, {1; 5});');
    explicitOutput = evalc('b1 = addScalarBCrhs((1:5)'', bcObj, valuesObj, {1; 5}, errors);');
    assert(isequal(b1, reference), 'The optional logger must not change b.');
    assert(isequal(errors.getNumErrors(), 0), 'A valid call must not record errors.');
    assert(isequal(errors.haveErrors(), false), 'The logger must remain clear after success.');
    assert(isempty(defaultOutput), ['Unexpected boundary output: ' defaultOutput]);
    assert(isempty(explicitOutput), ['Unexpected boundary output: ' explicitOutput]);
end

function testRhsValueSize()
    % valuesObj.v must be a 2x1 cell array. makeBCValues checks this, so
    % these objects are edited after it to reach the check addScalarBCrhs
    % makes of its own: reject three values, a 1x2 cell array, two values
    % held in a 3-dimensional cell array, and a numeric 2x1 vector.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    for v = {{7; 8; 9}, {7, 8}, reshape({7; 8}, 1, 1, 2), [7; 8]}
        valuesObj = bc_values(17, {7; 8});
        valuesObj.v = v{1};
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs((1:5)', bcObj, valuesObj, {1; 5}, errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testRhsIndexCount()
    % rows must be a 2x1 cell array with one index for each value: reject a
    % numeric 2x1 vector of indices and two indices for the one left value.
    bcObj = bc_obj(17, [2; 3], [4; 5]);
    valuesObj = bc_values(17, {7; 8});
    for rows = {[1; 5], {[1; 3]; 5}}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs((1:5)', bcObj, valuesObj, rows{1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

% Local helpers

function grid = bc_grid(m, isPeriodic)
    % Minimal 1D grid on [0, 1] with the fields makeBC and makeBCValues
    % read: dim, valid, topology, m, dx, and bc.isPeriodic. Periodicity is
    % an input of the grid, so it is given here rather than derived from the
    % boundary coefficients, which are no longer grid fields.
    if nargin < 2
        isPeriodic = false;
    end
    grid = struct('dim', 1, 'topology', 'uniform', 'm', m, 'dx', 1/m, ...
                  'valid', true, 'bc', struct('isPeriodic', isPeriodic));
end

function bcObj = bc_obj(m, alpha, beta)
    % Coefficients of a nonperiodic 1D grid with m cells.
    bcObj = makeBC(alpha, beta, bc_grid(m));
end

function valuesObj = bc_values(m, v)
    % Boundary values of a nonperiodic 1D grid with m cells.
    valuesObj = makeBCValues(v, bc_grid(m));
end

function [A, b] = sample_system(m)
    % Deterministic stand-ins for an operator and right-hand side with m+2
    % unknowns. Every entry is distinct and nonzero, so a row or entry that
    % is wrongly kept or wrongly cleared changes the result.
    n = m + 2;
    A = reshape(1:n^2, n, n)/n^2;
    b = (1:n)'/n;
end

function [leftRow, rightRow] = boundary_rows(k, grid, alpha, beta)
    % Expected first row of Al and last row of Ar for a0 u + b0 du/dn = g.
    % du/dn is the outward normal derivative: -du/dx at the left boundary
    % and du/dx at the right, given by the first and last gradient rows.
    G = gradNonPeriodic(k, grid);
    n = grid.m + 2;
    leftRow = sparse(1, 1, alpha(1), 1, n) - beta(1)*G(1, :);
    rightRow = sparse(1, n, alpha(2), 1, n) + beta(2)*G(end, :);
end
