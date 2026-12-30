function [passed, total, testFunctions] = test_bcInputGuards(runTests)
% PURPOSE
% Test that every public boundary condition function checks its inputs and
% reports a MOLE error, rather than assuming a well formed object and
% failing with a raw Octave error or a silently wrong result.
%
% SYNTAX
% test_bcInputGuards()
% [passed, total] = test_bcInputGuards()
% [~, total, testFunctions] = test_bcInputGuards(false)
%
% DESCRIPTION
% makeBC, makeBCValues, addScalarBC, addScalarBClhs, and addScalarBCrhs are
% all part of the public interface: they are documented for the user API and
% the boundary suites call the lhs and rhs functions directly. A caller may
% therefore build a bcObj, a valuesObj, or a grid by hand, so none of their
% preconditions can be assumed.
%
% Checks that each function rejects a non-struct input, an input missing a
% field it reads, a dimension outside 1 to 3, periodic flags that are
% numeric or the wrong length, and coefficient vectors with the wrong side
% count; that the lhs function rejects a k that is empty or not scalar,
% which used to pass its order test; and that the rhs function rejects a b
% that is not a numeric vector and row indices that are fractional,
% nonpositive, or past the end of b. That last one is the important case:
% Octave grows a vector to fit an out-of-range assignment, so an unchecked
% index used to pad b with zeros and return a wrong right-hand side with no
% error raised.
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
        @testMakeBCGridShape, ...
        @testMakeBCValuesGridShape, ...
        @testAddScalarBCObjectShape, ...
        @testAddScalarBCOrderType, ...
        @testLhsObjectShape, ...
        @testLhsCoefficientCount, ...
        @testLhsOrderType, ...
        @testRhsObjectShape, ...
        @testRhsRightHandSide, ...
        @testRhsRowIndices, ...
        @testGuardsKeepValidCalls};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

% Cases for the two constructors

function testMakeBCGridShape()
    % makeBC reads grid.valid, dim, topology and bc.isPeriodic, so each one
    % has to be there and usable before it is read.
    g = guard_grid(2);
    alpha = ones(4, 1);
    beta = zeros(4, 1);
    bad = {42, 'grid is not a struct'; ...
           rmfield(g, 'bc'), 'grid has no bc'; ...
           rmfield(g, 'topology'), 'grid has no topology'};
    for i = 1:size(bad, 1)
        errors = MOLE_errors();
        expect_mole_error(@() makeBC(alpha, beta, bad{i, 1}, errors), ...
                          'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    end

    % A dimension outside 1 to 3 would index past the axis name list.
    errors = MOLE_errors();
    expect_mole_error(@() makeBC(alpha, beta, setfield(g, 'dim', 4), errors), ...
                      'MOLE_ERR_INVALID_GRID_DIM', errors);

    % The flags are read one per axis, as logicals.
    numericFlags = g;
    numericFlags.bc.isPeriodic = [0; 0];
    errors = MOLE_errors();
    expect_mole_error(@() makeBC(alpha, beta, numericFlags, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);

    shortFlags = g;
    shortFlags.bc.isPeriodic = false;
    errors = MOLE_errors();
    expect_mole_error(@() makeBC(alpha, beta, shortFlags, errors), ...
                      'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
end

function testMakeBCValuesGridShape()
    % makeBCValues reads fewer grid fields than makeBC: valid, dim, the cell
    % counts, and bc.isPeriodic. It does not read topology, so a grid
    % without one is accepted.
    g = guard_grid(2);
    v = {ones(11, 1); ones(11, 1); ones(11, 1); ones(11, 1)};
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues(v, 42, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues(v, rmfield(g, 'bc'), errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues(v, setfield(g, 'dim', 0), errors), ...
                      'MOLE_ERR_INVALID_GRID_DIM', errors);

    shortFlags = g;
    shortFlags.bc.isPeriodic = false;
    errors = MOLE_errors();
    expect_mole_error(@() makeBCValues(v, shortFlags, errors), ...
                      'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
end

% Cases for addScalarBC

function testAddScalarBCObjectShape()
    % Both objects are checked before either is read.
    [bcObj, valuesObj, A, b] = guard_system(1);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, 42, valuesObj, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, bcObj, 42, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, rmfield(bcObj, 'topology'), ...
                                      valuesObj, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, setfield(bcObj, 'dim', 4), ...
                                      valuesObj, errors), ...
                      'MOLE_ERR_INVALID_GRID_DIM', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBC(A, b, 4, setfield(bcObj, 'isPeriodic', 0), ...
                                      valuesObj, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testAddScalarBCOrderType()
    % k is handed on to addScalarBClhs, so its type is checked here too,
    % where the report can name addScalarBC's own argument.
    [bcObj, valuesObj, A, b] = guard_system(1);
    for k = {[], [2 4], 'four'}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBC(A, b, k{1}, bcObj, valuesObj, errors), ...
                          'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

% Cases for addScalarBClhs

function testLhsObjectShape()
    bcObj = guard_bc(2);
    bad = {42, rmfield(bcObj, 'alpha'), rmfield(bcObj, 'isPeriodic')};
    for i = 1:numel(bad)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBClhs(4, bad{i}, errors), ...
                          'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    end
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, setfield(bcObj, 'dim', 4), errors), ...
                      'MOLE_ERR_INVALID_GRID_DIM', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, setfield(bcObj, 'isPeriodic', [0; 0]), errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBClhs(4, setfield(bcObj, 'isPeriodic', false), errors), ...
                      'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
end

function testLhsCoefficientCount()
    % alpha and beta are indexed two entries at a time, so a short vector
    % would stop with an index error rather than a MOLE error.
    bcObj = guard_bc(2);
    for f = {'alpha', 'beta'}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBClhs(4, setfield(bcObj, f{1}, [1; 1]), errors), ...
                          'MOLE_ERR_BC_WRONG_SIDE_COUNT', errors);
    end
end

function testLhsOrderType()
    % An empty k used to slip through: [] < 2 is empty, and an empty
    % condition is not taken, so the order test passed and k reached
    % gradNonPeriodic. A non-scalar k compared elementwise the same way.
    bcObj = guard_bc(2);
    for k = {[], [2 4], 'four'}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBClhs(k{1}, bcObj, errors), ...
                          'MOLE_ERR_OP_INVALID_ORDER', errors);
    end

    % A fully periodic axis set builds no boundary rows and never uses k,
    % so k is deliberately not checked there.
    periodic = guard_bc(2);
    periodic.isPeriodic = [true; true];
    output = evalc('Abc = addScalarBClhs([], periodic);');
    assert(isequal(Abc, {0; 0; 0; 0}), ...
           'A fully periodic object must return zeros without reading k.');
    assert(isempty(output), ['Unexpected output: ' output]);
end

% Cases for addScalarBCrhs

function testRhsObjectShape()
    [bcObj, valuesObj] = guard_system(1);
    b = (1:5)';
    rows = {2; 4};
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, 42, valuesObj, rows, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, bcObj, rmfield(valuesObj, 'v'), rows, errors), ...
                      'MOLE_ERR_INVALID_INPUT_TYPE', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, setfield(bcObj, 'dim', 7), valuesObj, rows, errors), ...
                      'MOLE_ERR_INVALID_GRID_DIM', errors);
    errors = MOLE_errors();
    expect_mole_error(@() addScalarBCrhs(b, setfield(bcObj, 'isPeriodic', 0), valuesObj, rows, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testRhsRightHandSide()
    % b is assigned into, so it must be able to hold the values without
    % changing shape: reject a matrix, a cell array, and a string.
    [bcObj, valuesObj] = guard_system(1);
    rows = {2; 4};
    for badB = {ones(3, 3), {1, 2, 3}, 'abcde'}
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs(badB{1}, bcObj, valuesObj, rows, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end
end

function testRhsRowIndices()
    % The case that used to be silent. Octave grows a vector to fit an
    % out-of-range assignment, so b(9) = 8 on a five entry b returned a nine
    % entry b padded with zeros and raised nothing at all.
    [bcObj, valuesObj] = guard_system(1);
    b = (1:5)';
    badRows = {{2; 9}, 'index past the end of b'; ...
               {2; 3.5}, 'fractional index'; ...
               {0; 4}, 'index below one'; ...
               {2; -1}, 'negative index'};
    for i = 1:size(badRows, 1)
        errors = MOLE_errors();
        expect_mole_error(@() addScalarBCrhs(b, bcObj, valuesObj, badRows{i, 1}, errors), ...
                          'MOLE_ERR_INVALID_ARGS', errors);
    end

    % The last index b does have is still accepted, so the bound is not off
    % by one. Distinct values are used here so the assertion shows the
    % values landing, not just the absence of an error.
    endValues = makeBCValues({7; 8}, guard_grid(1));
    b1 = addScalarBCrhs(b, bcObj, endValues, {1; 5});
    assert(isequal(b1, [7; 2; 3; 4; 8]), ...
           'An index at the end of b must be accepted.');
    assert(numel(b1) == numel(b), 'b must not change length.');
end

% The guards must not get in the way of a correct call

function testGuardsKeepValidCalls()
    % Every function still accepts well formed input in 1D, 2D, and 3D, and
    % records nothing on the error object.
    for dim = 1:3
        errors = MOLE_errors();
        g = guard_grid(dim);
        numSides = 2*dim;
        alpha = ones(numSides, 1);
        beta = zeros(numSides, 1);
        bcObj = makeBC(alpha, beta, g, errors);
        v = guard_values(g);
        valuesObj = makeBCValues(v, g, errors);
        Abc = addScalarBClhs(2, bcObj, errors);
        assert(isequal(size(Abc), [numSides, 1]), ...
               sprintf('%dD: addScalarBClhs must return one matrix per side.', dim));
        N = size(Abc{1}, 1);
        [A, b] = deal(speye(N), ones(N, 1));
        [A1, b1] = addScalarBC(A, b, 2, bcObj, valuesObj, errors);
        assert(isequal(size(A1), [N, N]) && numel(b1) == N, ...
               sprintf('%dD: addScalarBC must keep the system size.', dim));
        assert(errors.getNumErrors() == 0, ...
               sprintf('%dD: a valid call must not record errors.', dim));
    end
end

% Local helpers

function grid = guard_grid(dim)
    % A validated nonperiodic grid of the requested dimension, with enough
    % cells for k = 2.
    counts = {struct('m', 9), struct('m', 9, 'n', 11), ...
              struct('m', 9, 'n', 11, 'o', 7)};
    params = counts{dim};
    params.topology = 'uniform';
    params.dx = 1/9;
    if dim >= 2
        params.dy = 1/11;
    end
    if dim == 3
        params.dz = 1/7;
    end
    grid = validateGrid(params);
end

function bcObj = guard_bc(dim)
    % Coefficients on the grid above: Dirichlet on every side.
    grid = guard_grid(dim);
    bcObj = makeBC(ones(2*dim, 1), zeros(2*dim, 1), grid);
end

function v = guard_values(grid)
    % One value per boundary point of each side, in the side order, for a
    % grid with no periodic axis.
    dim = grid.dim;
    cells = grid.m;
    if dim >= 2
        cells(2) = grid.n;
    end
    if dim == 3
        cells(3) = grid.o;
    end
    points = cells + 2;
    v = cell(2*dim, 1);
    for s = 1:2*dim
        a = ceil(s/2);
        count = prod(points(1:a-1))*prod(cells(a+1:end));
        v{s} = zeros(count, 1);
    end
end

function [bcObj, valuesObj, A, b] = guard_system(dim)
    % A matching bcObj, valuesObj and system for the grid above.
    grid = guard_grid(dim);
    bcObj = makeBC(ones(2*dim, 1), zeros(2*dim, 1), grid);
    valuesObj = makeBCValues(guard_values(grid), grid);
    N = grid.m + 2;
    if dim >= 2
        N = N*(grid.n + 2);
    end
    if dim == 3
        N = N*(grid.o + 2);
    end
    A = speye(N);
    b = ones(N, 1);
end
