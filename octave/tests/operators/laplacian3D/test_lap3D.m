function [passed, total, testFunctions] = test_lap3D(runTests)
% PURPOSE
% Test three-dimensional Laplacian assembly, axis ordering, and error handling.
%
% SYNTAX
% test_lap3D()
% [passed, total] = test_lap3D()
% [~, total, testFunctions] = test_lap3D(false)
%
% DESCRIPTION
% Exercises all supported orders and all eight combinations of periodic
% and nonperiodic axes. Compares L with the 1D Laplacians applied along x,
% y, and z, checks that the zero rows of L are exactly the nonperiodic
% boundary points, and checks grids from validateGrid and the input errors
% lap3D reports. The 1D coefficients are tested by the 1D Laplacian suites.
%
% Passing false lists case handles without constructing operators or
% running cases. Without output arguments, raises MOLETests:Failed after
% every case is reported if any case fails.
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

    % Keep the same case list for direct execution and recursive CI discovery.
    testFunctions = {@testAxisAssembly, @testLoggerForms, ...
        @testPeriodicFlagOrientation, @testValidatedGrids, @testInvalidGrid, ...
        @testInvalidOrder, @testAxisCellCounts, @testInvalidDimension, ...
        @testInvalidPeriodicCount, @testInvalidPeriodicType, @testMissingGrid};
    total = numel(testFunctions);
    passed = 0;
    if ~runTests
        return;
    end

    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testAxisAssembly()
    % Different counts and step sizes per axis make swapped axes detectable.
    for k = [2, 4, 6, 8]
        for mask = 0:7
            flags = logical(bitget(mask, 1:3));
            grid = grid_fixture(2*k+1, 2*k+2, 2*k+4, flags);
            context = sprintf('k=%d, periodic=%s', k, mat2str(flags));
            L = lap3D(k, grid);

            % A nonperiodic axis adds its two boundary values to the cell
            % centers. L takes and returns values at these points.
            cx = grid.m + 2*~flags(1);
            cy = grid.n + 2*~flags(2);
            cz = grid.o + 2*~flags(3);
            points = cx*cy*cz;
            assert(issparse(L), [context ': operator must remain sparse.']);
            assert(isequal(size(L), [points, points]), ...
                   [context ': incorrect operator dimensions.']);

            % Rows for points on a nonperiodic boundary, edges and corners
            % included, must be zero; every other row must have coefficients.
            [I, J, K] = ndgrid(1:cx, 1:cy, 1:cz);
            onBoundary = (~flags(1) & (I == 1 | I == cx)) ...
                       | (~flags(2) & (J == 1 | J == cy)) ...
                       | (~flags(3) & (K == 1 | K == cz));
            assert(isequal(full(~any(L, 2)), onBoundary(:)), ...
                   [context ': zero rows must be exactly the boundary points.']);

            % A fixed, nonseparable field checks all three axes of L.
            values = 1:points;
            U = reshape(sin(values/7) + cos(values.^2/23), cx, cy, cz);
            [x, y, z] = axis_fixtures(grid);
            expected = apply_axes(U, lap(k, x), lap(k, y), lap(k, z), grid);
            difference = norm(L*U(:) - expected(:), inf);
            % Allow round-off from different summation orders, scaled to the data.
            tolerance = 128*eps*max(1, norm(L, inf)*norm(U(:), inf));
            assert(difference <= tolerance, ...
                   sprintf('%s: axis application differs by %.3g; tolerance %.3g.', ...
                           context, difference, tolerance));
        end
    end
end

function testLoggerForms()
    % With or without an error object, lap3D returns the same L, prints
    % nothing, and records no errors.
    grid = grid_fixture(9, 11, 13, [false, true, false]);
    errors = MOLE_errors();
    % Capture printed output; successful construction should be quiet.
    defaultOutput = evalc('L = lap3D(4, grid);');
    explicitOutput = evalc('reference = lap3D(4, grid, errors);');
    assert(isequal(L, reference), 'The optional logger must not change the operator.');
    assert(isempty(defaultOutput) && isempty(explicitOutput), ...
           'Successful construction must not print diagnostics.');
    assert(errors.getNumErrors() == 0, 'A valid grid must not record errors.');
    assert(~errors.haveErrors(), 'The logger must remain clear after success.');
end

function testPeriodicFlagOrientation()
    % Flags describe axes by position, regardless of vector orientation.
    grid = grid_fixture(9, 11, 13, [false, true, false]);
    reference = lap3D(4, grid);
    grid.bc.isPeriodic = grid.bc.isPeriodic(:);
    assert(isequal(lap3D(4, grid), reference), ...
           'Row and column periodic flag vectors must produce the same operator.');
end

function testValidatedGrids()
    % validateGrid marks an axis periodic when its dc and nc are all zero;
    % lap3D must match the grid_fixture operator for both topologies.
    for flags = {false(3, 1), [true; false; true]}
        f = flags{1};
        % Dirichlet ends (dc = 1) on nonperiodic axes, none on periodic ones.
        dc = double(~[f(1); f(1); f(2); f(2); f(3); f(3)]);
        params = struct('m', 9, 'n', 11, 'o', 12, 'dx', .125, 'dy', .23, ...
                        'dz', .375, 'bc', struct('dc', dc, 'nc', zeros(6, 1)));
        grid = validateGrid(params);
        context = sprintf('periodic=%s', mat2str(f.'));
        assert(grid.valid && isequal(grid.bc.isPeriodic, f), ...
               [context ': validateGrid did not produce the expected flags.']);
        assert(isequal(lap3D(4, grid), lap3D(4, grid_fixture(9, 11, 12, f))), ...
               [context ': validated grid changed the operator.']);
    end
end

function testInvalidGrid()
    % Reject a grid whose validation flag is false.
    grid = grid_fixture(9, 11, 13, false(1, 3));
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() lap3D(4, grid, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    % 9, 11, and 13 cells are too few for k = 10, so this also checks that
    % lap3D reports the order before the cell count.
    grid = grid_fixture(9, 11, 13, false(1, 3));
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() lap3D(k, grid, errors), ...
                          'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testAxisCellCounts()
    % For k = 4, make one axis at a time fall to 8 cells: enough for the
    % gradient, one short of the nine-cell Laplacian minimum. div3D would
    % report its own divergence error, so lap3D must report this itself.
    counts = [8, 11, 13; 9, 8, 13; 9, 11, 8];
    for index = 1:size(counts, 1)
        grid = grid_fixture(counts(index, 1), counts(index, 2), ...
                            counts(index, 3), false(1, 3));
        errors = MOLE_errors();
        expect_mole_error(@() lap3D(4, grid, errors), ...
                          'MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', errors);
    end
end

function testInvalidDimension()
    % Reject both the wrong dimension and a nonscalar dimension field.
    for dim = {1, 2, [3, 3]}
        grid = grid_fixture(9, 11, 13, false(1, 3));
        grid.dim = dim{1};
        errors = MOLE_errors();
        expect_mole_error(@() lap3D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_GRID_DIM', errors);
    end
end

function testInvalidPeriodicCount()
    % Incorrect counts must raise a MOLE error before any axis is indexed.
    for flags = {false(0, 1), false, false(2, 1), false(4, 1)}
        grid = grid_fixture(9, 11, 13, flags{1});
        errors = MOLE_errors();
        expect_mole_error(@() lap3D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
    end
end

function testInvalidPeriodicType()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    % Numeric zero/one values have the right count but are not logical flags.
    grid.bc.isPeriodic = [0, 1, 0];
    errors = MOLE_errors();
    expect_mole_error(@() lap3D(4, grid, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testMissingGrid()
    % Without a grid no error object can be passed, so only the ID is checked.
    expect_mole_error(@() lap3D(4), 'MOLE_ERR_INVALID_ARGS');
end

function expected = apply_axes(U, Lx, Ly, Lz, grid)
    % Expected L*U without kron: each 1D Laplacian acts along its own axis,
    % only on the lines through the cell centers (ix, iy, iz) of the other
    % two axes. Points on a nonperiodic boundary are left at zero.
    flags = grid.bc.isPeriodic;
    m = grid.m; n = grid.n; o = grid.o;
    ix = (1:m) + ~flags(1);
    iy = (1:n) + ~flags(2);
    iz = (1:o) + ~flags(3);
    [cx, cy, cz] = size(U);
    expected = zeros(cx, cy, cz);

    % The first dimension already corresponds to x, so no permutation is needed.
    V = reshape(U(:, iy, iz), cx, []);
    expected(:, iy, iz) = reshape(Lx*V, cx, n, o);

    % Put y in the rows for Ly, then restore x/y/z array ordering.
    V = reshape(permute(U(ix, :, iz), [2, 1, 3]), cy, []);
    yValues = permute(reshape(Ly*V, cy, m, o), [2, 1, 3]);
    expected(ix, :, iz) = expected(ix, :, iz) + yValues;

    % Same for z: put z in the rows, apply Lz, then restore x/y/z ordering.
    V = reshape(permute(U(ix, iy, :), [3, 1, 2]), cz, []);
    zValues = permute(reshape(Lz*V, cz, m, n), [2, 3, 1]);
    expected(ix, iy, :) = expected(ix, iy, :) + zValues;
end

function grid = grid_fixture(m, n, o, flags)
    % Set only the grid fields lap3D reads; no coordinates are generated.
    grid = struct('dim', 3, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'o', o, 'dx', .125, 'dy', .23, 'dz', .375, ...
                  'bc', struct('isPeriodic', flags));
end

function [x, y, z] = axis_fixtures(grid)
    % Build each axis's 1D grid the same way div3D and grad3D do.
    x = struct('dim', 1, 'topology', grid.topology, 'valid', grid.valid, ...
               'm', grid.m, 'dx', grid.dx, ...
               'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    y = x;
    y.m = grid.n;
    y.dx = grid.dy;
    y.bc.isPeriodic = grid.bc.isPeriodic(2);
    z = x;
    z.m = grid.o;
    z.dx = grid.dz;
    z.bc.isPeriodic = grid.bc.isPeriodic(3);
end
