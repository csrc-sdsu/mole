function [passed, total, testFunctions] = test_lap2D(runTests)
% PURPOSE
% Test two-dimensional Laplacian assembly, axis ordering, and error handling.
%
% SYNTAX
% test_lap2D()
% [passed, total] = test_lap2D()
% [~, total, testFunctions] = test_lap2D(false)
%
% DESCRIPTION
% Exercises all supported orders and all four combinations of periodic and
% nonperiodic axes. Compares L with the 1D Laplacians applied along x and
% y, checks that the zero rows of L are exactly the nonperiodic boundary
% points, and checks grids from validateGrid and the input errors lap2D
% reports. The 1D coefficients are tested by the 1D Laplacian suites.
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
        @testValidatedGrids, @testInvalidGrid, @testInvalidOrder, ...
        @testAxisCellCounts, @testInvalidDimension, ...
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
        for px = [false, true]
            for py = [false, true]
                grid = grid_fixture(2*k+1, 2*k+4, px, py);
                context = sprintf('k=%d, periodic=[%d %d]', k, px, py);
                L = lap2D(k, grid);

                % A nonperiodic axis adds its two boundary values to the
                % cell centers. L takes and returns values at these points.
                cx = grid.m + 2*~px;
                cy = grid.n + 2*~py;
                assert(issparse(L), [context ': operator must remain sparse.']);
                assert(isequal(size(L), [cx*cy, cx*cy]), ...
                       [context ': incorrect operator dimensions.']);

                % Rows for points on a nonperiodic boundary, corners
                % included, must be zero; every other row must have
                % coefficients.
                [I, J] = ndgrid(1:cx, 1:cy);
                onBoundary = (~px & (I == 1 | I == cx)) | (~py & (J == 1 | J == cy));
                assert(isequal(full(~any(L, 2)), onBoundary(:)), ...
                       [context ': zero rows must be exactly the boundary points.']);

                % A fixed, nonseparable field checks both axes of L.
                values = 1:cx*cy;
                U = reshape(sin(values/7) + cos(values.^2/23), cx, cy);
                [x, y] = axis_fixtures(grid);
                expected = apply_axes(U, lap(k, x), lap(k, y), grid);
                difference = norm(L*U(:) - expected(:), inf);
                % Allow round-off from different summation orders, scaled to the data.
                tolerance = 128*eps*max(1, norm(L, inf)*norm(U(:), inf));
                assert(difference <= tolerance, ...
                       sprintf('%s: axis application differs by %.3g; tolerance %.3g.', ...
                               context, difference, tolerance));
            end
        end
    end
end

function testLoggerForms()
    % With or without an error object, lap2D returns the same L, prints
    % nothing, and records no errors.
    grid = grid_fixture(9, 11, false, true);
    errors = MOLE_errors();
    % Capture printed output; successful construction should be quiet.
    defaultOutput = evalc('L = lap2D(4, grid);');
    explicitOutput = evalc('reference = lap2D(4, grid, errors);');
    assert(isequal(L, reference), 'The optional logger must not change the operator.');
    assert(isempty(defaultOutput) && isempty(explicitOutput), ...
           'Successful construction must not print diagnostics.');
    assert(errors.getNumErrors() == 0, 'A valid grid must not record errors.');
    assert(~errors.haveErrors(), 'The logger must remain clear after success.');
end

function testValidatedGrids()
    % validateGrid marks an axis periodic when its dc and nc are all zero;
    % lap2D must match the grid_fixture operator with the same flags.
    for px = [false, true]
        for py = [false, true]
            % Dirichlet ends (dc = 1) on nonperiodic axes, none on periodic ones.
            dc = double([~px; ~px; ~py; ~py]);
            params = struct('m', 9, 'n', 11, 'dx', .125, 'dy', .23, ...
                            'bc', struct('dc', dc, 'nc', zeros(4, 1)));
            grid = validateGrid(params);
            context = sprintf('periodic=[%d %d]', px, py);
            assert(grid.valid && isequal(grid.bc.isPeriodic, [px; py]), ...
                   [context ': validateGrid did not produce the expected flags.']);
            assert(isequal(lap2D(4, grid), lap2D(4, grid_fixture(9, 11, px, py))), ...
                   [context ': validated grid changed the operator.']);
        end
    end
end

function testInvalidGrid()
    % Reject a grid whose validation flag is false.
    grid = grid_fixture(9, 11, false, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() lap2D(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testInvalidOrder()
    % Cover each rejected range: below two, odd, and even above eight.
    % 9 and 11 cells are too few for k = 10, so this also checks that lap2D
    % reports the order before the cell count.
    grid = grid_fixture(9, 11, false, false);
    for k = [0, 3, 10]
        errors = MOLE_errors();
        expect_mole_error(@() lap2D(k, grid, errors), 'MOLE_ERR_OP_INVALID_ORDER', errors);
    end
end

function testAxisCellCounts()
    % For k = 4, each axis needs 9 cells. 8 would still satisfy the gradient,
    % and div2D would report its own divergence error, so lap2D must report
    % the Laplacian error itself. Fail each axis in turn.
    counts = [8, 11; 9, 8];
    for index = 1:size(counts, 1)
        grid = grid_fixture(counts(index, 1), counts(index, 2), false, false);
        errors = MOLE_errors();
        expect_mole_error(@() lap2D(4, grid, errors), ...
                          'MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', errors);
    end
end

function testInvalidDimension()
    % Reject both the wrong dimension and a nonscalar dimension field.
    for dim = {1, 3, [2, 2]}
        grid = grid_fixture(9, 11, false, false);
        grid.dim = dim{1};
        errors = MOLE_errors();
        expect_mole_error(@() lap2D(4, grid, errors), 'MOLE_ERR_INVALID_GRID_DIM', errors);
    end
end

function testInvalidPeriodicCount()
    % Two axes require two flags; test both one flag and three flags.
    for flags = {false, false(3, 1)}
        grid = grid_fixture(9, 11, false, false);
        grid.bc.isPeriodic = flags{1};
        errors = MOLE_errors();
        expect_mole_error(@() lap2D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
    end
end

function testInvalidPeriodicType()
    grid = grid_fixture(9, 11, false, false);
    % Numeric zero/one values have the right count but are not logical flags.
    grid.bc.isPeriodic = [0; 1];
    errors = MOLE_errors();
    expect_mole_error(@() lap2D(4, grid, errors), 'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testMissingGrid()
    % Without a grid no error object can be passed, so only the ID is checked.
    expect_mole_error(@() lap2D(4), 'MOLE_ERR_INVALID_ARGS');
end

function expected = apply_axes(U, Lx, Ly, grid)
    % Expected L*U without kron: Lx acts along x on the columns through the
    % y-centers (iy), and Ly acts along y on the rows through the x-centers
    % (ix). Points on a nonperiodic boundary are left at zero.
    flags = grid.bc.isPeriodic;
    ix = (1:grid.m) + ~flags(1);
    iy = (1:grid.n) + ~flags(2);
    expected = zeros(size(U));

    % The first dimension already corresponds to x, so Lx acts on columns.
    expected(:, iy) = Lx*U(:, iy);

    % Ly acts along the second dimension, so it multiplies each row of U.
    expected(ix, :) = expected(ix, :) + U(ix, :)*Ly.';
end

function grid = grid_fixture(m, n, px, py)
    % Set only the grid fields lap2D reads; no coordinates are generated.
    grid = struct('dim', 2, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'dx', .125, 'dy', .23, ...
                  'bc', struct('isPeriodic', [px; py]));
end

function [x, y] = axis_fixtures(grid)
    % Build each axis's 1D grid the same way div2D and grad2D do.
    x = struct('dim', 1, 'topology', grid.topology, 'valid', grid.valid, ...
               'm', grid.m, 'dx', grid.dx, ...
               'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    y = x;
    y.m = grid.n;
    y.dx = grid.dy;
    y.bc.isPeriodic = grid.bc.isPeriodic(2);
end
