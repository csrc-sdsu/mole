function [passed, total, testFunctions] = test_div3D(runTests)
% PURPOSE
% Test three-dimensional divergence assembly, axis ordering, and error handling.
%
% SYNTAX
% test_div3D()
% [passed, total] = test_div3D()
% [~, total, testFunctions] = test_div3D(false)
%
% DESCRIPTION
% Exercises all supported orders and all eight periodicity combinations.
% Compares sparse operator application with separate axis-wise divergences
% built from the 1D operator, including the zero rows that a nonperiodic
% axis keeps for its boundary values. Checks validated grids, 3D-specific
% input errors, and propagation of 1D errors to the supplied logger.
% One-dimensional stencil accuracy is covered by the 1D divergence suites.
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
    % Unequal counts and spacings make incorrect axis mappings observable.
    for k = [2, 4, 6, 8]
        for mask = 0:7
            flags = logical(bitget(mask, 1:3));
            grid = grid_fixture(2*k+1, 2*k+2, 2*k+4, flags);
            context = sprintf('k=%d, periodic=%s', k, mat2str(flags));
            D = div3D(k, grid);

            % Each nonperiodic axis adds two boundary values to the centers
            % and one face to the interior ones along that axis.
            cx = grid.m + 2*~flags(1);
            cy = grid.n + 2*~flags(2);
            cz = grid.o + 2*~flags(3);
            columns = (grid.m+~flags(1))*grid.n*grid.o ...
                    + grid.m*(grid.n+~flags(2))*grid.o ...
                    + grid.m*grid.n*(grid.o+~flags(3));
            assert(issparse(D), [context ': operator must remain sparse.']);
            assert(isequal(size(D), [cx*cy*cz, columns]), ...
                   [context ': incorrect operator dimensions.']);

            [x, y, z] = axis_fixtures(grid);
            Dx = div(k, x);
            Dy = div(k, y);
            Dz = div(k, z);
            % Each 1D stencil is repeated once per transverse interior line.
            expectedNnz = nnz(Dx)*grid.n*grid.o ...
                        + grid.m*nnz(Dy)*grid.o ...
                        + grid.m*grid.n*nnz(Dz);
            assert(nnz(D) == expectedNnz, ...
                   [context ': missing or additional stencil entries.']);

            % A deterministic nonseparable field exercises every face block.
            values = 1:columns;
            U = (sin(values/7) + cos(values.^2/23)).';
            expected = apply_axes(U, Dx, Dy, Dz, grid);
            difference = norm(D*U - expected(:), inf);
            % Allow round-off from different summation orders, scaled to the data.
            tolerance = 128*eps*max(1, norm(D, inf)*norm(U, inf));
            assert(difference <= tolerance, ...
                   sprintf('%s: axis application differs by %.3g; tolerance %.3g.', ...
                           context, difference, tolerance));
        end
    end
end

function testLoggerForms()
    grid = grid_fixture(9, 11, 13, [false, true, false]);
    errors = MOLE_errors();
    % Capture printed output; successful construction should be quiet.
    defaultOutput = evalc('D = div3D(4, grid);');
    explicitOutput = evalc('reference = div3D(4, grid, errors);');
    assert(isequal(D, reference), 'The optional logger must not change the operator.');
    assert(isempty(defaultOutput) && isempty(explicitOutput), ...
           'Successful construction must not print diagnostics.');
    assert(errors.getNumErrors() == 0, 'A valid grid must not record errors.');
    assert(~errors.haveErrors(), 'The logger must remain clear after success.');
end

function testPeriodicFlagOrientation()
    % Flags describe axes by position, regardless of vector orientation.
    grid = grid_fixture(9, 11, 13, [false, true, false]);
    reference = div3D(4, grid);
    grid.bc.isPeriodic = grid.bc.isPeriodic(:);
    assert(isequal(div3D(4, grid), reference), ...
           'Row and column periodic flag vectors must produce the same operator.');
end

function testValidatedGrids()
    % Grids from validateGrid mark an axis periodic when both of its dc and
    % nc pairs are zero; any periodic axis gives topology 'periodic'. div3D
    % must accept both topologies and match the metadata fixture.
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
        assert(isequal(div3D(4, grid), div3D(4, grid_fixture(9, 11, 12, f))), ...
               [context ': validated grid changed the operator.']);
    end
end

function testInvalidGrid()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() div3D(4, grid, errors), ...
                      'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testAxisCellCounts()
    % For k = 4, make one axis at a time fall to 8 cells: enough for the
    % gradient, one short of the nine-cell divergence minimum.
    counts = [8, 11, 13; 9, 8, 13; 9, 11, 8];
    for index = 1:size(counts, 1)
        grid = grid_fixture(counts(index, 1), counts(index, 2), ...
                            counts(index, 3), false(1, 3));
        errors = MOLE_errors();
        % The helper requires the exact ID and exactly one new recorded error.
        expect_mole_error(@() div3D(4, grid, errors), ...
                          'MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', errors);
    end
end

function testInvalidDimension()
    % Reject both the wrong dimension and a nonscalar dimension field.
    for dim = {1, 2, [3, 3]}
        grid = grid_fixture(9, 11, 13, false(1, 3));
        grid.dim = dim{1};
        errors = MOLE_errors();
        expect_mole_error(@() div3D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_GRID_DIM', errors);
    end
end

function testInvalidPeriodicCount()
    % Incorrect counts must raise a MOLE error before any axis is indexed.
    for flags = {false(0, 1), false, false(2, 1), false(4, 1)}
        grid = grid_fixture(9, 11, 13, flags{1});
        errors = MOLE_errors();
        expect_mole_error(@() div3D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
    end
end

function testInvalidPeriodicType()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    % Numeric zero/one values have the right count but are not logical flags.
    grid.bc.isPeriodic = [0, 1, 0];
    errors = MOLE_errors();
    expect_mole_error(@() div3D(4, grid, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testMissingGrid()
    % No explicit logger can be passed when the required grid is absent.
    expect_mole_error(@() div3D(4), 'MOLE_ERR_INVALID_ARGS');
end

function expected = apply_axes(U, Dx, Dy, Dz, grid)
    % Build the expected center array without a Kronecker product. Face
    % values along one axis reach only the interior centers of the other
    % two axes, so nonperiodic boundary entries receive no contribution there.
    flags = grid.bc.isPeriodic;
    m = grid.m; n = grid.n; o = grid.o;
    ix = (1:m) + ~flags(1);
    iy = (1:n) + ~flags(2);
    iz = (1:o) + ~flags(3);
    expected = zeros(size(Dx, 1), size(Dy, 1), size(Dz, 1));

    % Split U into its x-, y-, and z-face blocks, in that order.
    nx = size(Dx, 2)*n*o;
    ny = m*size(Dy, 2)*o;
    Ux = reshape(U(1:nx), size(Dx, 2), n, o);
    Uy = reshape(U(nx+1:nx+ny), m, size(Dy, 2), o);
    Uz = reshape(U(nx+ny+1:end), m, n, size(Dz, 2));

    % The first dimension already corresponds to x, so no permutation is needed.
    xValues = reshape(Dx*reshape(Ux, size(Dx, 2), []), size(Dx, 1), n, o);
    expected(:, iy, iz) = xValues;

    % Put y in the rows for the divergence, then restore x/y/z array ordering.
    V = reshape(permute(Uy, [2, 1, 3]), size(Dy, 2), []);
    yValues = permute(reshape(Dy*V, size(Dy, 1), m, o), [2, 1, 3]);
    expected(ix, :, iz) = expected(ix, :, iz) + yValues;

    % Repeat for z without constructing another 3D Kronecker operator.
    V = reshape(permute(Uz, [3, 1, 2]), size(Dz, 2), []);
    zValues = permute(reshape(Dz*V, size(Dz, 1), m, n), [2, 3, 1]);
    expected(ix, iy, :) = expected(ix, iy, :) + zValues;
end

function grid = grid_fixture(m, n, o, flags)
    % Isolate operator construction from coordinate generation and validation.
    grid = struct('dim', 3, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'o', o, 'dx', .125, 'dy', .23, 'dz', .375, ...
                  'bc', struct('isPeriodic', flags));
end

function [x, y, z] = axis_fixtures(grid)
    % Supply the count, spacing, and periodicity consumed by each 1D divergence.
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
