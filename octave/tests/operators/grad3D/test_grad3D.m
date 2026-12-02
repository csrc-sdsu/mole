function [passed, total, testFunctions] = test_grad3D(runTests)
% PURPOSE
% Test three-dimensional gradient assembly, axis ordering, and error handling.
%
% SYNTAX
% test_grad3D()
% [passed, total] = test_grad3D()
% [~, total, testFunctions] = test_grad3D(false)
%
% DESCRIPTION
% Exercises all supported orders and all eight periodicity combinations.
% Compares sparse operator application with separate axis-wise derivatives.
% Checks 3D-specific input errors and propagation to the supplied logger.
% One-dimensional stencil accuracy is covered by the existing 1D suites.
%
% Place this file in octave/tests/operators/gradient3D. Shared helpers are
% loaded from the sibling gradient folder. Passing false exposes case
% handles for discovery without constructing operators or running cases.
% Calling without outputs raises an error after any failed cases are reported.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    testDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(fileparts(testDir), 'gradient'));
    if nargin < 1
        runTests = true;
    elseif ~islogical(runTests) || ~isscalar(runTests)
        error('MOLETests:InvalidInput', 'runTests must be a logical scalar.');
    end

    % Keep the same case list for direct execution and recursive CI discovery.
    testFunctions = {@testAxisAssembly, @testLoggerForms, ...
        @testPeriodicFlagOrientation, @testInvalidGrid, @testAxisCellCounts, ...
        @testUnsupportedTopology, @testInvalidDimension, ...
        @testInvalidPeriodicCount, @testInvalidPeriodicType, @testMissingGrid};
    total = numel(testFunctions);
    passed = 0;
    if ~runTests
        return;
    end

    gradient_test_setup();
    [passed, total] = run_gradient_test_cases(testFunctions);
    % Let command-line callers fail after the shared runner reports every case.
    if nargout == 0 && passed ~= total
        error('MOLETests:Failed', ...
              '%d of %d gradient test cases failed.', total-passed, total);
    end
end

function testAxisAssembly()
    % Unequal counts and spacings make incorrect axis mappings observable.
    for k = [2, 4, 6, 8]
        for mask = 0:7
            flags = logical(bitget(mask, 1:3));
            grid = grid_fixture(2*k, 2*k+1, 2*k+3, flags);
            context = sprintf('k=%d, periodic=%s', k, mat2str(flags));
            G = grad3D(k, grid);

            % Each nonperiodic axis includes both boundary center values.
            cx = grid.m + 2*~flags(1);
            cy = grid.n + 2*~flags(2);
            cz = grid.o + 2*~flags(3);
            rows = (grid.m+~flags(1))*grid.n*grid.o ...
                 + grid.m*(grid.n+~flags(2))*grid.o ...
                 + grid.m*grid.n*(grid.o+~flags(3));
            assert(issparse(G), [context ': operator must remain sparse.']);
            assert(isequal(size(G), [rows, cx*cy*cz]), ...
                   [context ': incorrect operator dimensions.']);

            [x, y, z] = axis_fixtures(grid);
            Gx = grad(k, x);
            Gy = grad(k, y);
            Gz = grad(k, z);
            expectedNnz = nnz(Gx)*grid.n*grid.o ...
                        + grid.m*nnz(Gy)*grid.o ...
                        + grid.m*grid.n*nnz(Gz);
            assert(nnz(G) == expectedNnz, ...
                   [context ': missing or additional stencil entries.']);

            % A deterministic nonseparable field exercises every directional block.
            values = 1:(cx*cy*cz);
            U = reshape(sin(values/7) + cos(values.^2/23), cx, cy, cz);
            expected = apply_axes(U, Gx, Gy, Gz, grid);
            difference = norm(G*U(:)-expected, inf);
            % Allow round-off from different summation orders, scaled to the data.
            tolerance = 128*eps*max(1, norm(G, inf)*norm(U(:), inf));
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
    defaultOutput = evalc('G = grad3D(4, grid);');
    explicitOutput = evalc('reference = grad3D(4, grid, errors);');
    assert(isequal(G, reference), 'The optional logger must not change the operator.');
    assert(isempty(defaultOutput) && isempty(explicitOutput), ...
           'Successful construction must not print diagnostics.');
    assert(errors.getNumErrors() == 0, 'A valid grid must not record errors.');
    assert(~errors.haveErrors(), 'The logger must remain clear after success.');
end

function testPeriodicFlagOrientation()
    % Flags describe axes by position, regardless of vector orientation.
    grid = grid_fixture(9, 11, 13, [false, true, false]);
    reference = grad3D(4, grid);
    grid.bc.isPeriodic = grid.bc.isPeriodic(:);
    assert(isequal(grad3D(4, grid), reference), ...
           'Row and column periodic flag vectors must produce the same operator.');
end

function testInvalidGrid()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    grid.valid = false;
    errors = MOLE_errors();
    expect_gradient_error(@() grad3D(4, grid, errors), ...
                          errors, 'MOLE_ERR_OP_GRID_HAS_ERRORS');
end

function testAxisCellCounts()
    % For k=4, make one axis at a time fall below the eight-cell minimum.
    counts = [7, 11, 13; 9, 7, 13; 9, 11, 7];
    for index = 1:size(counts, 1)
        grid = grid_fixture(counts(index, 1), counts(index, 2), ...
                            counts(index, 3), false(1, 3));
        errors = MOLE_errors();
        % The helper requires the exact ID and exactly one new recorded error.
        expect_gradient_error(@() grad3D(4, grid, errors), ...
                              errors, 'MOLE_ERR_OP_INSUFFICIENT_CELLS');
    end
end

function testUnsupportedTopology()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    grid.topology = 'curvilinear';
    errors = MOLE_errors();
    expect_gradient_error(@() grad3D(4, grid, errors), ...
                          errors, 'MOLE_ERR_OP_UNSUPPORTED_TOPOLOGY');
end

function testInvalidDimension()
    % Reject both the wrong dimension and a nonscalar dimension field.
    for dim = {1, 2, [3, 3]}
        grid = grid_fixture(9, 11, 13, false(1, 3));
        grid.dim = dim{1};
        errors = MOLE_errors();
        expect_gradient_error(@() grad3D(4, grid, errors), ...
                              errors, 'MOLE_ERR_INVALID_GRID_DIM');
    end
end

function testInvalidPeriodicCount()
    % Incorrect counts must raise a MOLE error before any axis is indexed.
    for flags = {false(0, 1), false, false(2, 1), false(4, 1)}
        grid = grid_fixture(9, 11, 13, flags{1});
        errors = MOLE_errors();
        expect_gradient_error(@() grad3D(4, grid, errors), ...
                              errors, 'MOLE_ERR_INVALID_ISPERIODIC_DIM');
    end
end

function testInvalidPeriodicType()
    grid = grid_fixture(9, 11, 13, false(1, 3));
    % Numeric zero/one values have the right count but are not logical flags.
    grid.bc.isPeriodic = [0, 1, 0];
    errors = MOLE_errors();
    expect_gradient_error(@() grad3D(4, grid, errors), ...
                          errors, 'MOLE_ERR_ISPERIODIC_TYPE');
end

function testMissingGrid()
    % No explicit logger can be passed when the required grid is absent.
    caught = false;
    try
        grad3D(4);
    catch err
        caught = true;
        assert(strcmp(err.identifier, 'MOLE:MOLE_ERR_INVALID_GRID_ARGS'), ...
               sprintf('Expected a missing-grid MOLE error; received "%s": %s', ...
                       err.identifier, err.message));
    end
    assert(caught, 'Expected a missing-grid error to be raised.');
end

function expected = apply_axes(U, Gx, Gy, Gz, grid)
    % Select interior centers only along directions transverse to a derivative.
    flags = grid.bc.isPeriodic;
    ix = (1:grid.m) + ~flags(1);
    iy = (1:grid.n) + ~flags(2);
    iz = (1:grid.o) + ~flags(3);

    % The first dimension already corresponds to x, so no permutation is needed.
    xValues = Gx*reshape(U(:, iy, iz), size(Gx, 2), []);

    % Put y in the rows for differentiation, then restore x/y/z array ordering.
    V = permute(U(ix, :, iz), [2, 1, 3]);
    yValues = Gy*reshape(V, size(Gy, 2), []);
    yValues = permute(reshape(yValues, size(Gy, 1), grid.m, grid.o), [2, 1, 3]);

    % Repeat for z without constructing another 3D Kronecker operator.
    V = permute(U(ix, iy, :), [3, 1, 2]);
    zValues = Gz*reshape(V, size(Gz, 2), []);
    zValues = permute(reshape(zValues, size(Gz, 1), grid.m, grid.n), [2, 3, 1]);
    expected = [xValues(:); yValues(:); zValues(:)];
end

function grid = grid_fixture(m, n, o, flags)
    % Isolate operator construction from coordinate generation and validation.
    grid = struct('dim', 3, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'o', o, 'dx', .125, 'dy', .23, 'dz', .375, ...
                  'bc', struct('isPeriodic', flags));
end

function [x, y, z] = axis_fixtures(grid)
    % Supply the count, spacing, and periodicity consumed by each 1D gradient.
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
