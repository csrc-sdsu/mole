function [passed, total, testFunctions] = test_div2D(runTests)
% PURPOSE
% Test two-dimensional divergence assembly, axis ordering, and error handling.
%
% SYNTAX
% test_div2D()
% [passed, total] = test_div2D()
% [~, total, testFunctions] = test_div2D(false)
%
% DESCRIPTION
% Exercises all supported orders and all four x/y periodicity combinations.
% Compares sparse operator application with separate axis-wise divergences
% built from the 1D operator, including the zero rows that a nonperiodic
% axis keeps for its boundary values. Checks validated grids, 2D-specific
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
        @testValidatedGrids, @testInvalidGrid, @testAxisCellCounts, ...
        @testInvalidDimension, @testInvalidPeriodicCount, ...
        @testInvalidPeriodicType, @testMissingGrid};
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
        for px = [false, true]
            for py = [false, true]
                grid = grid_fixture(2*k+1, 2*k+4, px, py);
                context = sprintf('k=%d, periodic=[%d %d]', k, px, py);
                D = div2D(k, grid);

                % Each nonperiodic axis adds two boundary values to the
                % centers and one face to the m (or n) interior ones.
                cx = grid.m + 2*~px;
                cy = grid.n + 2*~py;
                fx = grid.m + ~px;
                fy = grid.n + ~py;
                assert(issparse(D), [context ': operator must remain sparse.']);
                assert(isequal(size(D), [cx*cy, fx*grid.n + grid.m*fy]), ...
                       [context ': incorrect operator dimensions.']);

                [x, y] = axis_fixtures(grid);
                Dx = div(k, x);
                Dy = div(k, y);
                % Each 1D stencil is repeated once per transverse interior line.
                expectedNnz = nnz(Dx)*grid.n + grid.m*nnz(Dy);
                assert(nnz(D) == expectedNnz, ...
                       [context ': missing or additional stencil entries.']);

                % A deterministic nonseparable field exercises both face blocks.
                values = 1:size(D, 2);
                U = (sin(values/7) + cos(values.^2/23)).';
                Ux = reshape(U(1:fx*grid.n), fx, grid.n);
                Uy = reshape(U(fx*grid.n+1:end), grid.m, fy);
                expected = apply_axes(Ux, Uy, Dx, Dy, grid);
                difference = norm(D*U - expected(:), inf);
                % Allow round-off from different summation orders, scaled to the data.
                tolerance = 128*eps*max(1, norm(D, inf)*norm(U, inf));
                assert(difference <= tolerance, ...
                       sprintf('%s: axis application differs by %.3g; tolerance %.3g.', ...
                               context, difference, tolerance));
            end
        end
    end
end

function testLoggerForms()
    % Check matching operators, quiet output, and zero recorded errors.
    grid = grid_fixture(9, 11, false, true);
    errors = MOLE_errors();
    % Capture printed output; successful construction should be quiet.
    defaultOutput = evalc('D = div2D(4, grid);');
    explicitOutput = evalc('reference = div2D(4, grid, errors);');
    assert(isequal(D, reference), 'The optional logger must not change the operator.');
    assert(isempty(defaultOutput) && isempty(explicitOutput), ...
           'Successful construction must not print diagnostics.');
    assert(errors.getNumErrors() == 0, 'A valid grid must not record errors.');
    assert(~errors.haveErrors(), 'The logger must remain clear after success.');
end

function testValidatedGrids()
    % Grids from validateGrid mark an axis periodic when both of its dc and
    % nc pairs are zero, and then report topology 'periodic'. div2D must
    % accept them and match the metadata fixture with the same flags.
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
            assert(isequal(div2D(4, grid), div2D(4, grid_fixture(9, 11, px, py))), ...
                   [context ': validated grid changed the operator.']);
        end
    end
end

function testInvalidGrid()
    % Reject a grid whose validation flag is false.
    grid = grid_fixture(9, 11, false, false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() div2D(4, grid, errors), 'MOLE_ERR_OP_GRID_HAS_ERRORS', errors);
end

function testAxisCellCounts()
    % For k = 4, each axis needs 9 cells; 8 would still satisfy the gradient.
    % Fail each axis in turn to confirm both reach the 1D check and logger.
    counts = [8, 11; 9, 8];
    for index = 1:size(counts, 1)
        grid = grid_fixture(counts(index, 1), counts(index, 2), false, false);
        errors = MOLE_errors();
        expect_mole_error(@() div2D(4, grid, errors), ...
                          'MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', errors);
    end
end

function testInvalidDimension()
    % Reject both the wrong dimension and a nonscalar dimension field.
    for dim = {1, 3, [2, 2]}
        grid = grid_fixture(9, 11, false, false);
        grid.dim = dim{1};
        errors = MOLE_errors();
        expect_mole_error(@() div2D(4, grid, errors), 'MOLE_ERR_INVALID_GRID_DIM', errors);
    end
end

function testInvalidPeriodicCount()
    % Two axes require two flags; test both one flag and three flags.
    for flags = {false, false(3, 1)}
        grid = grid_fixture(9, 11, false, false);
        grid.bc.isPeriodic = flags{1};
        errors = MOLE_errors();
        expect_mole_error(@() div2D(4, grid, errors), ...
                          'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
    end
end

function testInvalidPeriodicType()
    grid = grid_fixture(9, 11, false, false);
    % Numeric zero/one values have the right count but are not logical flags.
    grid.bc.isPeriodic = [0; 1];
    errors = MOLE_errors();
    expect_mole_error(@() div2D(4, grid, errors), 'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testMissingGrid()
    % No explicit logger can be passed when the required grid is absent.
    expect_mole_error(@() div2D(4), 'MOLE_ERR_INVALID_ARGS');
end

function expected = apply_axes(Ux, Uy, Dx, Dy, grid)
    % Build the expected center array without a Kronecker product. Face
    % values along one axis reach only the interior centers of the other
    % axis, so nonperiodic boundary entries receive no contribution there.
    flags = grid.bc.isPeriodic;
    ix = (1:grid.m) + ~flags(1);
    iy = (1:grid.n) + ~flags(2);
    expected = zeros(size(Dx, 1), size(Dy, 1));

    % The first dimension already corresponds to x, so Dx acts on columns.
    expected(:, iy) = Dx*Ux;

    % Dy acts along the second dimension, so it multiplies each row of Uy.
    expected(ix, :) = expected(ix, :) + Uy*Dy.';
end

function grid = grid_fixture(m, n, px, py)
    % Isolate operator construction from coordinate generation and validation.
    grid = struct('dim', 2, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'dx', .125, 'dy', .23, ...
                  'bc', struct('isPeriodic', [px; py]));
end

function [x, y] = axis_fixtures(grid)
    % Supply the count, spacing, and periodicity consumed by each 1D divergence.
    x = struct('dim', 1, 'topology', grid.topology, 'valid', grid.valid, ...
               'm', grid.m, 'dx', grid.dx, ...
               'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    y = x;
    y.m = grid.n;
    y.dx = grid.dy;
    y.bc.isPeriodic = grid.bc.isPeriodic(2);
end
