function [passed, total, testFunctions] = test_gridPeriodicFlags(runTests)
% PURPOSE
% Test how validateGrid handles the periodic flags of a grid and the
% boundary coefficients that are no longer grid fields.
%
% SYNTAX
% test_gridPeriodicFlags()
% [passed, total] = test_gridPeriodicFlags()
% [~, total, testFunctions] = test_gridPeriodicFlags(false)
%
% DESCRIPTION
% grid.bc.isPeriodic holds one logical flag per axis and is an input:
% validateGrid keeps what it is given, defaults to false on every axis, and
% never derives the flags from any coefficient. Checks that a supplied
% value survives validation in 1D, 2D, and 3D, that the default is false,
% that numeric 0 and 1 and a wrong number of flags are rejected, that a
% top-level isPeriodic is folded into grid.bc.isPeriodic and gives the same
% grid as the nested form, that a partial grid gets the same treatment, that
% a periodic grid keeps its uniform topology, and that grid.dc, grid.nc,
% grid.bc.dc, and grid.bc.nc are rejected with a message naming makeBC.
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
        @testFlagsKept, ...
        @testDefaultNonperiodic, ...
        @testNumericFlagsRejected, ...
        @testFlagCountRejected, ...
        @testFlatShorthand, ...
        @testPartialGridFlags, ...
        @testShorthandConflict, ...
        @testTopologyStaysUniform, ...
        @testCurvilinearKeepsFlags, ...
        @testCoefficientsRejected};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testFlagsKept()
    % A supplied flag is kept as given, on each axis of each dimension. An
    % all-false set is the case the old derivation got wrong: it used to be
    % read off the coefficients, so a grid with no condition on any side
    % became periodic.
    cases = {struct('m', 9, 'dx', .5), true; ...
             struct('m', 9, 'dx', .5), false; ...
             struct('m', 9, 'n', 11, 'dx', .5, 'dy', .25), [true; false]; ...
             struct('m', 9, 'n', 11, 'dx', .5, 'dy', .25), [false; false]; ...
             struct('m', 9, 'n', 11, 'o', 7, 'dx', .5, 'dy', .25, 'dz', .125), ...
                 [false; true; false]};
    for i = 1:size(cases, 1)
        params = cases{i, 1};
        flags = cases{i, 2};
        params.bc = struct('isPeriodic', flags);
        grid = validateGrid(params);
        assert(grid.valid, sprintf('Case %d: the grid must validate.', i));
        assert(isequal(grid.bc.isPeriodic, flags(:)), ...
               sprintf('Case %d: the periodic flags were not kept as supplied.', i));
        assert(islogical(grid.bc.isPeriodic), ...
               sprintf('Case %d: the periodic flags must stay logical.', i));
    end
end

function testDefaultNonperiodic()
    % A grid built without flags is nonperiodic on every axis, with one
    % flag per axis so the operators can index them.
    params = {struct('topology', 'uniform', 'm', 9, 'dx', .5), ...
              struct('topology', 'uniform', 'm', 9, 'n', 11, 'dx', .5, 'dy', .25), ...
              struct('topology', 'uniform', 'm', 9, 'n', 11, 'o', 7, ...
                     'dx', .5, 'dy', .25, 'dz', .125)};
    for dim = 1:3
        grid = validateGrid(params{dim});
        assert(isequal(grid.bc.isPeriodic, false(dim, 1)), ...
               sprintf('A %dD grid without flags must be nonperiodic on every axis.', dim));
    end
end

function testNumericFlagsRejected()
    % Numeric 0 and 1 are rejected even when there are as many as the grid
    % has axes, which is the check grad2D, div2D, and lap2D already make.
    params = struct('m', 9, 'n', 11, 'dx', .5, 'dy', .25, ...
                    'bc', struct('isPeriodic', [1; 0]));
    errors = MOLE_errors();
    expect_mole_error(@() validateGrid(params, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testFlagCountRejected()
    % There must be one flag per axis: reject one flag for a 2D grid and
    % three for it.
    for flags = {true, [true; false; true]}
        params = struct('m', 9, 'n', 11, 'dx', .5, 'dy', .25, ...
                        'bc', struct('isPeriodic', flags{1}));
        errors = MOLE_errors();
        expect_mole_error(@() validateGrid(params, errors), ...
                          'MOLE_ERR_INVALID_ISPERIODIC_DIM', errors);
    end
end

function testFlatShorthand()
    % A top-level isPeriodic is folded into grid.bc.isPeriodic and removed,
    % so the shorthand and the nested form give the same grid.
    flat = struct('topology', 'uniform', 'm', 9, 'n', 11, 'dx', .5, 'dy', .25, ...
                  'isPeriodic', [true; false]);
    nested = struct('topology', 'uniform', 'm', 9, 'n', 11, 'dx', .5, 'dy', .25, ...
                    'bc', struct('isPeriodic', [true; false]));
    flatGrid = validateGrid(flat);
    nestedGrid = validateGrid(nested);
    assert(isequal(flatGrid.bc.isPeriodic, [true; false]), ...
           'The shorthand must set grid.bc.isPeriodic.');
    assert(~isfield(flatGrid, 'isPeriodic'), ...
           'The shorthand must not be left as a second top-level field.');
    assert(isequal(flatGrid, nestedGrid), ...
           'The shorthand and the nested form must give the same grid.');
end

function testPartialGridFlags()
    % A partial grid gets its flags normalized too. makeGrid validates with
    % allowPartial, so a grid given without its spacings skips coordinate
    % generation; the flags must still be folded, defaulted, and checked,
    % because the operators read them whatever else the grid is missing.
    partial = struct('dim', 2, 'm', 8, 'n', 8);

    flat = partial;
    flat.isPeriodic = [true; false];
    grid = validateGrid(flat, true);
    assert(isequal(grid.bc.isPeriodic, [true; false]), ...
           'A partial grid must fold the isPeriodic shorthand.');
    assert(~isfield(grid, 'isPeriodic'), ...
           'A partial grid must consume the shorthand, not keep both fields.');

    grid = validateGrid(partial, true);
    assert(isequal(grid.bc.isPeriodic, [false; false]), ...
           'A partial grid without flags must default to nonperiodic.');

    % Numeric flags must be caught here rather than later by grad2D or lap2D,
    % which would report them against a grid that already validated.
    bad = partial;
    bad.bc = struct('isPeriodic', [1; 0]);
    errors = MOLE_errors();
    expect_mole_error(@() validateGrid(bad, true, errors), ...
                      'MOLE_ERR_ISPERIODIC_TYPE', errors);
end

function testShorthandConflict()
    % Both spellings may be given only if they agree; otherwise there is no
    % way to tell which was meant.
    params = struct('topology', 'uniform', 'm', 9, 'dx', .5, ...
                    'isPeriodic', true, 'bc', struct('isPeriodic', false));
    errors = MOLE_errors();
    expect_mole_error(@() validateGrid(params, errors), ...
                      'MOLE_ERR_INVALID_GRID_ARGS', errors);

    % Agreeing values are accepted and leave one field.
    agreed = struct('topology', 'uniform', 'm', 9, 'dx', .5, ...
                    'isPeriodic', true, 'bc', struct('isPeriodic', true));
    grid = validateGrid(agreed);
    assert(grid.valid && isequal(grid.bc.isPeriodic, true), ...
           'Agreeing spellings must validate and keep the flag.');
    assert(~isfield(grid, 'isPeriodic'), ...
           'The shorthand must not be left as a second top-level field.');
end

function testTopologyStaysUniform()
    % Periodicity is not a topology: a periodic grid keeps the uniform
    % geometry it was given, and 'periodic' is no longer a topology value.
    params = struct('topology', 'uniform', 'm', 9, 'n', 11, 'dx', .5, 'dy', .25, ...
                    'bc', struct('isPeriodic', [true; true]));
    grid = validateGrid(params);
    assert(isequal(grid.topology, 'uniform'), ...
           'A periodic grid must keep its uniform topology.');

    params.topology = 'periodic';
    errors = MOLE_errors();
    expect_mole_error(@() validateGrid(params, errors), ...
                      'MOLE_ERR_INVALID_GRID_TOPOLOGY', errors);
end

function testCurvilinearKeepsFlags()
    % A curvilinear grid derives its coordinates differently but carries the
    % same flags, which its operators read.
    m = 4;
    n = 5;
    [X, Y] = ndgrid((0:m)/m, (0:n)/n);
    params = struct('topology', 'curvilinear', 'm', m, 'n', n, ...
                    'nodes', struct('X', X, 'Y', Y), ...
                    'bc', struct('isPeriodic', [true; false]));
    grid = validateGrid(params);
    assert(grid.valid, 'The curvilinear grid must validate.');
    assert(isequal(grid.bc.isPeriodic, [true; false]), ...
           'A curvilinear grid must keep its periodic flags.');
end

function testCoefficientsRejected()
    % The boundary coefficients moved to makeBC, so a grid still carrying
    % them is rejected rather than silently stripped: dropping them would
    % change the periodicity the old derivation gave that grid. Both the
    % top-level and the nested spelling of each name are rejected, and the
    % message says where they went.
    base = struct('topology', 'uniform', 'm', 9, 'dx', .5);
    cases = {'dc', false; 'nc', false; 'dc', true; 'nc', true};
    for i = 1:size(cases, 1)
        name = cases{i, 1};
        params = base;
        if cases{i, 2}
            params.bc = struct(name, zeros(2, 1));
        else
            params.(name) = zeros(2, 1);
        end
        errors = MOLE_errors();
        caught = expect_mole_error(@() validateGrid(params, errors), ...
                                   'MOLE_ERR_INVALID_GRID_ARGS', errors);
        assert(~isempty(strfind(caught.message, 'makeBC')), ...
               sprintf('The error for grid.%s must name makeBC.', name));
    end
end
