function grid = validateGrid(grid, allowPartial, errorObj)
% PURPOSE
% Canonical implementation for validateGrid — normalizes and enriches a
% grid struct with coordinate arrays for nodes, faces, and centers.
%
% DESCRIPTION
% Accepts a partial or complete grid struct, infers dim and type from
% present fields, normalizes grid.bc.isPeriodic, and populates
% grid.nodes, grid.faces, and grid.centers with meshgrid-style arrays.
% For curvilinear grids, grid.nodes.X/Y must be supplied by the caller;
% faces and centers are derived by interpolation.
%
% grid.bc.isPeriodic holds one logical flag per axis, false by default, and
% is an input: it is kept as supplied and never derived. A top-level
% grid.isPeriodic is accepted as a shorthand, folded into
% grid.bc.isPeriodic and removed, so both spellings give the same grid;
% supplying both is an error unless they agree. Boundary coefficients are
% not grid fields; they belong to the boundary condition object, built with
% makeBC(alpha, beta, grid), so grid.dc, grid.nc, grid.bc.dc, and
% grid.bc.nc are rejected.
% Problems are reported through errorObj as MOLE errors: a coordinate array
% that disagrees with m/n/o gives a size-mismatch error, and a curvilinear
% grid without node coordinates gives MOLE_ERR_INVALID_CURVILINEAR_GRID.
%
% Parameters:
%   grid         : Input struct (partial or complete)
%   allowPartial : (optional) logical, default false — skip missing-field
%                  errors during incremental construction
%   errorObj     : Error object to log mole errors
% SYNTAX
% grid = validateGrid(grid)
% grid = validateGrid(grid, allowPartial)
% grid = validateGrid(grid, errorObj)
% grid = validateGrid(grid, allowPartial, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------

    if nargin < 2
        allowPartial = false;
    end
    if nargin < 3
        errorObj = MOLE_errors();
    end

    % Check arguments and their type
    % This is checking for case 3 of the validate grid syntax
    if isa(allowPartial, 'MOLE_errors') && nargin == 2
        errorObj = allowPartial;
        allowPartial = false;
    end
    if ~islogical(allowPartial)
        params = sprintf(['allowPartial must be a boolean; received ' ...
                          'class allowPartial: %s, '] ...
            , class(allowPartial));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'validateGrid', ...
                           true, params);
    end
    if ~isa(errorObj, 'MOLE_errors')
        errorObj = MOLE_errors();
        params = sprintf(['ErrorObj must be a struct; received class, ' ...
                ' errorObj: %s.'], class(errorObj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'validateGrid', ...
                           true, params);
    end

    if ~isstruct(grid) || ~isscalar(grid)
        params = sprintf(['grid must be a scalar or a struct; received ' ...
            'class %s' ...
                ' with size %s.'], class(grid), mat2str(size(grid)));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'validateGrid', ...
                           true, params);
    end

    if ~isfield(grid, 'bc') || ~isstruct(grid.bc)
        grid.bc = struct();
    end

    % Boundary coefficients no longer live on the grid. Report them before
    % anything else, so a caller carrying the old fields reads that first
    % rather than a later error about the grid they describe.
    localRejectCoefficients(grid, errorObj);

    if ~isfield(grid, 'dim')
        grid.dim = localInferDim(grid);
    elseif isequal(grid.dim, 1) || isequal(grid.dim, 2) ...
                   || isequal(grid.dim, 3)
        % Only a legal dim value can meaningfully "conflict" with the fields
        % present; anything else falls through to the switch below, which
        % reports MOLE_ERR_INVALID_GRID_DIM.
        inferredDim = localInferDim(grid);
        if inferredDim > grid.dim
            %Inferred dimension logged error
            params = sprintf(['grid.dim is %d, but supplied fields imply ' ...
                              'at least %d dimensions.'], grid.dim, ...
                              inferredDim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'validateGrid', true, params);
        end
    end

    if ~isfield(grid, 'topology')
        if localHasCurvilinearEvidence(grid)
            grid.topology = 'curvilinear';
        else
            grid.topology = 'uniform';
        end
    elseif ~ischar(grid.topology) || ...
                ~any(strcmpi(grid.topology, {'uniform', 'curvilinear'}))
        % Periodicity is not a topology: it is carried by grid.bc.isPeriodic,
        % one flag per axis, so a periodic grid still has a uniform or
        % curvilinear geometry.
        params = 'grid.topology must be uniform or curvilinear.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_TOPOLOGY', ...
                           'validateGrid', true, params);
    end

    % The periodic flags are normalized here, not in the per-dimension
    % normalizers below: those run only on a grid complete enough to generate
    % coordinates, and a partial grid needs its flags checked and folded all
    % the same. A curvilinear grid carries the same flags as a uniform one.
    switch grid.dim
    case 1
        grid = localNormalizeIsPeriodic(grid, 1, errorObj);
        localRequire(grid, {'m'}, allowPartial, ...
                     'MOLE_ERR_INVALID_GRID_SIZE', errorObj);
        localValidateCellCounts(grid, {'m'}, errorObj);
        if strcmpi(grid.topology, 'curvilinear')
            params = 'Curvilinear grids cannot be one dimensional.';
            errorObj.log_error('MOLE_ERR_INVALID_1D_CURVILINEAR', ...
                               'validateGrid', true, params);
        end
        grid = localNormalizeIfUniform1D(grid, allowPartial, errorObj);
    case 2
        grid = localNormalizeIsPeriodic(grid, 2, errorObj);
        localRequire(grid, {'m', 'n'}, allowPartial, ...
                     'MOLE_ERR_INVALID_GRID_SIZE', errorObj);
        localValidateCellCounts(grid, {'m', 'n'}, errorObj);
        grid = localNormalizeIfUniform2D(grid, allowPartial, errorObj);
    case 3
        grid = localNormalizeIsPeriodic(grid, 3, errorObj);
        localRequire(grid, {'m', 'n', 'o'}, allowPartial, ...
                     'MOLE_ERR_INVALID_GRID_SIZE', errorObj);
        localValidateCellCounts(grid, {'m', 'n', 'o'}, errorObj);
        grid = localNormalizeIfUniform3D(grid, allowPartial, errorObj);
    otherwise
        params = sprintf(['grid.dim must be 1, 2, or 3; received class ' ...
                          '%s with size %s.'], class(grid.dim), ...
                          mat2str(size(grid.dim)));
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'validateGrid', ...
                           true, params);
    end
    %check if there any errors and set grid valid attributs
    if errorObj.haveErrors()
        grid.valid = false;
    else
        grid.valid = true;
    end
end

function localRequire(grid, names, allowPartial, errName, errorObj)
    for i = 1:numel(names)
        if ~isfield(grid, names{i}) && ~allowPartial
            params = sprintf(['Missing required field grid.%s during ' ...
                              'full validation.'], names{i});
            errorObj.log_error(errName, 'localRequire', true, params);
        end
    end
end

function dim = localInferDim(grid)
    if isfield(grid, 'o') || isfield(grid, 'dz') || isfield(grid, 'Z')
        dim = 3;
    elseif isfield(grid, 'n') || isfield(grid, 'dy') || isfield(grid, 'Y')
        dim = 2;
    else
        dim = 1;
    end
end

function tf = localHasNodeField(grid, fieldName)
    tf = isfield(grid, 'nodes') && isstruct(grid.nodes) ...
                 && isscalar(grid.nodes) && isfield(grid.nodes, fieldName);
end

function tf = localHasCurvilinearEvidence(grid)
% True when the grid's own fields imply curvilinear topology: legacy
% top-level X/Y/Z, or raw (caller-supplied) grid.nodes.X/Y/Z. Once
% grid.faces/grid.centers have been derived by validateGrid itself, the
% presence of grid.nodes.X/Y/Z is that generated output, not caller intent,
% so it no longer counts as curvilinear evidence.
    hasLegacyFields = isfield(grid, 'X') || isfield(grid, 'Y') ...
                              || isfield(grid, 'Z');
    hasRawNodes = localHasNodeField(grid, 'X') || localHasNodeField(grid, ...
                                    'Y') || localHasNodeField(grid, 'Z');
    hasGeneratedGeometry = isfield(grid, 'faces') || isfield(grid, 'centers');
    tf = hasLegacyFields || (hasRawNodes && ~hasGeneratedGeometry);
end

function localValidateCellCounts(grid, names, errorObj)
% Cell counts (m, n, o) must be positive, finite, integer-valued scalars.
    for i = 1:numel(names)
        name = names{i};
        if ~isfield(grid, name)
            continue;
        end
        value = grid.(name);
        if ~isnumeric(value) || ~isscalar(value) || ~isreal(value)
            params = sprintf('grid.%s must be a real numeric scalar.', name);
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', ...
                               'localValidateCellCounts', true, params);
        elseif ~isfinite(value)
            params = sprintf('grid.%s must be finite.', name);
            errorObj.log_error('MOLE_ERR_INVALID_CELL_COUNT', ...
                               'localValidateCellCounts', true, params);
        elseif value <= 0 || value ~= round(value)
            params = sprintf('grid.%s must be a positive integer.', name);
            errorObj.log_error('MOLE_ERR_INVALID_CELL_COUNT', ...
                               'localValidateCellCounts', true, params);
        end
    end
end

function localValidateSpacing(grid, names, errorObj)
% Step sizes (dx, dy, dz) must be positive, finite, real numeric scalars.
    for i = 1:numel(names)
        name = names{i};
        value = grid.(name);
        if ~isnumeric(value) || ~isscalar(value) || ~isreal(value)
            params = sprintf('grid.%s must be a real numeric scalar.', name);
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', ...
                               'localValidateSpacing', true, params);
        elseif ~isfinite(value)
            params = sprintf('grid.%s must be finite.', name);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                               'localValidateSpacing', true, params);
        elseif value <= 0
            params = sprintf('grid.%s must be positive.', name);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                               'localValidateSpacing', true, params);
        end
    end
end


function grid = localNormalizeIfUniform1D(grid, allowPartial, errorObj)
     % Infer dx = 1/m when dx was not provided
    hasUniform = isfield(grid, 'm') && isfield(grid, 'dx');
    if hasUniform
        grid = localNormalizeGrid1D(grid, errorObj);
    elseif ~allowPartial && strcmpi(grid.topology, 'uniform')
        params = 'Uniform 1-D grid requires grid.dx.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                           'localNormalizeIfUniform1D', true, params);
    end
end

function grid = localNormalizeIfUniform2D(grid, allowPartial, errorObj)
    % Curvilinear grids have their own normalisation path
    if strcmp(grid.topology, 'curvilinear')
        hasCounts = isfield(grid, 'm') && isfield(grid, 'n');
        hasNodes = isfield(grid, 'nodes') && isstruct(grid.nodes) && ...
            isscalar(grid.nodes) && isfield(grid.nodes, 'X') ...
                && isfield(grid.nodes, 'Y');
        if hasCounts && (hasNodes || ~allowPartial)
            grid = localNormalizeCurvilinear2D(grid, errorObj);
        end
        return;
    end

    hasUniform = isfield(grid, 'm') && isfield(grid, 'n') && ...
                 isfield(grid, 'dx') && isfield(grid, 'dy');
    if hasUniform
        grid = localNormalizeGrid2D(grid, errorObj);
    elseif ~allowPartial && strcmpi(grid.topology, 'uniform')
        params = 'Uniform 2-D grid requires grid.dx and grid.dy.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
            'localNormalizeIfUniform2D', true, params);
    end
end

function grid = localNormalizeIfUniform3D(grid, allowPartial, errorObj)
    % Curvilinear grids have their own normalisation path
    if strcmp(grid.topology, 'curvilinear')
        hasCounts = isfield(grid, 'm') && isfield(grid, 'n') ...
                            && isfield(grid, 'o');
        hasNodes = isfield(grid, 'nodes') && isstruct(grid.nodes) && ...
                    isscalar(grid.nodes) && isfield(grid.nodes, 'X') && ...
                    isfield(grid.nodes, 'Y') && isfield(grid.nodes, 'Z');
        if hasCounts && (hasNodes || ~allowPartial)
            grid = localNormalizeCurvilinear3D(grid, errorObj);
        end
        return;
    end

    hasUniform = isfield(grid, 'm') && isfield(grid, 'n') && isfield(grid, ...
                         'o') && ...
                 isfield(grid, 'dx') && isfield(grid, 'dy') ...
                         && isfield(grid, 'dz');
    if hasUniform
        grid = localNormalizeGrid3D(grid, errorObj);
    elseif ~allowPartial && strcmpi(grid.topology, 'uniform')
        params = 'Uniform 3-D grid requires grid.dx, grid.dy, and grid.dz.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                           'localNormalizeIfUniform3D', true, params);
    end
end

function grid = localNormalizeGrid1D(grid, errorObj)
    if isfield(grid, 'dim')
        if grid.dim ~= 1
            params = sprintf(['grid.dim must be 1 for 1-D normalization; ' ...
                              'received %d.'], grid.dim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'localNormalizeGrid1D', true, params);
        end
    else
        grid.dim = 1;
    end

    if ~isfield(grid, 'm')
        params = 'Missing required field grid.m.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SIZE', ...
                           'localNormalizeGrid1D', true, params);
    end
    if ~isfield(grid, 'dx')
        params = 'Missing required field grid.dx.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                           'localNormalizeGrid1D', true, params);
    end

    localValidateSpacing(grid, {'dx'}, errorObj);

    grid.m = double(grid.m);
    grid.dx = double(grid.dx);

    if localHasNodeField(grid, 'X')
        values = grid.nodes.X;

        if ~isequal(size(values), [grid.m + 1, 1])
            params = sprintf(['grid.nodes.X must be (%d x 1); received ' ...
                              'size %s.'], ...
                             grid.m + 1, mat2str(size(values)));
            errorObj.log_error('MOLE_ERR_GRID_NODAL_SZ_MISMATCH', ...
                               'localNormalizeGrid1D', true, params);
        end

        if ~isnumeric(values) || ~isreal(values) || ~all(isfinite(values(:)))
            params = 'grid.nodes.X must contain real, finite numeric data.';
            errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                               'localNormalizeGrid1D', true, params);
        end

        reference = (0:grid.m)' * grid.dx;
        scale = max(abs(reference(:)));
        if isa(values, 'single')
            tolerance = 16 * double(eps(single(scale)));
        else
            tolerance = 16 * eps(scale);
        end

        difference = double(values) - reference;
        if ~isfinite(tolerance) || any(abs(difference(:)) > tolerance)
            params = ['grid.nodes.X does not match the uniform grid cell ' ...
                      'count and spacing.'];
            errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                               'localNormalizeGrid1D', true, params);
        end
    end

    grid.topology = 'uniform';

    grid = localGenerateCoordinates1D(grid);
end

function grid = localNormalizeGrid2D(grid, errorObj)
    if isfield(grid, 'dim')
        if grid.dim ~= 2
            params = sprintf(['grid.dim must be 2 for 2-D normalization; ' ...
                              'received %d.'], grid.dim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'localNormalizeGrid2D', true, params);
        end
    else
        grid.dim = 2;
    end

    if ~isfield(grid, 'm')
        params = 'Missing required field grid.m.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SIZE', ...
                           'localNormalizeGrid2D', true, params);
    end
    if ~isfield(grid, 'n')
        params = 'Missing required field grid.n.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SIZE', ...
                           'localNormalizeGrid2D', true, params);
    end
    if ~isfield(grid, 'dx')
        params = 'Missing required field grid.dx.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                           'localNormalizeGrid2D', true, params);
    end
    if ~isfield(grid, 'dy')
        params = 'Missing required field grid.dy.';
        errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                           'localNormalizeGrid2D', true, params);
    end

    localValidateSpacing(grid, {'dx', 'dy'}, errorObj);

    grid.m = double(grid.m);
    grid.n = double(grid.n);
    grid.dx = double(grid.dx);
    grid.dy = double(grid.dy);

    if localHasNodeField(grid, 'X') || localHasNodeField(grid, 'Y')
        expectedSize = [grid.m + 1, grid.n + 1];
        nodeNames = {'X', 'Y'};
        references = {(0:grid.m)' * grid.dx, (0:grid.n) * grid.dy};
        for i = 1:numel(nodeNames)
            name = nodeNames{i};
            if ~localHasNodeField(grid, name)
                continue;
            end
            values = grid.nodes.(name);
            if ~isequal(size(values), expectedSize)
                params = sprintf(['grid.nodes.%s must be (%d x %d); ' ...
                                  'received size %s.'], ...
                                 name, expectedSize(1), expectedSize(2), ...
                                     mat2str(size(values)));
                errorObj.log_error('MOLE_ERR_GRID_NODAL_SZ_MISMATCH', ...
                                   'localNormalizeGrid2D', true, params);
            end
            if ~isnumeric(values) || ~isreal(values) ...
                || ~all(isfinite(values(:)))
                params = sprintf(['grid.nodes.%s must contain real, ' ...
                                  'finite numeric data.'], name);
                errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                                   'localNormalizeGrid2D', true, params);
            end
            reference = references{i};
            scale = max(abs(reference(:)));
            if isa(values, 'single')
                tolerance = 16 * double(eps(single(scale)));
            else
                tolerance = 16 * eps(scale);
            end
            difference = bsxfun(@minus, double(values), reference);
            if ~isfinite(tolerance) || any(abs(difference(:)) > tolerance)
                params = sprintf(['grid.nodes.%s does not match the ' ...
                                  'uniform grid cell counts and ' ...
                                      'spacing.'], name);
                errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                                   'localNormalizeGrid2D', true, params);
            end
        end
    end

    grid.topology = 'uniform';

    grid = localGenerateCoordinates2D(grid);
end

function grid = localNormalizeGrid3D(grid, errorObj)
    if isfield(grid, 'dim')
        if grid.dim ~= 3
            params = sprintf(['grid.dim must be 3 for 3-D normalization; ' ...
                              'received %d.'], grid.dim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'localNormalizeGrid3D', true, params);
        end
    else
        grid.dim = 3;
    end

    countNames = {'m', 'n', 'o'};
    for i = 1:numel(countNames)
        if ~isfield(grid, countNames{i})
            params = sprintf('Missing required field grid.%s.', ...
                             countNames{i});
            errorObj.log_error('MOLE_ERR_INVALID_GRID_SIZE', ...
                               'localNormalizeGrid3D', true, params);
        end
    end

    spacingNames = {'dx', 'dy', 'dz'};
    for i = 1:numel(spacingNames)
        if ~isfield(grid, spacingNames{i})
            params = sprintf('Missing required field grid.%s.', ...
                             spacingNames{i});
            errorObj.log_error('MOLE_ERR_INVALID_GRID_SPACING', ...
                               'localNormalizeGrid3D', true, params);
        end
    end

    localValidateSpacing(grid, {'dx', 'dy', 'dz'}, errorObj);

    grid.m = double(grid.m);
    grid.n = double(grid.n);
    grid.o = double(grid.o);
    grid.dx = double(grid.dx);
    grid.dy = double(grid.dy);
    grid.dz = double(grid.dz);

    expectedSize = [grid.m + 1, grid.n + 1, grid.o + 1];
    nodeNames = {'X', 'Y', 'Z'};
    hasNodes = localHasNodeField(grid, 'X') || localHasNodeField(grid, ...
                                 'Y') || ...
               localHasNodeField(grid, 'Z');

    if hasNodes
        references = {(0:grid.m)' * grid.dx, (0:grid.n) * grid.dy, ...
                      reshape((0:grid.o) * grid.dz, [1, 1, grid.o + 1])};

        for i = 1:numel(nodeNames)
            name = nodeNames{i};
            if ~localHasNodeField(grid, name)
                continue;
            end

            values = grid.nodes.(name);
            if ~isequal(size(values), expectedSize)
                params = sprintf(['grid.nodes.%s must be (%d x %d x %d); ' ...
                                  'received size %s.'], ...
                                 name, expectedSize(1), expectedSize(2), ...
                                     expectedSize(3), ...
                                 mat2str(size(values)));
                errorObj.log_error('MOLE_ERR_GRID_NODAL_SZ_MISMATCH', ...
                                   'localNormalizeGrid3D', true, params);
            end

            if ~isnumeric(values) || ~isreal(values) ...
                || ~all(isfinite(values(:)))
                params = sprintf(['grid.nodes.%s must contain real, ' ...
                                  'finite numeric data.'], name);
                errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                                   'localNormalizeGrid3D', true, params);
            end

            reference = references{i};
            scale = max(abs(reference(:)));
            if isa(values, 'single')
                tolerance = 16 * double(eps(single(scale)));
            else
                tolerance = 16 * eps(scale);
            end

            difference = bsxfun(@minus, double(values), reference);
            if ~isfinite(tolerance) || any(abs(difference(:)) > tolerance)
                params = sprintf(['grid.nodes.%s does not match the ' ...
                                  'uniform grid cell counts and ' ...
                                      'spacing.'], name);
                errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', ...
                                   'localNormalizeGrid3D', true, params);
            end
        end
    end

    grid.topology = 'uniform';

    grid = localGenerateCoordinates3D(grid);
end

function localRejectCoefficients(grid, errorObj)
% The boundary coefficients a0 and b0 of a0 u + b0 du/dn = g used to be grid
% fields, and grid.bc.isPeriodic was derived from them. They now belong to
% the boundary condition object, so that an all-zero pair is a coefficient
% like any other and periodicity has a single source: grid.bc.isPeriodic.
% A caller still supplying them is told where they went, because silently
% dropping them would change the periodicity of their grid.
    names = {'dc', 'nc'};
    for i = 1:numel(names)
        name = names{i};
        if isfield(grid, name) || isfield(grid.bc, name)
            params = sprintf(['grid.%s and grid.bc.%s are no longer grid ' ...
                'fields. ' ...
                              'Pass the boundary coefficients to ' ...
                              'makeBC(alpha, beta, grid) instead, and ' ...
                                  'set ' ...
                              'grid.bc.isPeriodic for periodic axes.'], ...
                              name, name);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_ARGS', ...
                               'validateGrid', true, params);
        end
    end
end

function grid = localNormalizeIsPeriodic(grid, dim, errorObj)
% Normalize grid.bc.isPeriodic, one logical flag per axis in the order x, y,
% z. The flags are an input, kept as supplied: an axis is periodic because
% the caller said so, not because of the values of any coefficient. A grid
% without them is nonperiodic on every axis.
%
% A top-level grid.isPeriodic is accepted as a shorthand and folded into
% grid.bc.isPeriodic, which is the field the operators read.
    hasFlat = isfield(grid, 'isPeriodic');
    hasNested = isfield(grid.bc, 'isPeriodic');

    % Two spellings of one value must agree; otherwise there is no way to
    % tell which the caller meant.
    if hasFlat && hasNested && ~isequal(grid.isPeriodic, grid.bc.isPeriodic)
        params = ['grid.isPeriodic and grid.bc.isPeriodic are both set ' ...
                  'and differ.'];
        errorObj.log_error('MOLE_ERR_INVALID_GRID_ARGS', ...
                           'localNormalizeIsPeriodic', true, params);
    end
    if hasFlat && ~hasNested
        grid.bc.isPeriodic = grid.isPeriodic;
        hasNested = true;
    end
    % The shorthand is an alias, not a second field: dropping it leaves one
    % place to read the flags and makes both spellings give the same grid.
    if hasFlat
        grid = rmfield(grid, 'isPeriodic');
    end

    if ~hasNested
        grid.bc.isPeriodic = false(dim, 1);
        return;
    end

    values = grid.bc.isPeriodic;

    % Numeric 0 and 1 are rejected even when there are dim of them, matching
    % the check grad2D, div2D, and lap2D already make on the flags.
    if ~islogical(values)
        params = sprintf(['grid.bc.isPeriodic must be logical; received ' ...
                          'class %s.'], ...
                         class(values));
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', ...
                           'localNormalizeIsPeriodic', true, params);
    end
    if ~isvector(values) || numel(values) ~= dim
        params = sprintf(['grid.bc.isPeriodic must hold %d flags, one ' ...
                          'per axis; received size %s.'], ...
                         dim, mat2str(size(values)));
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', ...
                           'localNormalizeIsPeriodic', true, params);
    end

    % A column vector in 2D and 3D, a scalar in 1D, which is the shape grad,
    % div, and lap read.
    grid.bc.isPeriodic = values(:);
end

function grid = localGenerateCoordinates1D(grid)
    m  = grid.m;
    dx = grid.dx;

    x_node   = (0:m)' * dx;                              % (m+1)×1
    x_center = [0; ((1:m) - 0.5)' * dx; m * dx];        % (m+2)×1
    x_face   = x_node;                                   % (m+1)×1

    grid.nodes.X   = x_node;
    grid.centers.X = x_center;
    grid.faces.X   = x_face;
end

function grid = localGenerateCoordinates2D(grid)
    m = grid.m; n = grid.n;
    dx = grid.dx; dy = grid.dy;

    xn = (0:m) * dx;                          % node x: m+1 values
    yn = (0:n) * dy;                           % node y: n+1 values
    xc = [0, (0.5:m-0.5) * dx, m*dx];         % center x: m+2 values
    yc = [0, (0.5:n-0.5) * dy, n*dy];         % center y: n+2 values
    xu = xn;                                   % u-face x: m+1 (same as nodes)
    yu = (0.5:n-0.5) * dy;                    % u-face y: n values
    xv = (0.5:m-0.5) * dx;                    % v-face x: m values
    yv = yn;                                   % v-face y: n+1 (same as nodes)

    [grid.nodes.X,   grid.nodes.Y]   = ndgrid(xn, yn);
    [grid.centers.X, grid.centers.Y] = ndgrid(xc, yc);
    [grid.faces.u.X, grid.faces.u.Y] = ndgrid(xu, yu);
    [grid.faces.v.X, grid.faces.v.Y] = ndgrid(xv, yv);
end

function grid = localGenerateCoordinates3D(grid)
    m = grid.m; n = grid.n; o = grid.o;
    dx = grid.dx; dy = grid.dy; dz = grid.dz;

    xn = (0:m) * dx;
    yn = (0:n) * dy;
    zn = (0:o) * dz;
    xc = [0, (0.5:m-0.5) * dx, m*dx];
    yc = [0, (0.5:n-0.5) * dy, n*dy];
    zc = [0, (0.5:o-0.5) * dz, o*dz];

    [grid.nodes.X,   grid.nodes.Y,   grid.nodes.Z]   = ndgrid(xn, yn, zn);
    [grid.centers.X, grid.centers.Y, grid.centers.Z] = ndgrid(xc, yc, zc);

    [grid.faces.u.X, grid.faces.u.Y, grid.faces.u.Z] = ndgrid(xn, ...
     (0.5:n-0.5)*dy, (0.5:o-0.5)*dz);
    [grid.faces.v.X, grid.faces.v.Y, ...
     grid.faces.v.Z] = ndgrid((0.5:m-0.5)*dx, yn, (0.5:o-0.5)*dz);
    [grid.faces.w.X, grid.faces.w.Y, ...
     grid.faces.w.Z] = ndgrid((0.5:m-0.5)*dx, (0.5:n-0.5)*dy, zn);
end

function grid = localNormalizeCurvilinear2D(grid, errorObj)
    if isfield(grid, 'dim')
        if grid.dim ~= 2
            params = sprintf(['grid.dim must be 2 for 2-D curvilinear ' ...
                              'normalization; received %d.'], grid.dim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'localNormalizeCurvilinear2D', true, params);
        end
    else
        grid.dim = 2;
    end
    grid.m = double(grid.m);
    grid.n = double(grid.n);
    grid = localValidateCurvilinearNodes2D(grid, errorObj);
    grid = localDeriveCurvilinearCoordinates2D(grid);
end

function grid = localValidateCurvilinearNodes2D(grid, errorObj)
    m = grid.m; n = grid.n;
    if ~isfield(grid, 'nodes')
        params = ['Curvilinear grid requires grid.nodes.X and ' ...
                  'grid.nodes.Y before full validation.'];
        errorObj.log_error('MOLE_ERR_INVALID_CURVILINEAR_GRID', ...
                           'localValidateCurvilinearNodes2D', true, params);
    end
    if ~isstruct(grid.nodes) || ~isscalar(grid.nodes)
        params = sprintf(['grid.nodes must be a scalar struct; received ' ...
                          'class %s with size %s.'], class(grid.nodes), ...
                          mat2str(size(grid.nodes)));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', ...
                           'localValidateCurvilinearNodes2D', true, params);
    end
    if ~isfield(grid.nodes, 'X') || ~isfield(grid.nodes, 'Y')
        params = ['Curvilinear grid requires grid.nodes.X and ' ...
                  'grid.nodes.Y before full validation.'];
        errorObj.log_error('MOLE_ERR_INVALID_CURVILINEAR_GRID', ...
                           'localValidateCurvilinearNodes2D', true, params);
    end
    expected = [m+1, n+1];
    if ~isequal(size(grid.nodes.X), expected) ...
                || ~isequal(size(grid.nodes.Y), expected)
        params = sprintf(['Curvilinear grid.nodes.X/Y must be (%d x %d); ' ...
                          'received sizes %s and %s.'], m+1, n+1, ...
                          mat2str(size(grid.nodes.X)), ...
                          mat2str(size(grid.nodes.Y)));
        errorObj.log_error('MOLE_ERR_GRID_NODAL_SZ_MISMATCH', ...
                           'localValidateCurvilinearNodes2D', true, params);
    end
    localValidateCurvilinearNodeData(grid.nodes, {'X', 'Y'}, errorObj);
end

function grid = localDeriveCurvilinearCoordinates2D(grid)
    NX = grid.nodes.X;
    NY = grid.nodes.Y;
    % u-faces: average adjacent nodes along y (columns)
    grid.faces.u.X = 0.5 * (NX(:, 1:end-1) + NX(:, 2:end));
    grid.faces.u.Y = 0.5 * (NY(:, 1:end-1) + NY(:, 2:end));
    % v-faces: average adjacent nodes along x (rows)
    grid.faces.v.X = 0.5 * (NX(1:end-1, :) + NX(2:end, :));
    grid.faces.v.Y = 0.5 * (NY(1:end-1, :) + NY(2:end, :));
    % cell centers: bilinear average of 4 surrounding nodes
    grid.centers.X = 0.25 * (NX(1:end-1, 1:end-1) + NX(2:end, 1:end-1) + ...
                              NX(1:end-1, 2:end)   + NX(2:end, 2:end));
    grid.centers.Y = 0.25 * (NY(1:end-1, 1:end-1) + NY(2:end, 1:end-1) + ...
                              NY(1:end-1, 2:end)   + NY(2:end, 2:end));
end

function grid = localNormalizeCurvilinear3D(grid, errorObj)
    if isfield(grid, 'dim')
        if grid.dim ~= 3
            params = sprintf(['grid.dim must be 3 for 3-D curvilinear ' ...
                              'normalization; received %d.'], grid.dim);
            errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', ...
                               'localNormalizeCurvilinear3D', true, params);
        end
    else
        grid.dim = 3;
    end
    grid.m = double(grid.m);
    grid.n = double(grid.n);
    grid.o = double(grid.o);
    grid = localValidateCurvilinearNodes3D(grid, errorObj);
    grid = localDeriveCurvilinearCoordinates3D(grid);
end

function grid = localValidateCurvilinearNodes3D(grid, errorObj)
    m = grid.m; n = grid.n; o = grid.o;
    if ~isfield(grid, 'nodes')
        params = ['Curvilinear grid requires grid.nodes.X, grid.nodes.Y, ' ...
                  'and grid.nodes.Z before full validation.'];
        errorObj.log_error('MOLE_ERR_INVALID_CURVILINEAR_GRID', ...
                           'localValidateCurvilinearNodes3D', true, params);
    end
    if ~isstruct(grid.nodes) || ~isscalar(grid.nodes)
        params = sprintf(['grid.nodes must be a scalar struct; received ' ...
                          'class %s with size %s.'], class(grid.nodes), ...
                          mat2str(size(grid.nodes)));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', ...
                           'localValidateCurvilinearNodes3D', true, params);
    end
    if ~isfield(grid.nodes, 'X') || ~isfield(grid.nodes, 'Y') ...
                || ~isfield(grid.nodes, 'Z')
        params = ['Curvilinear grid requires grid.nodes.X, grid.nodes.Y, ' ...
                  'and grid.nodes.Z before full validation.'];
        errorObj.log_error('MOLE_ERR_INVALID_CURVILINEAR_GRID', ...
                           'localValidateCurvilinearNodes3D', true, params);
    end
    expected = [m+1, n+1, o+1];
    if ~isequal(size(grid.nodes.X), expected) ...
                || ~isequal(size(grid.nodes.Y), expected) || ...
       ~isequal(size(grid.nodes.Z), expected)
        params = sprintf(['Curvilinear grid.nodes.X/Y/Z must be' ...
                        '(%d x %d x %d); received X=%s, Y=%s, and Z=%s.'], ...
                        m+1, n+1, o+1, mat2str(size(grid.nodes.X)), ...
                        mat2str(size(grid.nodes.Y)), ...
                        mat2str(size(grid.nodes.Z)));
        errorObj.log_error('MOLE_ERR_GRID_NODAL_SZ_MISMATCH', ...
                           'localValidateCurvilinearNodes3D', true, params);
    end
    localValidateCurvilinearNodeData(grid.nodes, {'X', 'Y', 'Z'}, errorObj);
end

function localValidateCurvilinearNodeData(nodes, fieldNames, errorObj)
% Curvilinear node coordinates must be real, finite numeric data -- correct
% array shape alone doesn't guarantee they're safe to interpolate/derive from.
    for i = 1:numel(fieldNames)
        name = fieldNames{i};
        value = nodes.(name);
        if ~isnumeric(value) || ~isreal(value)
            params = sprintf(['grid.nodes.%s must contain real numeric ' ...
                              'data.'], name);
            errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES',    ...
                        'localValidateCurvilinearNodeData', true, params);
        elseif ~all(isfinite(value(:)))
            params = sprintf(['grid.nodes.%s must contain only finite ' ...
                              'values.'], name);
            errorObj.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES',    ...
                     'localValidateCurvilinearNodeData', true, params);
        end
    end
end

function grid = localDeriveCurvilinearCoordinates3D(grid)
    NX = grid.nodes.X;
    NY = grid.nodes.Y;
    NZ = grid.nodes.Z;

    % u-faces: full range in x, bilinear average over y and z
    grid.faces.u.X = 0.25 * (NX(:,1:end-1,1:end-1) + NX(:,2:end,1:end-1) + ...
                              NX(:,1:end-1,2:end)   + NX(:,2:end,2:end));
    grid.faces.u.Y = 0.25 * (NY(:,1:end-1,1:end-1) + NY(:,2:end,1:end-1) + ...
                              NY(:,1:end-1,2:end)   + NY(:,2:end,2:end));
    grid.faces.u.Z = 0.25 * (NZ(:,1:end-1,1:end-1) + NZ(:,2:end,1:end-1) + ...
                              NZ(:,1:end-1,2:end)   + NZ(:,2:end,2:end));

    % v-faces: full range in y, bilinear average over x and z
    grid.faces.v.X = 0.25 * (NX(1:end-1,:,1:end-1) + NX(2:end,:,1:end-1) + ...
                              NX(1:end-1,:,2:end)   + NX(2:end,:,2:end));
    grid.faces.v.Y = 0.25 * (NY(1:end-1,:,1:end-1) + NY(2:end,:,1:end-1) + ...
                              NY(1:end-1,:,2:end)   + NY(2:end,:,2:end));
    grid.faces.v.Z = 0.25 * (NZ(1:end-1,:,1:end-1) + NZ(2:end,:,1:end-1) + ...
                              NZ(1:end-1,:,2:end)   + NZ(2:end,:,2:end));

    % w-faces: full range in z, bilinear average over x and y
    grid.faces.w.X = 0.25 * (NX(1:end-1,1:end-1,:) + NX(2:end,1:end-1,:) + ...
                              NX(1:end-1,2:end,:)   + NX(2:end,2:end,:));
    grid.faces.w.Y = 0.25 * (NY(1:end-1,1:end-1,:) + NY(2:end,1:end-1,:) + ...
                              NY(1:end-1,2:end,:)   + NY(2:end,2:end,:));
    grid.faces.w.Z = 0.25 * (NZ(1:end-1,1:end-1,:) + NZ(2:end,1:end-1,:) + ...
                              NZ(1:end-1,2:end,:)   + NZ(2:end,2:end,:));

    % cell centers: trilinear average of 8 surrounding nodes
    grid.centers.X = 0.125 * ( ...
        NX(1:end-1,1:end-1,1:end-1) + NX(2:end,1:end-1,1:end-1) + ...
        NX(1:end-1,2:end,1:end-1)   + NX(2:end,2:end,1:end-1)   + ...
        NX(1:end-1,1:end-1,2:end)   + NX(2:end,1:end-1,2:end)   + ...
        NX(1:end-1,2:end,2:end)     + NX(2:end,2:end,2:end));
    grid.centers.Y = 0.125 * ( ...
        NY(1:end-1,1:end-1,1:end-1) + NY(2:end,1:end-1,1:end-1) + ...
        NY(1:end-1,2:end,1:end-1)   + NY(2:end,2:end,1:end-1)   + ...
        NY(1:end-1,1:end-1,2:end)   + NY(2:end,1:end-1,2:end)   + ...
        NY(1:end-1,2:end,2:end)     + NY(2:end,2:end,2:end));
    grid.centers.Z = 0.125 * ( ...
        NZ(1:end-1,1:end-1,1:end-1) + NZ(2:end,1:end-1,1:end-1) + ...
        NZ(1:end-1,2:end,1:end-1)   + NZ(2:end,2:end,1:end-1)   + ...
        NZ(1:end-1,1:end-1,2:end)   + NZ(2:end,1:end-1,2:end)   + ...
        NZ(1:end-1,2:end,2:end)     + NZ(2:end,2:end,2:end));
end
