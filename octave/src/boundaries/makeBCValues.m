function valuesObj = makeBCValues(v, grid, errorObj)
% PURPOSE
% This function builds a boundary value object from the boundary values and
% a validated grid. It is the right-hand side counterpart of makeBC: makeBC
% holds the coefficients of a0 u + b0 du/dn = g and this object holds g.
%
% DESCRIPTION
% v holds one vector of values per side, ordered [left; right] in 1D,
% [left; right; bottom; top] in 2D, and [left; right; bottom; top; front;
% back] in 3D, so side s lies on axis ceil(s/2).
%
% A periodic axis has no boundary, so the entries of its two sides are
% never read. They keep their slots in v, so the side order never changes,
% and anything may be passed there, for example []. Periodicity comes from
% grid.bc.isPeriodic.
%
% Points shared by two or three sides (corners and edges) belong to one
% side only, the side on the later axis, so that no entry is written twice.
% A side on axis a therefore has one value per point of the other axes:
% every point of an earlier axis, and only the cell centers of a later
% axis, whose boundary points belong to its own sides. With
% nx = m + 2*~px and ny = n + 2*~py, the number of x and y points, the
% components of v for a nonperiodic axis are column vectors:
% 1D: v{1}, v{2} (left, right): 1 x 1.
% 2D: v{1}, v{2} (left, right): n x 1, one value per y cell center.
%     v{3}, v{4} (bottom, top): nx x 1, one value per x point.
% 3D: v{1}, v{2} (left, right): (n*o) x 1, one value per y and z cell
%                               center.
%     v{3}, v{4} (bottom, top): (nx*o) x 1, one value per x point and z
%                               cell center.
%     v{5}, v{6} (front, back): (nx*ny) x 1, one value per x and y point.
% The values are ordered with x changing fastest, then y, then z.
%
% The coefficients and the values of one problem are built from the same
% grid: addScalarBC compares only their dimension, so a mismatched pair is
% its caller's responsibility.
%
% valuesObj holds dim, valid, isPeriodic, and v. The coordinate arrays and
% the other grid fields are not copied, so the grid is read here only and
% is not needed afterwards.
%
% Parameters:
% output
% valuesObj : Boundary value object (struct) with the fields above
%
% input
%         v : g ((2*dim)x1 cell array of column vectors, in the side order
%             above)
%      grid : MOLE grid object from validateGrid with dim, valid, m (and n,
%             o as dim requires), and bc.isPeriodic
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% valuesObj = makeBCValues(v, grid)
% valuesObj = makeBCValues(v, grid, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 3
        errorObj = MOLE_errors();
    end
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'makeBCValues', true, ...
                           ['makeBCValues expects v, grid, and an ' ...
                            'optional error object.']);
    end

    axisNames = 'mno';

    % The grid is a user input, so check it carries the fields read below
    % before reading any of them.
    localCheckStruct(grid, 'grid', {'valid', 'dim', 'bc'}, errorObj);

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_BC_GRID_HAS_ERRORS', 'makeBCValues', ...
                           true);
    end

    dim = grid.dim;
    if ~isscalar(dim) || ~isnumeric(dim) || ~any(dim == [1, 2, 3])
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'makeBCValues', ...
                           true, ...
                           sprintf(['grid.dim must be 1, 2, or 3; ' ...
                                    'received %s.'], mat2str(dim)));
    end
    localCheckStruct(grid, 'grid', cellstr(axisNames(1:dim)'), errorObj);
    localCheckStruct(grid.bc, 'grid.bc', {'isPeriodic'}, errorObj);
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'makeBCValues', true);
    end
    if numel(grid.bc.isPeriodic) ~= dim
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', ...
                           'makeBCValues', true, ...
                           sprintf(['grid.bc.isPeriodic needs %d flags, ' ...
                                    'one per axis.'], dim));
    end

    numSides = 2*dim;

    % v holds one vector of values per side, so it must be a cell array.
    if ~iscell(v) || ~isequal(size(v), [numSides 1])
        params = sprintf('v needs to be a %dx1 cell array', numSides);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'makeBCValues', ...
                           true, params);
    end

    % Cell count of each axis, x first, and its number of points: the cell
    % centers, plus the two boundary points when the axis is nonperiodic.
    axisNames = 'mno';
    cells = zeros(1, dim);
    for a = 1:dim
        cells(a) = grid.(axisNames(a));
    end
    numPoints = cells + 2*~grid.bc.isPeriodic(:)';

    % One value per boundary point of each nonperiodic side, as a column
    % vector. isequal on the size also rejects an array with more than two
    % dimensions. The entries of a periodic axis are not read, so they are
    % not checked.
    for s = 1:numSides
        a = ceil(s/2);
        if grid.bc.isPeriodic(a)
            continue;
        end
        count = prod(numPoints(1:a-1))*prod(cells(a+1:end));
        if ~isnumeric(v{s}) || ~isequal(size(v{s}), [count 1])
            params = sprintf('v{%d} needs to be a %dx1 vector', s, count);
            errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', ...
                               'makeBCValues', true, params);
        end
    end

    valuesObj = struct('dim', dim, 'valid', grid.valid, ...
                       'isPeriodic', grid.bc.isPeriodic(:), 'v', {v});
end

function localCheckStruct(obj, name, fields, errorObj)
% The input must be a scalar struct carrying every field this function
% reads. Reporting the first missing field by name is more use than the
% Octave error that would follow, which names the field but not the input.
    if ~isstruct(obj) || ~isscalar(obj)
        params = sprintf('%s must be a scalar struct; received class %s.', ...
                         name, class(obj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'makeBCValues', ...
                           true, params);
    end
    for i = 1:numel(fields)
        if ~isfield(obj, fields{i})
            params = sprintf('%s is missing the field %s.', name, fields{i});
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', ...
                               'makeBCValues', true, params);
        end
    end
end
