function bcObj = makeBC(alpha, beta, grid, errorObj)
% PURPOSE
% This function builds a boundary condition object from the boundary
% coefficients and a validated grid. The object holds the coefficients and
% only the grid values that the boundary condition functions read, so
% addScalarBC, addScalarBClhs, and addScalarBCrhs can be called with it on
% 1D, 2D, and 3D grids.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where alpha holds a0 and beta holds b0, one value per side, and du/dn is
% the outward normal derivative. The sides are ordered [left; right] in 1D,
% [left; right; bottom; top] in 2D, and [left; right; bottom; top; front;
% back] in 3D, so side s lies on axis ceil(s/2).
%
% For Dirichlet set: a0 not equal to zero and b0 = 0.
% For Neumann set  : a0 = 0 and b0 not equal to zero.
% For Robin set    : both a0 and b0 not equal to zero.
%
% A periodic axis has no boundary, so nothing is added on its two sides.
% Periodicity comes from grid.bc.isPeriodic, never from the coefficients:
% zero is a valid coefficient. The two sides of a periodic axis keep their
% slots in alpha and beta, so the side order never changes, but whatever is
% passed there is never checked or read. On a nonperiodic axis each side
% needs a0 or b0 to be nonzero and both to be finite: a side with
% a0 = b0 = 0 gives no condition, and makeBC reports it.
%
% The coefficients and the values of one problem are built from the same
% grid: addScalarBC compares only their dimension, so a mismatched pair is
% its caller's responsibility.
%
% bcObj holds dim, valid, topology, m, and dx, with n and dy in 2D and 3D
% and o and dz in 3D, copied from the grid fields of the same names, plus
% isPeriodic copied from grid.bc, and the coefficients in alpha and beta.
% The coordinate arrays and the other grid fields are not copied, so the
% grid is read here only and is not needed afterwards.
%
% Parameters:
% output
%     bcObj : Boundary condition object (struct) with the fields above
%
% input
%     alpha : a0 on each side ((2*dim)x1 vector in the side order above)
%      beta : b0 on each side ((2*dim)x1 vector in the side order above)
%      grid : MOLE grid object from validateGrid with dim, valid, topology,
%             m, dx (and n, dy, o, dz as dim requires), and bc.isPeriodic
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% bcObj = makeBC(alpha, beta, grid)
% bcObj = makeBC(alpha, beta, grid, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 4
        errorObj = MOLE_errors();
    end
    if nargin < 3
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'makeBC', true, ...
                           ['makeBC expects alpha, beta, grid, and an ' ...
                            'optional error object.']);
    end

    axisNames = 'mno';
    stepNames = {'dx', 'dy', 'dz'};

    % The grid is a user input, so check it carries the fields read below
    % before reading any of them.
    localCheckStruct(grid, 'grid', {'valid', 'dim', 'topology', 'bc'}, ...
                     errorObj);

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_BC_GRID_HAS_ERRORS', 'makeBC', true);
    end

    dim = grid.dim;
    if ~isscalar(dim) || ~isnumeric(dim) || ~any(dim == [1, 2, 3])
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'makeBC', true, ...
                           sprintf(['grid.dim must be 1, 2, or 3; ' ...
                                    'received %s.'], mat2str(dim)));
    end
    localCheckStruct(grid, 'grid', ...
                     [cellstr(axisNames(1:dim)'); stepNames(1:dim)'], ...
                      errorObj);
    localCheckStruct(grid.bc, 'grid.bc', {'isPeriodic'}, errorObj);
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'makeBC', true);
    end
    if numel(grid.bc.isPeriodic) ~= dim
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'makeBC', ...
                           true, ...
                           sprintf(['grid.bc.isPeriodic needs %d flags, ' ...
                                    'one per axis.'], dim));
    end

    numSides = 2*dim;

    % Require exactly one coefficient per side, so the sides can be
    % checked below without an index error. The boundary condition
    % functions rely on this check and do not repeat it.
    localCheckSideCount(alpha, numSides, 'alpha', errorObj);
    localCheckSideCount(beta, numSides, 'beta', errorObj);

    % A side with a0 = b0 = 0 on a nonperiodic axis gives no condition:
    % addScalarBClhs would give its matrix no entries. A nonfinite
    % coefficient would spread NaN or Inf through the boundary row. Side s
    % lies on axis ceil(s/2). The sides of a periodic axis are not
    % boundaries, so they are skipped.
    sideNames = {'left', 'right', 'bottom', 'top', 'front', 'back'};
    for s = 1:numSides
        if grid.bc.isPeriodic(ceil(s/2))
            continue;
        end
        a = alpha(s);
        b = beta(s);
        if ~isfinite(a) || ~isfinite(b) || (a == 0 && b == 0)
            params = sprintf('side %d (%s) has alpha = %s and beta = %s', ...
                             s, sideNames{s}, mat2str(a), mat2str(b));
            errorObj.log_error('MOLE_ERR_BC_INCOMPLETE_SIDE', 'makeBC', ...
                               true, params);
        end
    end

    % Copy the grid values that the boundary condition functions read.
    bcObj = struct('dim', dim, 'valid', grid.valid, ...
                   'topology', grid.topology, 'm', grid.m, 'dx', grid.dx);
    if dim >= 2
        bcObj.n = grid.n;
        bcObj.dy = grid.dy;
    end
    if dim == 3
        bcObj.o = grid.o;
        bcObj.dz = grid.dz;
    end
    bcObj.isPeriodic = grid.bc.isPeriodic(:);
    bcObj.alpha = alpha(:);
    bcObj.beta = beta(:);
end

function localCheckStruct(obj, name, fields, errorObj)
% The input must be a scalar struct carrying every field this function
% reads. Reporting the first missing field by name is more use than the
% Octave error that would follow, which names the field but not the input.
    if ~isstruct(obj) || ~isscalar(obj)
        params = sprintf('%s must be a scalar struct; received class %s.', ...
                         name, class(obj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'makeBC', true, ...
                           params);
    end
    for i = 1:numel(fields)
        if ~isfield(obj, fields{i})
            params = sprintf('%s is missing the field %s.', name, fields{i});
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'makeBC', ...
                               true, params);
        end
    end
end

function localCheckSideCount(values, numSides, name, errorObj)
% One coefficient per side, as a column vector. isequal on the size also
% rejects an array with more than two dimensions, which would otherwise be
% read with the wrong indices.
    if ~isnumeric(values) || ~isequal(size(values), [numSides 1])
        params = sprintf('%s needs to be a %dx1 vector', name, numSides);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'makeBC', true, ...
                           params);
    end
end
