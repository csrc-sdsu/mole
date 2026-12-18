function b = addScalarBC3Drhs(b, grid, v, rows, errorObj)
% PURPOSE
% This function places the non-periodic boundary condition values of each
% face into the right-hand side vector b.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where v holds g. v and rows are both ordered [left; right; bottom; top;
% front; back], and b(rows{s}) is set to v{s} for each side s. The left
% and right sides are on the x-axis, the bottom and top sides on the
% y-axis, and the front and back sides on the z-axis. The periodic flags
% are read from grid.bc.isPeriodic, and the indices and values of a
% periodic axis are not used.
%
% Parameters:
% output
%         b : Right hand side with boundary conditions added
%
% input
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%      grid : MOLE grid object with valid and bc.isPeriodic (periodic
%             flags for the x, y, and z axes)
%         v : g (6x1 cell array of vectors for left, right, bottom, top,
%             front, back boundaries, resp.)
%      rows : indices of the entries of b on each face (6x1 cell array for
%             left, right, bottom, top, front, back boundaries, resp.).
%             rows{s} has one index per value in v{s}.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% b = addScalarBC3Drhs(b, grid, v, rows)
% b = addScalarBC3Drhs(b, grid, v, rows, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 5
        errorObj = MOLE_errors();
    end

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC3Drhs', true);
    end

    % v and rows hold one vector per face, so both must be cell arrays.
    if ~iscell(v) || ~isequal(size(v), [6 1])
        params = 'v needs to be a 6x1 cell array';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3Drhs', true, params);
    end
    if ~iscell(rows) || ~isequal(size(rows), [6 1])
        params = 'rows needs to be a 6x1 cell array';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3Drhs', true, params);
    end

    % rhs for non-periodic boundary conditions. Sides 1 and 2 (left, right)
    % are on the x-axis, sides 3 and 4 (bottom, top) on the y-axis, and
    % sides 5 and 6 (front, back) on the z-axis, so side s is on axis
    % ceil(s/2). Linear indexing keeps the shape of b, so a row vector b
    % stays a row vector.
    for s = 1:6
        if ~grid.bc.isPeriodic(ceil(s/2))
            % each index in rows{s} takes one value of v{s}
            if numel(rows{s}) ~= numel(v{s})
                params = sprintf('rows{%d} and v{%d} need the same length but have %d and %d entries', ...
                                 s, s, numel(rows{s}), numel(v{s}));
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3Drhs', true, params);
            end
            b(rows{s}) = v{s};
        end
    end
end
