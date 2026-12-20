function b = addScalarBCrhs(b, bcObj, valuesObj, rows, errorObj)
% PURPOSE
% This function places the nonperiodic boundary condition values of each
% side of a 1D, 2D, or 3D grid into the right-hand side vector b.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where valuesObj.v holds g. The values and rows are both ordered
% [left; right] in 1D, [left; right; bottom; top] in 2D, and [left; right;
% bottom; top; front; back] in 3D, and b(rows{s}) is set to v{s} for each
% side s. Side s lies on axis ceil(s/2). The periodic flags are read from
% bcObj.isPeriodic, and the indices and values of a periodic axis are not
% used.
%
% rows{s} holds the rows in which the matrix of side s from addScalarBClhs
% is nonzero, in increasing order, which is the order of the values in
% v{s}. addScalarBC finds them this way.
%
% Parameters:
% output
%         b : Right hand side with boundary conditions added
%
% input
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%     bcObj : Boundary condition object from makeBC, with dim, valid, and
%             isPeriodic
% valuesObj : Boundary value object from makeBCValues, with valid and v,
%             where v is g ((2*dim)x1 cell array of vectors, in the side
%             order above)
%      rows : indices of the entries of b on each side ((2*dim)x1 cell
%             array, in the side order above). rows{s} has one index per
%             value in v{s}.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% b = addScalarBCrhs(b, bcObj, valuesObj, rows)
% b = addScalarBCrhs(b, bcObj, valuesObj, rows, errorObj)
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

    % Check whether the BC objects are usable before reading their fields
    if ~bcObj.valid || ~valuesObj.valid
        errorObj.log_error('MOLE_ERR_BC_NOT_APPLIED', 'BCrhs', true);
    end

    numSides = 2*bcObj.dim;
    v = valuesObj.v;

    % The values and rows hold one vector per side, so both must be cell
    % arrays. The values are named for their field, since v is no longer an
    % argument of this function.
    if ~iscell(v) || ~isequal(size(v), [numSides 1])
        params = sprintf('valuesObj.v needs to be a %dx1 cell array', numSides);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'BCrhs', true, params);
    end
    if ~iscell(rows) || ~isequal(size(rows), [numSides 1])
        params = sprintf('rows needs to be a %dx1 cell array', numSides);
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, params);
    end

    % rhs for nonperiodic boundary conditions. Side s lies on axis
    % ceil(s/2). Linear indexing keeps the shape of b, so a row vector b
    % stays a row vector.
    for s = 1:numSides
        if ~bcObj.isPeriodic(ceil(s/2))
            % each index in rows{s} takes one value of v{s}
            if numel(rows{s}) ~= numel(v{s})
                params = sprintf('rows{%d} and v{%d} need the same length but have %d and %d entries', ...
                                 s, s, numel(rows{s}), numel(v{s}));
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, params);
            end
            b(rows{s}) = v{s};
        end
    end
end
