function D = div(k, grid, errorObj)
% PURPOSE
% This divergence operator computes the net outward flux per unit length of
% a vector field, mapping values on cell faces to values at cell centers.
%
% DESCRIPTION
% Returns a one-dimensional mimetic divergence operator depending on whether
% or not the operator will contain a periodic boundary condition type
%                              a0 U + b0 dU/dn = g,
% as recorded by grid.bc.isPeriodic.
%
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : MOLE grid object with m, dx, valid, and bc.isPeriodic
%            errorObj : (optional) MOLE_errors object receiving construction errors
%
% The grid requires at least 2*k + 1 cells. A periodic grid returns the
% grid.m by grid.m operator from divPeriodic; otherwise divNonPeriodic
% returns the grid.m+2 by grid.m+1 operator, whose two boundary rows are zero.
%
% SYNTAX
%  D = div(k, grid)
%  D = div(k, grid, errorObj)
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%
    if nargin < 3
        errorObj = MOLE_errors();
    end

    % Check the argument count first: every later check reads grid fields.
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'div', true, ...
                           'div expects k, grid, and an optional error object.');
    end

    % Check whether the grid is valid
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'div', true);
    end

    % Check order of accuracy; stencils exist only for k = 2, 4, 6, and 8.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'div', true, params);
    end

    % Divergence requires one more cell than the gradient: m >= 2*k + 1.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', 'div', true, params);
    end

    % Dispatch on the periodic flag computed from dc and nc by validateGrid.
    if grid.bc.isPeriodic
        D = divPeriodic(k, grid, errorObj);
    else
        D = divNonPeriodic(k, grid, errorObj);
    end
end
