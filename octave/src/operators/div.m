function D = div(k, grid, errorObj)
% PURPOSE
% Returns the one-dimensional mimetic divergence operator. The divergence
% measures the net outward flux of a vector field per unit length. The
% operator takes the values of the vector field at the cell faces and
% approximates its divergence at the cell centers.
%
% DESCRIPTION
% Returns a periodic or a nonperiodic divergence operator, depending on the
% boundary conditions of the grid. The boundary conditions have the form
%                              a0 U + b0 dU/dn = g,
% and validateGrid sets grid.bc.isPeriodic to true when the boundary
% coefficients grid.bc.dc and grid.bc.nc are all zero.
%   Periodic:    divPeriodic returns a grid.m by grid.m operator.
%   Nonperiodic: divNonPeriodic returns a grid.m+2 by grid.m+1 operator.
%                Its first and last rows, for the two boundary points, are
%                zero.
%
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : MOLE grid object with m, dx, valid, and
%                       bc.isPeriodic. The grid needs at least 2*k + 1 cells.
%            errorObj : (optional) MOLE_errors object that records errors.
%                       A new MOLE_errors object is used when omitted.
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

    % Check the number of arguments first. Every later check reads grid
    % fields, so a missing grid would otherwise fail with an Octave error
    % instead of a MOLE error.
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'div', true, ...
                           'div expects k, grid, and an optional error object.');
    end

    % Check whether the grid is valid
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'div', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'div', true, params);
    end

    % Check the number of cells: the divergence needs at least 2*k + 1
    % cells, one more than the gradient.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', 'div', true, params);
    end

    % Return the periodic or nonperiodic operator, using the periodic flag
    % that validateGrid computes from grid.bc.dc and grid.bc.nc.
    if grid.bc.isPeriodic
        D = divPeriodic(k, grid, errorObj);
    else
        D = divNonPeriodic(k, grid, errorObj);
    end
end
