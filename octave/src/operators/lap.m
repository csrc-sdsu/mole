function L = lap(k, grid, errorObj)
% PURPOSE
% Returns the one-dimensional mimetic Laplacian operator, which takes scalar
% field values at the cell centers and approximates the second derivative
% d2u/dx2 at the cell centers.
%
% DESCRIPTION
% The Laplacian is the divergence of the gradient, L = D*G. The gradient
% takes the values from the cell centers to the faces, and the divergence
% brings them back to the cell centers.
%
% Returns a periodic or a nonperiodic Laplacian operator, depending on the
% boundary conditions of the grid. The boundary conditions have the form
%                              a0 U + b0 dU/dn = g,
% and validateGrid sets grid.bc.isPeriodic to true when the boundary
% coefficients grid.bc.dc and grid.bc.nc are all zero.
%   Periodic:    lapPeriodic returns a grid.m by grid.m operator.
%   Nonperiodic: lapNonPeriodic returns a grid.m+2 by grid.m+2 operator.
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
%  L = lap(k, grid)
%  L = lap(k, grid, errorObj)
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%
    if nargin < 3
        errorObj = MOLE_errors();
    end

    % Check this first: the later checks read grid fields, so a missing grid
    % would fail with an Octave error instead of a MOLE error.
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'lap', true, ...
                           'lap expects k, grid, and an optional error object.');
    end

    % Check whether the grid is valid
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'lap', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'lap', true, params);
    end

    % Check the number of cells: the Laplacian uses the divergence, so it
    % needs the same 2*k + 1 cells
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', 'lap', true, params);
    end

    if grid.bc.isPeriodic
        L = lapPeriodic(k, grid, errorObj);
    else
        L = lapNonPeriodic(k, grid, errorObj);
    end
end
