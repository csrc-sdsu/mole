function G = grad(k, grid, errorObj)
% PURPOSE
% Returns the one-dimensional mimetic gradient operator. The gradient of a
% scalar field is the vector of its partial derivatives; in one dimension
% it is the derivative du/dx. The operator takes the values of the scalar
% field at the cell centers and approximates its derivative at the cell
% faces.
%
% DESCRIPTION
% Returns a periodic or a nonperiodic gradient operator, depending on the
% boundary conditions of the grid. The boundary conditions have the form
%                              a0 U + b0 dU/dn = g,
% and validateGrid sets grid.bc.isPeriodic to true when the boundary
% coefficients grid.bc.dc and grid.bc.nc are all zero.
%   Periodic:    gradPeriodic returns a grid.m by grid.m operator.
%   Nonperiodic: gradNonPeriodic returns a grid.m+1 by grid.m+2 operator.
%
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : MOLE grid object with m, dx, valid, and
%                       bc.isPeriodic. The grid needs at least 2*k cells.
%            errorObj : (optional) MOLE_errors object that records errors.
%                       A new MOLE_errors object is used when omitted.
%
% SYNTAX
%  G = grad(k, grid)
%  G = grad(k, grid, errorObj)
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
    if nargin ~= 2 && nargin ~= 3
        params = 'grad expects k, grid, and an optional error object.';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'grad', true, params);
    end

    % Check whether the grid is valid
    if ~grid.valid
        % List the grid parameters that grad uses in the error report.
        params = sprintf('grid.m = %s, grid.dx = %s, grid.bc.isPeriodic = %s', ...
                         mat2str(grid.m), mat2str(grid.dx), mat2str(grid.bc.isPeriodic));
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'grad', true, params);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'grad', true, params);

    end
    % Check the number of cells: the gradient needs at least 2*k cells.
    if grid.m < 2*k
        params = sprintf('grid.m and k must meet m >= %s for k = %s',num2str(2*k), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INSUFFICIENT_CELLS', 'grad', true, params);
    end

    % Return the periodic or nonperiodic operator, using the periodic flag
    % that validateGrid computes from grid.bc.dc and grid.bc.nc.
    if grid.bc.isPeriodic
        G = gradPeriodic(k, grid, errorObj);
    else
        G = gradNonPeriodic(k, grid, errorObj);
    end
end
