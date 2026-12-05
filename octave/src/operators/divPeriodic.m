function D = divPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m by grid.m one-dimensional mimetic divergence operator
% when the boundary condition is periodic.
%
% DESCRIPTION
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : Grid object with attributes m (number of cells, at
%                       least 2*k + 1), dx (step size), and valid
%            errorObj : (optional) MOLE_errors object that records errors.
%                       A new MOLE_errors object is used when omitted.
%
% D takes the vector field at the m faces and returns the divergence at the
% m cell centers. Row i is the divergence at cell center i, which lies
% between faces i and i+1 (face m+1 is face 1).
%
% The periodic divergence is the negative transpose of the periodic
% gradient, D = -G', so it is built from gradPeriodic instead of having its
% own coefficients.
%
% SYNTAX
% D = divPeriodic(k, grid)
% D = divPeriodic(k, grid, errorObj)
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 3
        errorObj = MOLE_errors();
    end

    % Check whether the grid is valid
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'divPeriodic', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'divPeriodic', true, params);
    end

    % Check the number of cells here: the divergence needs at least 2*k + 1
    % cells, but gradPeriodic only checks for 2*k, so it would accept m = 2*k.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', 'divPeriodic', true, params);
    end

    % Build the periodic gradient on the same grid and return its negative
    % transpose. errorObj is passed on so gradPeriodic records any error in
    % the same object.
    D = - gradPeriodic(k, grid, errorObj)';
end
