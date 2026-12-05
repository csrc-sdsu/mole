function D = divPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m by grid.m one-dimensional mimetic divergence operator
% when the boundary condition is periodic
%
% DESCRIPTION
% Parameters:
%                k    : Order of accuracy
%                grid : Grid object with attributes m number of cells and
%                       dx step size
%            errorObj : (optional) MOLE_errors object receiving construction errors
%
% The periodic divergence is the negative transpose of the periodic
% gradient, so it is built from gradPeriodic rather than its own construction.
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

    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'divPeriodic', true, params);
    end

    % Check the divergence minimum here: gradPeriodic only requires 2*k cells,
    % so it would accept the m = 2*k case that the divergence must reject.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', 'divPeriodic', true, params);
    end

    % Reuse the periodic gradient on the same grid and pass the logger through.
    D = - gradPeriodic(k, grid, errorObj)';
end
