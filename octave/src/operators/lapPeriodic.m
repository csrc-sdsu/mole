function L = lapPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m by grid.m one-dimensional mimetic Laplacian operator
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
% L takes the scalar field at the m cell centers and returns the second
% derivative at the same m cell centers. The two ends of the domain are
% joined, so cell center m is next to cell center 1.
%
% L is the periodic divergence times the periodic gradient, L = D*G. Since
% D = -G', L = -G'*G, which makes L symmetric.
%
% SYNTAX
% L = lapPeriodic(k, grid)
% L = lapPeriodic(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'lapPeriodic', ...
                           true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf(['Order of accuracy k must be 2, 4, 6, or 8 but ' ...
                          'k: %s was given.'], mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'lapPeriodic', ...
                           true, params);
    end

    % Check the Laplacian minimum, 2*k + 1 cells, here. Otherwise a short
    % grid would be reported as a divergence error by divPeriodic.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', ...
                         num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', ...
                           'lapPeriodic', true, params);
    end

    % G takes the cell-center values to the faces and D brings them back to
    % the cell centers, so D*G is the second derivative. Any error is
    % recorded in the same errorObj.
    D = divPeriodic(k, grid, errorObj);
    G = gradPeriodic(k, grid, errorObj);
    L = D*G;
end
