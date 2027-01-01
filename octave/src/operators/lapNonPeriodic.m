function L = lapNonPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m+2 by grid.m+2 one-dimensional mimetic Laplacian operator
% when the boundary condition is not periodic.
%
% DESCRIPTION
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : MOLE grid object with m (number of cells, at least
%                       2*k + 1), dx (step size), and valid
%            errorObj : (optional) MOLE_errors object that records errors.
%                       A new MOLE_errors object is used when omitted.
%
% L takes the left boundary value, the m cell-center values, and the right
% boundary value, and returns the second derivative at the same m+2 points.
% The first and last rows are zero: the Laplacian is not computed at the
% boundary points. Boundary conditions are added to those rows separately.
%
% L is the nonperiodic divergence times the nonperiodic gradient, L = D*G,
% where G is m+1 by m+2 and D is m+2 by m+1.
%
% SYNTAX
% L = lapNonPeriodic(k, grid)
% L = lapNonPeriodic(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
                           'lapNonPeriodic', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf(['Order of accuracy k must be 2, 4, 6, or 8' ...
         ' but k: %s was given.'], mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'lapNonPeriodic', ...
                           true, params);
    end

    % Check the Laplacian minimum, 2*k + 1 cells, here. Otherwise a short
    % grid would be reported as a divergence error by divNonPeriodic.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', ...
                num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', ...
                           'lapNonPeriodic', true, params);
    end

    % G takes the boundary and cell-center values to the m+1 faces, and D
    % brings them back to the boundary and cell-center points, so D*G is
    % the second derivative. D's zero boundary rows make L's zero too.
    D = divNonPeriodic(k, grid, errorObj);
    G = gradNonPeriodic(k, grid, errorObj);
    L = D*G;
end
