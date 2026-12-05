function G = gradPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m by grid.m one-dimensional mimetic gradient operator
% when the boundary condition is periodic.
%
% DESCRIPTION
% Parameters:
%                k    : Order of accuracy: 2, 4, 6, or 8
%                grid : Grid object with attributes m (number of cells, at
%                       least 2*k), dx (step size), and valid
%            errorObj : (optional) MOLE_errors object that records errors.
%                       A new MOLE_errors object is used when omitted.
%
% On a periodic grid the faces at the two ends of the domain are the same
% face, so there are m faces and m cell centers. G takes the m cell-center
% values and returns the derivative at the m faces. Row i is the derivative
% at face i, which lies between cell centers i-1 and i (cell center 0 is
% cell center m). Every row has the same coefficients as the row above,
% shifted one column to the right, so G is a circulant matrix.
%
% SYNTAX
% G = gradPeriodic(k, grid)
% G = gradPeriodic(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'gradPeriodic', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'gradPeriodic', true, params);

    end
    % Check the number of cells: the gradient needs at least 2*k cells.
    if grid.m < 2*k
        params = sprintf('grid.m and k must meet m >= %s for k = %s',num2str(2*k), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INSUFFICIENT_CELLS', 'gradPeriodic', true, params);
    end
    m = grid.m;
    dx = grid.dx;
    % Construct the circulant matrix. V holds the coefficients that every
    % row uses, and idx(i, j) is the position in V of the coefficient that
    % goes in G(i, j).
    V = sparse(1, m); % coefficients shared by all rows, for dx = 1
    idx = repmat(-1,m, m); % position in V for each entry of G
    % The next three lines give idx(i, j) = mod(i - j + 1, m) + 1, so moving
    % one row down and one column right gives the same position in V.
    idx(:,1) = 1:m;
    idx = cumsum(idx, 2);
    idx = rem(idx+m, m) + 1;

    % Coefficients of the centered difference for each order, for dx = 1.
    % In row i, V(2) multiplies cell center i and V(3) multiplies cell
    % center i-1, the two centers next to face i. V(1) multiplies center
    % i+1, V(4) center i-2, V(5) center i-3, and so on. V(end) and V(end-1)
    % wrap around to centers i+2 and i+3.
    switch k
        case 2
            V(2:3) = [1, -1];

        case 4
            V(1:4) = [-1/24, 9/8, -9/8, 1/24];

        case 6
            V(1:5) = [-25/384, 75/64, -75/64, 25/384, -3/640]; V(end) = 3/640;

        case 8
            V(1:6) = [-245/3072, 1225/1024, -1225/1024, 245/3072, -49/5120, 5/7168]; V(end-1) = -5/7168; V(end) = 49/5120;
    end

    % Fill G with the coefficients of V, then divide by dx.
    G = V(idx);
    G = (1/dx).*G;
end
