function D = divNonPeriodic(k, grid, errorObj)
% PURPOSE
% Returns a grid.m+2 by grid.m+1 one-dimensional mimetic divergence operator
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
% D takes the vector field at the m+1 cell faces and returns m+2 values:
% the left boundary point, the m cell centers, and the right boundary point.
% This is the same ordering gradNonPeriodic takes as input. The first and
% last rows are zero because the divergence is not computed at the boundary
% points.
%
% SYNTAX
% D = divNonPeriodic(k, grid)
% D = divNonPeriodic(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'divNonPeriodic', true);
    end

    % Check the order of accuracy: only k = 2, 4, 6, and 8 are implemented.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf(['Order of accuracy k must be 2, 4, 6, or 8' ...
         ' but k: %s was given.'], mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'divNonPeriodic', true, params);
    end
    % Check the number of cells: the divergence needs at least 2*k + 1 cells.
    if grid.m < 2*k + 1
        params = sprintf('grid.m and k must meet m >= %s for k = %s', ...
                num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS', 'divNonPeriodic', true, params);
    end
    m = grid.m;
    dx = grid.dx;
    D = sparse(m+2, m+1);

    % Rows 1 and m+2 (the boundary points) stay zero. For each order, A holds
    % the coefficients for the k/2 - 1 rows after row 1, the cell centers
    % next to the left boundary, where a centered difference would need
    % values outside the domain; k = 2 needs none. The k/2 - 1 rows before
    % row m+2 use -rot90(A, 2) (-fliplr(A) when A is one row): A turned left
    % to right and top to bottom, with the sign changed because reversing
    % the direction of x changes the sign of the derivative. The for loop
    % fills the rows in between with the centered difference. All
    % coefficients are for dx = 1.
    switch k
        case 2
            for i = 2:m+1
               D(i, i-1:i) = [-1 1];
            end

        case 4
            A = [-11/12 17/24 3/8 -5/24 1/24];
            D(2, 1:5) = A;
            D(m+1, m-3:end) = -fliplr(A);
            for i = 3:m
               D(i, i-2:i+1) = [1/24 -9/8 9/8 -1/24];
            end

        case 6
            A = [-1627/1920  211/640  59/48  -235/192 91/128 -443/1920 31/960; ...
                    31/960  -687/640 129/128   19/192 -3/32    21/640  -3/640];
            D(2:3, 1:7) = A;
            D(m:m+1, m-5:end) = -rot90(A,2);
            for i = 4:m-1
                D(i, i-3:i+2) = [-3/640 25/384 -75/64 75/64 -25/384 3/640];
            end

        case 8
            A = [-1423/1792     -491/7168   7753/3072 -18509/5120  3535/1024 -2279/1024  953/1024 -1637/7168  2689/107520; ...
                  2689/107520 -36527/35840  4259/5120   6497/15360 -475/1024  1541/5120 -639/5120  1087/35840  -59/17920; ...
                   -59/17920    1175/21504 -1165/1024   1135/1024    25/3072  -251/5120   25/1024   -45/7168     5/7168];
            D(2:4, 1:9) = A;
            D(m-1:m+1, m-7:end) = -rot90(A,2);
            for i = 5:m-2
                D(i, i-4:i+3) = [5/7168 -49/5120 245/3072 -1225/1024 1225/1024 -245/3072 49/5120 -5/7168];
            end
    end
    % Divide by dx to scale the coefficients to the grid's step size.
    D = (1/dx).*D;
end
