function G = grad2D(k, grid, errorObj)
% PURPOSE
% Construct a two-dimensional mimetic gradient on a uniform Cartesian grid.
%
% SYNTAX
% G = grad2D(k, grid)
% G = grad2D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Two-dimensional MOLE grid from validateGrid with m, n, dx, dy,
%            and logical grid.bc.isPeriodic flags for the x and y axes.
% errorObj : Optional MOLE_errors object that records errors. A new
%            MOLE_errors object is used when omitted.
%
% Each axis needs at least 2*k cells. The operator acts on U(:), where U
% holds the scalar field with x along the first array dimension. A
% periodic axis has only its cell centers; a nonperiodic axis also has its
% two boundary values. U therefore has size [m + 2*~px, n + 2*~py], where
% px and py are the periodic flags.
%
% G returns the x-derivatives at the x-faces, followed by the y-derivatives
% at the y-faces. Their array sizes are [m+~px, n] and [m, n+~py]. On a
% periodic axis the faces at the two ends are the same face, so it is
% stored once.
%
% The one-dimensional operators are built by grad from a small 1D grid for
% each axis. The grid's coordinate arrays are not copied or regenerated.
% Curvilinear grids are not supported.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 3
        errorObj = MOLE_errors();
    end
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'grad2D', true, ...
                           'grad2D expects k, grid, and an optional error object.');
    end
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'grad2D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 2
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'grad2D', true, ...
                           'grad2D requires a 2-dimensional grid.');
    end
    if numel(grid.bc.isPeriodic) ~= 2
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'grad2D', true, ...
                           'Two periodic flags are required, one for each axis.');
    end
    % The periodic flags must be logical; numeric 0/1 values are rejected
    % even when there are two of them.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'grad2D', true);
    end
    % Build a 1D grid for each axis so grad can build its 1D operator. grad
    % reads the number of cells from m and the step size from dx, so the
    % y-axis values are stored in those fields.
    xGrid = struct('dim', 1, 'valid', grid.valid, ...
                   'topology', grid.topology, 'm', grid.m, 'dx', grid.dx, ...
                   'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    yGrid = xGrid;
    yGrid.m = grid.n;
    yGrid.dx = grid.dy;
    yGrid.bc.isPeriodic = grid.bc.isPeriodic(2);

    % 1D gradients along x and y. grad also checks k and the number of cells
    % on each axis.
    Gx = grad(k, xGrid, errorObj);
    Gy = grad(k, yGrid, errorObj);
    
    % Clear temporary grids from memory
    clear xGrid
    clear yGrid;

    % Im (m by m+2) keeps the m cell-center values of a nonperiodic x-axis
    % and drops its two boundary values. A periodic x-axis has no boundary
    % values, so Im is the identity. In does the same for the y-axis.
    if grid.bc.isPeriodic(1)
        Im = speye(grid.m);
    else
        Im = sparse(1:grid.m, 2:grid.m+1, ones(1, grid.m), grid.m, grid.m+2);
    end
    if grid.bc.isPeriodic(2)
        In = speye(grid.n);
    else
        In = sparse(1:grid.n, 2:grid.n+1, ones(1, grid.n), grid.n, grid.n+2);
    end

    % For column-major U(:), kron(B, A) applies A along x and B along y.
    % kron(In, Gx) applies Gx to each column of U (each line along x) and
    % keeps only the columns at the y cell centers. kron(Gy, Im) applies Gy
    % to each row of U (each line along y) and keeps only the rows at the x
    % cell centers. G stacks the x-derivatives on top of the y-derivatives.
    G = [kron(In, Gx); kron(Gy, Im)];
end
