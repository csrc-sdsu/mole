function D = div2D(k, grid, errorObj)
% PURPOSE
% Construct a two-dimensional mimetic divergence on a uniform Cartesian grid.
%
% SYNTAX
% D = div2D(k, grid)
% D = div2D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Two-dimensional MOLE grid from validateGrid with m, n, dx, dy,
%            and logical grid.bc.isPeriodic flags for the x and y axes.
% errorObj : Optional MOLE_errors object that records errors. A new
%            MOLE_errors object is used when omitted.
%
% Each axis needs at least 2*k + 1 cells. The operator acts on the face
% values [Ux(:); Uy(:)] of a vector field, x-face values first, with x along
% the first array dimension. Ux has size [m+~px, n] and Uy has size
% [m, n+~py], where px and py are the periodic flags. These are the same
% arrays grad2D returns. On a periodic axis the faces at the two ends are
% the same face, so it is stored once.
%
% D returns the divergence dUx/dx + dUy/dy at the cell centers as an array
% of size [m+2*~px, n+2*~py], the same size grad2D takes as input. On a
% nonperiodic axis this includes the two boundary values, whose rows of D
% are zero.
%
% The one-dimensional operators are built by div from a small 1D grid for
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
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'div2D', true, ...
                           'div2D expects k, grid, and an optional error object.');
    end
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'div2D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 2
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'div2D', true, ...
                           'div2D requires a 2-dimensional grid.');
    end
    if numel(grid.bc.isPeriodic) ~= 2
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'div2D', true, ...
                           'Two periodic flags are required, one for each axis.');
    end
    % The periodic flags must be logical; numeric 0/1 values are rejected
    % even when there are two of them.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'div2D', true);
    end
    % Build a 1D grid for each axis so div can build its 1D operator. div
    % reads the number of cells from m and the step size from dx, so the
    % y-axis values are stored in those fields.
    xGrid = struct('dim', 1, 'valid', grid.valid, ...
                   'topology', grid.topology, 'm', grid.m, 'dx', grid.dx, ...
                   'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    yGrid = xGrid;
    yGrid.m = grid.n;
    yGrid.dx = grid.dy;
    yGrid.bc.isPeriodic = grid.bc.isPeriodic(2);

    % 1D divergences along x and y. div also checks k and the number of
    % cells on each axis.
    Dx = div(k, xGrid, errorObj);
    Dy = div(k, yGrid, errorObj);

    % Clear temporary grids from memory
    clear xGrid
    clear yGrid;

    % Im (m+2 by m) puts the m cell-center values of a nonperiodic x-axis in
    % rows 2 to m+1 and leaves rows 1 and m+2, the two boundary values,
    % zero. A periodic x-axis has no boundary values, so Im is the identity.
    % In does the same for the y-axis. Im is the transpose of the Im used
    % in grad2D.
    if grid.bc.isPeriodic(1)
        Im = speye(grid.m);
    else
        Im = sparse(2:grid.m+1, 1:grid.m, ones(1, grid.m), grid.m+2, grid.m);
    end
    if grid.bc.isPeriodic(2)
        In = speye(grid.n);
    else
        In = sparse(2:grid.n+1, 1:grid.n, ones(1, grid.n), grid.n+2, grid.n);
    end

    % For column-major data, kron(B, A) applies A along x and B along y.
    % Sx = kron(In, Dx) applies Dx to each column of Ux (each line along x)
    % and places the result in the columns at the y cell centers.
    % Sy = kron(Dy, Im) applies Dy to each row of Uy (each line along y) and
    % places the result in the rows at the x cell centers. With Sx and Sy
    % side by side, D*[Ux(:); Uy(:)] = Sx*Ux(:) + Sy*Uy(:), which adds both
    % contributions at every cell center.
    Sx = kron(In, Dx);
    Sy = kron(Dy, Im);

    D = [Sx Sy];
end
