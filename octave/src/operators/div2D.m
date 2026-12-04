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
%     grid : Validated two-dimensional MOLE grid with m, n, dx, dy, and
%            logical grid.bc.isPeriodic flags for the x and y axes.
% errorObj : Optional MOLE_errors object receiving construction errors.
%
% Each axis requires at least 2*k + 1 cells. The operator acts on the face
% values [Ux(:); Uy(:)], x-face values first, with x varying along the first
% array dimension. Ux has size [m+~px, n] and Uy has size [m, n+~py], where
% px and py are the periodic flags; periodic faces are represented once.
% D returns center values for an array of size [m+2*~px, n+2*~py]:
% nonperiodic axes include their two boundary values, whose rows are zero.
%
% The one-dimensional operators are constructed through div using small
% axis grids. Coordinate arrays are not copied or regenerated.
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
    % Numeric 0/1 flags have the right count but are not logical periodic flags.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'div2D', true);
    end
    % Build a 1D grid for both the x and y dimension to apply divergence operator
    xGrid = struct('dim', 1, 'valid', grid.valid, ...
                   'topology', grid.topology, 'm', grid.m, 'dx', grid.dx, ...
                   'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    yGrid = xGrid;
    yGrid.m = grid.n;
    yGrid.dx = grid.dy;
    yGrid.bc.isPeriodic = grid.bc.isPeriodic(2);

    % Reuse the 1D stencils, order checks, and cell-count checks per axis.
    Dx = div(k, xGrid, errorObj);
    Dy = div(k, yGrid, errorObj);

    % Clear temporary grids from memory
    clear xGrid
    clear yGrid;

    % Map each transverse axis's interior values into the output center
    % layout. A nonperiodic axis embeds its m interior centers in rows 2..m+1
    % of the m+2 layout, leaving zero rows at the two boundary values.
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
    % Sx differentiates the x-face values and Sy the y-face values; placing
    % them side by side sums both contributions at every center.
    Sx = kron(In, Dx);
    Sy = kron(Dy, Im);

    D = [Sx Sy];
end
