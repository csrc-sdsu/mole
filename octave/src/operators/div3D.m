function D = div3D(k, grid, errorObj)
% PURPOSE
% Construct a three-dimensional mimetic divergence on a uniform Cartesian grid
%
% SYNTAX
% D = div3D(k, grid)
% D = div3D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Validated three-dimensional MOLE grid with m, n, o, dx, dy,
%            dz, and three logical grid.bc.isPeriodic flags for x, y, z.
% errorObj : Optional MOLE_errors object receiving construction errors.
%
% Each axis requires at least 2*k + 1 cells. The sparse operator acts on the
% face values [Ux(:); Uy(:); Uz(:)], with x along the first array dimension,
% y along the second, and z along the third. Their array sizes are
% [m+~px,n,o], [m,n+~py,o], and [m,n,o+~pz], where px, py, pz are the flags;
% periodic faces are represented once.
%
% D returns center values for an array of size
% [m + 2*~px, n + 2*~py, o + 2*~pz]. Nonperiodic axes include their two
% boundary values, whose rows are zero.
% One-dimensional operators are constructed through div using metadata
% only; coordinate arrays are neither copied nor regenerated.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 3
        errorObj = MOLE_errors();
    end
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'div3D', true, ...
                           'div3D expects k, grid, and an optional error object.');
    end
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'div3D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'div3D', true, ...
                           'div3D requires a three-dimensional grid.');
    end
    % Check the flag count for is peridic before indexing any individual axis.
    if numel(grid.bc.isPeriodic) ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'div3D', true, ...
                           'Three periodic flags are required, one for each axis.');
    end
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'div3D', true);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;
    % Create a 1D strucuture in order to reusue and apply divergence operator
    % across 1D dimension
    xGrid = struct('dim', 1, 'valid', grid.valid, ...
                   'topology', grid.topology, 'm', m, 'dx', grid.dx, ...
                   'bc', struct('isPeriodic', grid.bc.isPeriodic(1)));
    yGrid = xGrid;
    yGrid.m = n;
    yGrid.dx = grid.dy;
    yGrid.bc.isPeriodic = grid.bc.isPeriodic(2);
    zGrid = xGrid;
    zGrid.m = o;
    zGrid.dx = grid.dz;
    zGrid.bc.isPeriodic = grid.bc.isPeriodic(3);

    % reuse the exisiting parameters and call divergence operator across each dimension
    Dx = div(k, xGrid, errorObj);
    Dy = div(k, yGrid, errorObj);
    Dz = div(k, zGrid, errorObj);

    % Clear temporary temporary structures from memory
    clear xGrid;
    clear yGrid;
    clear zGrid;
    % Embed transverse interior values into the output center layout.
    % A nonperiodic axis places its interior centers in rows 2..end-1,
    % leaving zero rows at the boundary values; periodic axes have none.
    if grid.bc.isPeriodic(1)
        Im = speye(m);
    else
        Im = sparse(2:m+1, 1:m, ones(1, m), m+2, m);
    end
    if grid.bc.isPeriodic(2)
        In = speye(n);
    else
        In = sparse(2:n+1, 1:n, ones(1, n), n+2, n);
    end
    if grid.bc.isPeriodic(3)
        Io = speye(o);
    else
        Io = sparse(2:o+1, 1:o, ones(1, o), o+2, o);
    end

    % For column-major data, kron(C, kron(B, A)) applies A along x, B along
    % y, and C along z. Each block differentiates one face family and embeds
    % the other two axes; side by side, the blocks sum at every center.
    Sx = kron(kron(Io, In), Dx);
    Sy = kron(kron(Io, Dy), Im);
    Sz = kron(kron(Dz, In), Im);

    D = [Sx Sy Sz];
end
