function G = grad3D(k, grid, errorObj)
% PURPOSE
% Construct a three-dimensional mimetic gradient on a uniform Cartesian grid.
%
% SYNTAX
% G = grad3D(k, grid)
% G = grad3D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Validated three-dimensional MOLE grid with m, n, o, dx, dy,
%            dz, and three logical grid.bc.isPeriodic flags for x, y, z.
% errorObj : Optional MOLE_errors object receiving construction errors.
%
% Each axis requires at least 2*k cells. The sparse operator acts on U(:),
% with x along the first array dimension, y along the second, and z along
% the third. Periodic axes use interior centers only; nonperiodic axes
% include the two boundary values. The input array therefore has size
% [m + 2*~px, n + 2*~py, o + 2*~pz], where px, py, pz are the flags.
%
% G returns all x-face derivatives, then all y-face derivatives, then all
% z-face derivatives. Their array sizes are [m+~px,n,o], [m,n+~py,o], and
% [m,n,o+~pz], respectively. Periodic faces are represented once.
% One-dimensional operators are constructed through grad using metadata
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
        errorObj.log_error('MOLE_ERR_INVALID_GRID_ARGS', 'grad3D', true, ...
                           'grad3D expects k, grid, and an optional error object.');
    end
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'grad3D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'grad3D', true, ...
                           'grad3D requires a three-dimensional grid.');
    end
    if ~strcmpi(grid.topology, 'uniform')
        errorObj.log_error('MOLE_ERR_OP_UNSUPPORTED_TOPOLOGY', 'grad3D', true);
    end
    % Check the flag count before indexing any individual axis.
    if numel(grid.bc.isPeriodic) ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'grad3D', true, ...
                           'Three periodic flags are required, one for each axis.');
    end
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'grad3D', true);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;
    % Remap each axis to the m/dx fields expected by the 1D dispatcher.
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

    % Reuse the existing stencils, order checks, and cell-count checks.
    Gx = grad(k, xGrid, errorObj);
    Gy = grad(k, yGrid, errorObj);
    Gz = grad(k, zGrid, errorObj);

    % Restrict transverse axes to interior centers, excluding boundary values.
    % Periodic axes already contain only interior values.
    if grid.bc.isPeriodic(1)
        Im = speye(m);
    else
        Im = sparse(1:m, 2:m+1, ones(1, m), m, m+2);
    end
    if grid.bc.isPeriodic(2)
        In = speye(n);
    else
        In = sparse(1:n, 2:n+1, ones(1, n), n, n+2);
    end
    if grid.bc.isPeriodic(3)
        Io = speye(o);
    else
        Io = sparse(1:o, 2:o+1, ones(1, o), o, o+2);
    end

    % Tensor factors follow z, y, x to match column-major U(:) ordering.
    Sx = localKron3(Io, In, Gx);
    Sy = localKron3(Io, Gy, Im);
    Sz = localKron3(Gz, In, Im);
    G = [Sx; Sy; Sz];
end

function S = localKron3(A, B, C)
    % Estimate compressed sparse storage: values, row indices, column pointers.
    % Associate the products to keep the smaller estimated intermediate.
    left = 2*nnz(A)*nnz(B) + size(A, 2)*size(B, 2);
    right = 2*nnz(B)*nnz(C) + size(B, 2)*size(C, 2);
    if left <= right
        S = kron(kron(A, B), C);
    else
        S = kron(A, kron(B, C));
    end
end
