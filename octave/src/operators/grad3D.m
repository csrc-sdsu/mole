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
%     grid : Three-dimensional MOLE grid from validateGrid with m, n, o, dx,
%            dy, dz, and three logical grid.bc.isPeriodic flags for x, y, z.
% errorObj : Optional MOLE_errors object that records errors. A new
%            MOLE_errors object is used when omitted.
%
% Each axis needs at least 2*k cells. The sparse operator acts on U(:),
% where U holds the scalar field with x along the first array dimension, y
% along the second, and z along the third. A periodic axis has only its
% cell centers; a nonperiodic axis also has its two boundary values. U
% therefore has size [m + 2*~px, n + 2*~py, o + 2*~pz], where px, py, pz
% are the periodic flags.
%
% G returns all x-derivatives at the x-faces, then all y-derivatives at the
% y-faces, then all z-derivatives at the z-faces. Their array sizes are
% [m+~px, n, o], [m, n+~py, o], and [m, n, o+~pz]. On a periodic axis the
% faces at the two ends are the same face, so it is stored once.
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
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'grad3D', true, ...
                           'grad3D expects k, grid, and an optional error object.');
    end
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'grad3D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'grad3D', true, ...
                           'grad3D requires a three-dimensional grid.');
    end
    % Check the flag count before indexing any individual axis.
    if numel(grid.bc.isPeriodic) ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'grad3D', true, ...
                           'Three periodic flags are required, one for each axis.');
    end
    % The periodic flags must be logical; numeric 0/1 values are rejected
    % even when there are three of them.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'grad3D', true);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;
    % Build a 1D grid for each axis so grad can build its 1D operator. grad
    % reads the number of cells from m and the step size from dx, so the y-
    % and z-axis values are stored in those fields.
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

    % 1D gradients along x, y, and z. grad also checks k and the number of
    % cells on each axis.
    Gx = grad(k, xGrid, errorObj);
    Gy = grad(k, yGrid, errorObj);
    Gz = grad(k, zGrid, errorObj);

    % Clear temporary grids from memory
    clear xGrid;
    clear yGrid;
    clear zGrid;

    % Im (m by m+2) keeps the m cell-center values of a nonperiodic x-axis
    % and drops its two boundary values. A periodic x-axis has no boundary
    % values, so Im is the identity. In and Io do the same for the y- and
    % z-axes.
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

    % For column-major U(:), kron(C, kron(B, A)) applies A along x, B along
    % y, and C along z. Sx takes the x-derivative with Gx and keeps only the
    % y and z cell centers; Sy and Sz do the same for y and z. G stacks the
    % x-, y-, and z-derivatives in that order.
    Sx = kron(kron(Io, In), Gx);
    Sy = kron(kron(Io, Gy), Im);
    Sz = kron(kron(Gz, In), Im);
    G = [Sx; Sy; Sz];
end
