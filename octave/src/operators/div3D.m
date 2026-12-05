function D = div3D(k, grid, errorObj)
% PURPOSE
% Construct a three-dimensional mimetic divergence on a uniform Cartesian grid.
%
% SYNTAX
% D = div3D(k, grid)
% D = div3D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Three-dimensional MOLE grid from validateGrid with m, n, o, dx,
%            dy, dz, and three logical grid.bc.isPeriodic flags for x, y, z.
% errorObj : Optional MOLE_errors object that records errors. A new
%            MOLE_errors object is used when omitted.
%
% Each axis needs at least 2*k + 1 cells. The sparse operator acts on the
% face values [Ux(:); Uy(:); Uz(:)] of a vector field, with x along the
% first array dimension, y along the second, and z along the third. Their
% array sizes are [m+~px, n, o], [m, n+~py, o], and [m, n, o+~pz], where
% px, py, pz are the periodic flags. These are the same arrays grad3D
% returns. On a periodic axis the faces at the two ends are the same face,
% so it is stored once.
%
% D returns the divergence dUx/dx + dUy/dy + dUz/dz at the cell centers as
% an array of size [m + 2*~px, n + 2*~py, o + 2*~pz], the same size grad3D
% takes as input. On a nonperiodic axis this includes the two boundary
% values, whose rows of D are zero.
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
    % Check the flag count before indexing any individual axis.
    if numel(grid.bc.isPeriodic) ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'div3D', true, ...
                           'Three periodic flags are required, one for each axis.');
    end
    % The periodic flags must be logical; numeric 0/1 values are rejected
    % even when there are three of them.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'div3D', true);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;
    % Build a 1D grid for each axis so div can build its 1D operator. div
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

    % 1D divergences along x, y, and z. div also checks k and the number of
    % cells on each axis.
    Dx = div(k, xGrid, errorObj);
    Dy = div(k, yGrid, errorObj);
    Dz = div(k, zGrid, errorObj);

    % Clear temporary grids from memory
    clear xGrid;
    clear yGrid;
    clear zGrid;
    % Im (m+2 by m) puts the m cell-center values of a nonperiodic x-axis in
    % rows 2 to m+1 and leaves rows 1 and m+2, the two boundary values,
    % zero. A periodic x-axis has no boundary values, so Im is the identity.
    % In and Io do the same for the y- and z-axes. Im is the transpose of
    % the Im used in grad3D.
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
    % y, and C along z. Sx applies Dx along x and places the result at the
    % y and z cell centers; Sy and Sz do the same for y and z. With Sx, Sy,
    % and Sz side by side, D adds the three contributions at every cell
    % center.
    Sx = kron(kron(Io, In), Dx);
    Sy = kron(kron(Io, Dy), Im);
    Sz = kron(kron(Dz, In), Im);

    D = [Sx Sy Sz];
end
