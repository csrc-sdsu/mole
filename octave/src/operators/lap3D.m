function L = lap3D(k, grid, errorObj)
% PURPOSE
% Construct a three-dimensional mimetic Laplacian on a uniform Cartesian grid.
%
% SYNTAX
% L = lap3D(k, grid)
% L = lap3D(k, grid, errorObj)
%
% DESCRIPTION
%        k : Order of accuracy: 2, 4, 6, or 8.
%     grid : Three-dimensional MOLE grid from validateGrid with m, n, o, dx,
%            dy, dz, and three logical grid.bc.isPeriodic flags for x, y, z.
% errorObj : Optional MOLE_errors object that records errors. A new
%            MOLE_errors object is used when omitted.
%
% Each axis needs at least 2*k + 1 cells. The sparse operator acts on U(:),
% where U holds the scalar field with x along the first array dimension, y
% along the second, and z along the third. A periodic axis has only its
% cell centers; a nonperiodic axis also has its two boundary values. U
% therefore has size [m + 2*~px, n + 2*~py, o + 2*~pz], where px, py, pz
% are the periodic flags. This is the same array grad3D takes.
%
% L returns d2U/dx2 + d2U/dy2 + d2U/dz2 at the same points, so L*U(:) is an
% array of the same size as U. The rows of L for points on a nonperiodic
% boundary, including edges and corners, are zero. Boundary conditions are
% added to those rows separately.
%
% L is the divergence of the gradient, L = D*G, built from grad3D and
% div3D. Curvilinear grids are not supported.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 3
        errorObj = MOLE_errors();
    end
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'lap3D', true, ...
                           ['lap3D expects k, grid, and an optional ' ...
                            'error object.']);
    end
    % Check the grid before the cell-count
    % check below reads grid.n and grid.o.
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'lap3D', true);
    end
    if ~isscalar(grid.dim) || grid.dim ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'lap3D', true, ...
                           'lap3D requires a three-dimensional grid.');
    end
    if numel(grid.bc.isPeriodic) ~= 3
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'lap3D', ...
                           true, ...
                           ['Three periodic flags are required, one for ' ...
                            'each axis.']);
    end
    % The periodic flags must be logical; numeric 0 or 1 values are rejected
    % even when there are three of them.
    if ~islogical(grid.bc.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'lap3D', true);
    end
    % Check k before the cell count, so an invalid k is reported as such.
    if k < 2 || mod(k, 2) ~= 0 || k > 8
        params = sprintf(['Order of accuracy k must be 2, 4, 6, or 8 but ' ...
                          'k: %s was given.'], mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'lap3D', true, ...
                           params);
    end
    % Each axis needs 2*k + 1 cells, the same as the divergence. Checking
    % here reports a Laplacian error instead of the divergence error that
    % div3D would give.
    if grid.m < 2*k + 1 || grid.n < 2*k + 1 || grid.o < 2*k + 1
        params = sprintf(['grid.m = %s, grid.n = %s, and grid.o = %s ' ...
            'must all be ' ...
                          'at least %s for k = %s'], mat2str(grid.m), ...
                          mat2str(grid.n), ...
                         mat2str(grid.o), num2str(2*k + 1), mat2str(k));
        errorObj.log_error('MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS', 'lap3D', ...
                           true, params);
    end

    % G takes U to the x-, y-, and z-faces, and D brings the result back to
    % the points of U, so D*G adds the second derivatives along x, y, and z.
    % Any error is recorded in the same errorObj.
    G = grad3D(k, grid, errorObj);
    D = div3D(k, grid, errorObj);
    L = D*G;
end
