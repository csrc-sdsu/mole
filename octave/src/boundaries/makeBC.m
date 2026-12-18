function bcObj = makeBC(grid, errorObj)
% PURPOSE
% This function builds a boundary condition object from a validated grid.
% The object holds only the grid values that the boundary condition
% functions read, so addScalarBC, addScalarBClhs, and addScalarBCrhs can be
% called with it on 1D, 2D, and 3D grids.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where grid.bc.dc holds a0 and grid.bc.nc holds b0, one value per side.
% The sides are ordered [left; right] in 1D, [left; right; bottom; top] in
% 2D, and [left; right; bottom; top; front; back] in 3D, so side s lies on
% axis ceil(s/2).
%
% validateGrid sets grid.bc.isPeriodic to true for an axis when the
% coefficients of both of its sides are all zero. A periodic axis has no
% boundary, so nothing is added on its sides. On a nonperiodic axis each
% side needs a0 or b0 to be nonzero: a side with a0 = b0 = 0 gives no
% condition, and makeBC reports it.
%
% bcObj holds dim, valid, m, and dx, with n and dy in 2D and 3D and o and
% dz in 3D, copied from the grid fields of the same names, and dc, nc, and
% isPeriodic, copied from grid.bc. The coordinate arrays and the other grid
% fields are not copied.
%
% Parameters:
% output
%     bcObj : Boundary condition object (struct) with the fields above
%
% input
%      grid : MOLE grid object from validateGrid with dim, valid, m, dx
%             (and n, dy, o, dz as dim requires), bc.dc, bc.nc, and
%             bc.isPeriodic. grid.bc.dc holds a0 and grid.bc.nc holds b0
%             ((2*dim)x1 vectors in the side order above).
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% bcObj = makeBC(grid)
% bcObj = makeBC(grid, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 2
        errorObj = MOLE_errors();
    end

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'makeBC', true);
    end

    dim = grid.dim;
    numSides = 2*dim;

    % Require exactly one coefficient per side, so the sides can be
    % checked below without an index error. The boundary condition
    % functions rely on this check and do not repeat it.
    if ~isequal(size(grid.bc.dc), [numSides 1])
        params = sprintf('grid.bc.dc needs to be a %dx1 vector', numSides);
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'makeBC', true, params);
    end
    if ~isequal(size(grid.bc.nc), [numSides 1])
        params = sprintf('grid.bc.nc needs to be a %dx1 vector', numSides);
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'makeBC', true, params);
    end

    % A side with a0 = b0 = 0 on a nonperiodic axis gives no condition:
    % addScalarBClhs would give its matrix no entries. Side s lies on axis
    % ceil(s/2). The sides of a periodic axis are not boundaries, so they
    % are skipped.
    sideNames = {'left', 'right', 'bottom', 'top', 'front', 'back'};
    for s = 1:numSides
        if ~grid.bc.isPeriodic(ceil(s/2)) && grid.bc.dc(s) == 0 && grid.bc.nc(s) == 0
            params = sprintf('side %d (%s) has dc = 0 and nc = 0', s, sideNames{s});
            errorObj.log_error('MOLE_ERR_BC_INCOMPLETE_SIDE', 'makeBC', true, params);
        end
    end

    % Copy the grid values that the boundary condition functions read.
    bcObj = struct('dim', dim, 'valid', grid.valid, 'm', grid.m, 'dx', grid.dx);
    if dim >= 2
        bcObj.n = grid.n;
        bcObj.dy = grid.dy;
    end
    if dim == 3
        bcObj.o = grid.o;
        bcObj.dz = grid.dz;
    end
    bcObj.dc = grid.bc.dc;
    bcObj.nc = grid.bc.nc;
    bcObj.isPeriodic = grid.bc.isPeriodic;
end
