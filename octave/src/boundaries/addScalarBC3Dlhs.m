function [Abcl,Abcr,Abcb,Abct,Abcf,Abcz] = addScalarBC3Dlhs(k, grid, errorObj)
% PURPOSE
% This function uses geometry and boundary type conditions to create
% modifications of matrix A associated to each of the boundary faces.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where grid.bc.dc holds a0 and grid.bc.nc holds b0. Each nonperiodic axis
% is handled by addScalarBC1Dlhs on a 1D grid made from that axis. The 1D
% result is then repeated along the other two axes with kron.
%
% The matrices act on U(:), where U has size
% [m + 2*~px, n + 2*~py, o + 2*~pz] with x along the first array dimension,
% y along the second and z along the third, and px, py and pz are
% grid.bc.isPeriodic(1), grid.bc.isPeriodic(2) and grid.bc.isPeriodic(3).
% This is the array lap3D acts on. A periodic axis has only its cell
% centers; a nonperiodic axis also has its two boundary values.
%
% Points shared by two or three faces (edges and corners) are set by one
% face only, so that no row is set twice. Abcf and Abcz are nonzero in the
% rows of all the front and back boundary points, edges and corners
% included. Abcb and Abct are nonzero in the rows of the bottom and top
% boundary points at every x point and the o z cell centers, which leaves
% out the points shared with the front and back faces. Abcl and Abcr are
% nonzero in the rows of the left and right boundary points at the n y
% cell centers and the o z cell centers, which leaves out the points shared
% with any other face.
%
% Parameters:
% output
%      Abcl : Matrix coefficients associated to boundary conditions for left face
%      Abcr : Matrix coefficients associated to boundary conditions for right face
%      Abcb : Matrix coefficients associated to boundary conditions for bottom face
%      Abct : Matrix coefficients associated to boundary conditions for top face
%      Abcf : Matrix coefficients associated to boundary conditions for front face
%      Abcz : Matrix coefficients associated to boundary conditions for back face
%             Each is a sparse N by N matrix,
%             N = (m + 2*~px)*(n + 2*~py)*(o + 2*~pz), or the scalar 0 when
%             its axis is periodic.
%
% input
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, n, o, dx, dy, dz, valid, bc.dc,
%             bc.nc, and bc.isPeriodic. grid.bc.dc holds the Dirichlet
%             coefficients and grid.bc.nc the Neumann coefficients (6x1
%             vectors for left, right, bottom, top, front, back boundaries,
%             resp.). grid.bc.isPeriodic holds the periodic flags for the
%             x, y, and z axes. Each nonperiodic axis needs at least 2*k
%             cells.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [Abcl,Abcr,Abcb,Abct,Abcf,Abcz] = addScalarBC3Dlhs(k, grid)
% [Abcl,Abcr,Abcb,Abct,Abcf,Abcz] = addScalarBC3Dlhs(k, grid, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 3
        errorObj = MOLE_errors();
    end

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC3Dlhs', true);
    end

    % A 1D or 2D grid has 2 or 4 coefficients, too few for six faces.
    % Require exactly one value per face, so both get a MOLE error instead
    % of an index error.
    if ~isequal(size(grid.bc.dc), [6 1])
        params = 'grid.bc.dc needs to be a 6x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3Dlhs', true, params);
    end
    if ~isequal(size(grid.bc.nc), [6 1])
        params = 'grid.bc.nc needs to be a 6x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3Dlhs', true, params);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;

    % Check k and the cell count of each nonperiodic axis here, k first so
    % that an invalid k is reported as such. gradNonPeriodic checks them
    % too, but it sees each axis as a 1D grid with the cell count in m, so
    % it would report a short y- or z-axis as grid.m. A periodic axis builds
    % no boundary rows, so it is not checked.
    if ~all(grid.bc.isPeriodic)
        if k < 2 || mod(k, 2) ~= 0 || k > 8
            params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
            errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'BC3Dlhs', true, params);
        end
        axisCells = [m n o];
        axisNames = 'mno';
        for a = 1:numel(axisCells)
            if ~grid.bc.isPeriodic(a) && axisCells(a) < 2*k
                params = sprintf('grid.%s and k must meet %s >= %s for k = %s', ...
                                 axisNames(a), axisNames(a), num2str(2*k), mat2str(k));
                errorObj.log_error('MOLE_ERR_OP_INSUFFICIENT_CELLS', 'BC3Dlhs', true, params);
            end
        end
    end

    Abcl = 0; Abcr = 0; Abcb = 0; Abct = 0; Abcf = 0; Abcz = 0; % periodic case

    % Only a nonperiodic axis has boundary rows. For column-major U(:),
    % kron(kron(R, Q), P) applies P along x, Q along y and R along z.

    % 3D boundary operator
    if ~grid.bc.isPeriodic(1)
        % 1D operator for the x-axis with the left and right coefficients
        [Abcl0,Abcr0] = addScalarBC1Dlhs(k, localAxisGrid(grid, m, grid.dx, 1:2), errorObj);
        % In and Io pick the y and z points that take the left and right
        % conditions: only the cell centers, since the end points of a
        % nonperiodic y- or z-axis are left to the other faces.
        In = localAxisIdentity(n, grid.bc.isPeriodic(2), true);
        Io = localAxisIdentity(o, grid.bc.isPeriodic(3), true);
        % left and right faces
        Abcl = kron(kron(Io, In), Abcl0);
        Abcr = kron(kron(Io, In), Abcr0);
    end

    if ~grid.bc.isPeriodic(2)
        % 1D operator for the y-axis with the bottom and top coefficients
        [Abcb0,Abct0] = addScalarBC1Dlhs(k, localAxisGrid(grid, n, grid.dy, 3:4), errorObj);
        % Im keeps every x point, the end points of a nonperiodic x-axis
        % included. Io keeps only the z cell centers, since the end points
        % of a nonperiodic z-axis are left to the front and back faces.
        Im = localAxisIdentity(m, grid.bc.isPeriodic(1), false);
        Io = localAxisIdentity(o, grid.bc.isPeriodic(3), true);
        % bottom and top faces
        Abcb = kron(kron(Io, Abcb0), Im);
        Abct = kron(kron(Io, Abct0), Im);
    end

    if ~grid.bc.isPeriodic(3)
        % 1D operator for the z-axis with the front and back coefficients
        [Abcf0,Abcz0] = addScalarBC1Dlhs(k, localAxisGrid(grid, o, grid.dz, 5:6), errorObj);
        % Im and In keep every x and y point, edges and corners included.
        Im = localAxisIdentity(m, grid.bc.isPeriodic(1), false);
        In = localAxisIdentity(n, grid.bc.isPeriodic(2), false);
        % front and back faces
        Abcf = kron(kron(Abcf0, In), Im);
        Abcz = kron(kron(Abcz0, In), Im);
    end
end

function I = localAxisIdentity(numCells, periodic, dropEnds)
% Sparse identity over the points of one axis: its numCells cell centers
% when the axis is periodic, or those and its two boundary points when it
% is not. With dropEnds true, the entries of the two boundary points are
% zeroed, so the face being built leaves those points to another face.
    if periodic
        I = speye(numCells);
    else
        I = speye(numCells+2);
        if dropEnds
            I(1, 1) = 0;
            I(end, end) = 0;
        end
    end
end

function axisGrid = localAxisGrid(grid, numCells, step, sides)
% 1D grid for one axis. addScalarBC1Dlhs reads the cell count from m, the
% step size from dx, and the coefficients of the two sides from bc.dc and
% bc.nc, so sides selects that axis's pair of entries of grid.bc.
    axisGrid = struct('valid', grid.valid, 'm', numCells, 'dx', step, ...
                      'bc', struct('dc', grid.bc.dc(sides), 'nc', grid.bc.nc(sides)));
end
