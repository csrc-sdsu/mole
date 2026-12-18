function [A, b] = addScalarBC3D(A, b, k, grid, v, errorObj)
% PURPOSE
% This function assumes that the unknown u, which represents the discrete
% solution of the continuous second-order 3D PDE
%                                   L u = f,
% with continuous boundary condition
%                              a0 u + b0 du/dn = g,
% is given at the 3D cell centers and boundary face centers. Furthermore,
% all discrete calculations are performed at the 3D cell centers and boundary
% face centers.
%
% DESCRIPTION
% The function receives as input quantities associated with the discrete
% analog of the continuous problem given by the square linear system
%                                 A u = b
% where A is the discrete analog of L and b is the discrete analog of f,
% both constructed by the user without boundary conditions.
% The function output is the modified square linear system
%                                 A u = b
% where both A and b include boundary condition information.
%
% The boundary condition is always one of the following forms:
%
% For Dirichlet set: a0 not equal to zero and b0 = 0.
% For Neumann set  : a0 = 0 and b0 not equal to zero.
% For Robin set    : both a0 and b0 not equal to zero.
% For Periodic set : both a0 = 0 and b0 = 0.
%
% For periodic bc, it is assumed that not only u but also du/dn are the
% same at both ends of the domain since a second-order PDE is assumed.
% validateGrid sets grid.bc.isPeriodic(1) (x-axis) to true when the left
% and right coefficients are all zero, grid.bc.isPeriodic(2) (y-axis) when
% the bottom and top coefficients are, and grid.bc.isPeriodic(3) (z-axis)
% when the front and back coefficients are.
%
% Periodic boundary conditions can be applied along some axes and
% non-periodic to some others.
%
% grid.bc.dc and grid.bc.nc are 6x1 vectors ordered [left; right; bottom;
% top; front; back], giving a0 and b0 on each face. The front and back
% faces are the first and last z boundaries. v is a 6x1 cell array in the
% same order, giving g on each face.
%
% u is stored as U(:), where U has size [m + 2*~px, n + 2*~py, o + 2*~pz]
% with x along the first array dimension, y along the second and z along
% the third, and px, py and pz are grid.bc.isPeriodic(1),
% grid.bc.isPeriodic(2) and grid.bc.isPeriodic(3). This is the array lap3D
% acts on. A periodic axis has only its cell centers; a nonperiodic axis
% also has its two boundary values.
%
% Points shared by two or three faces (edges and corners) belong to one
% face only, so that no row is set twice. The front and back faces have
% all their edges and corners, the bottom and top faces have the edges
% they share with the left and right faces, and the left and right faces
% have one point per y and z cell center. With nx = m + 2*~px and
% ny = n + 2*~py, the number of x and y points, the components of v for a
% nonperiodic axis are:
% v{1}, v{2} (left, right): (n*o) x 1, one value per y and z cell center,
%                           with y changing fastest, then z.
% v{3}, v{4} (bottom, top): (nx*o) x 1, one value per x point and z cell
%                           center, with x changing fastest, then z.
% v{5}, v{6} (front, back): (nx*ny) x 1, one value per x and y point,
%                           with x changing fastest, then y.
% The components of a periodic axis are not used.
%
% The code assumes the following assertions:
% assert(k >= 2, 'k >= 2');
% assert(mod(k, 2) == 0, 'k % 2 = 0');
% assert(k <= 8, 'k <= 8');
% assert(grid.m >= 2*k, ['grid.m >= ' num2str(2*k) ' for k = ' num2str(k)]);
% assert(grid.n >= 2*k, ['grid.n >= ' num2str(2*k) ' for k = ' num2str(k)]);
% assert(grid.o >= 2*k, ['grid.o >= ' num2str(2*k) ' for k = ' num2str(k)]);
% The bound on grid.m applies when the x-axis is nonperiodic, the bound on
% grid.n when the y-axis is, and the bound on grid.o when the z-axis is.
% When any axis is nonperiodic, addScalarBC3Dlhs checks k and these bounds
% and reports a MOLE error when one fails.
%
% Parameters:
% output
%         A : Linear operator with boundary conditions added
%         b : Right hand side with boundary conditions added
%
% input
%         A : Linear operator without boundary conditions added. Unless
%             all three axes are periodic it must be N by N, where
%             N = (grid.m + 2*~px)*(grid.n + 2*~py)*(grid.o + 2*~pz).
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, n, o, dx, dy, dz, valid, bc.dc,
%             bc.nc, and bc.isPeriodic. grid.bc.dc holds a0 and grid.bc.nc
%             holds b0 (6x1 vectors for left, right, bottom, top, front,
%             back boundaries, resp.)
%         v : g (6x1 cell array of column vectors for left, right, bottom,
%             top, front, back boundaries, resp.)
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [A, b] = addScalarBC3D(A, b, k, grid, v)
% [A, b] = addScalarBC3D(A, b, k, grid, v, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    % Create error object if missing
    if nargin < 6
        errorObj = MOLE_errors();
    end
    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC3D', true);
    end

    % verify grid.bc sizes, bc data and square linear system
    if ~isequal(size(grid.bc.dc), [6 1])
        params = 'grid.bc.dc needs to be a 6x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
    end
    if ~isequal(size(grid.bc.nc), [6 1])
        params = 'grid.bc.nc needs to be a 6x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
    end
    % v holds one vector of values per face, so it must be a cell array.
    if ~iscell(v) || ~isequal(size(v), [6 1])
        params = 'v needs to be a 6x1 cell array';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
    end
    if size(A,1) ~= size(A,2)
        params = 'A needs to be a square matrix';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
    end
    if size(A,2) ~= numel(b)
        params = 'b size is not equal to A columns';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
    end

    m = grid.m;
    n = grid.n;
    o = grid.o;

    % Number of x and y points: a nonperiodic axis adds its two boundary
    % points to its cell centers.
    nx = m + 2*~grid.bc.isPeriodic(1);
    ny = n + 2*~grid.bc.isPeriodic(2);

    % verify bc data sizes for non-periodic boundary condition. Left and
    % right have one value per y and z cell center, bottom and top one per
    % x point and z cell center, and front and back one per x and y point.
    % isequal also rejects an array with more than two dimensions.
    faceCount = [n*o; n*o; nx*o; nx*o; nx*ny; nx*ny];
    cellsz = cellfun(@size,v,'uni',false);
    for i = 1:6
        % face i is on axis ceil(i/2), and a periodic axis has no values
        if ~grid.bc.isPeriodic(ceil(i/2)) && ~isequal(cellsz{i}, [faceCount(i) 1])
            params = sprintf('v{%d} needs to be a %dx1 vector', i, faceCount(i));
            errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC3D', true, params);
        end
    end

    % A must have one row per point of U, the size of the boundary matrices
    % that addScalarBC3Dlhs returns. When all three axes are periodic A is
    % returned unchanged, so this check is made only when an axis is
    % nonperiodic.
    if ~all(grid.bc.isPeriodic)
        N = nx*ny*(o + 2*~grid.bc.isPeriodic(3));
        if size(A,1) ~= N
            params = sprintf('A is %dx%d; a grid with m = %d, n = %d and o = %d needs %dx%d', ...
                             size(A,1), size(A,2), m, n, o, N, N);
            errorObj.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', 'BC3D', true, params);
        end
    end

    % Placeholder indices for a periodic axis, which addScalarBC3Drhs does
    % not read. Each nonperiodic axis replaces its pair below.
    rl = 0; rr = 0; rb = 0; rt = 0; rf = 0; rz = 0;

    % get modifications of A for left, right, bottom, top, front, back faces, resp.
    [Abcl,Abcr,Abcb,Abct,Abcf,Abcz] = addScalarBC3Dlhs(k, grid, errorObj);

    % get rhs entries affected by bcs for left, right, bottom, top, front, back faces, resp.
    if ~grid.bc.isPeriodic(1)
        [rl,~,~] = find(Abcl);
        [rr,~,~] = find(Abcr);
        rl = unique(rl);
        rr = unique(rr);
        % remove rows of A associated to boundary
        Abc1 = Abcl + Abcr;
        [rows1,~,~] = find(Abc1);
        A(rows1,:) = sparse(numel(rows1),size(A,2));
        % update matrix A with boundary information
        A = A + Abc1;
        % remove b entries associated to bcs
        b(rows1) = 0;
    end

    if ~grid.bc.isPeriodic(2)
        [rb,~,~] = find(Abcb);
        [rt,~,~] = find(Abct);
        rb = unique(rb);
        rt = unique(rt);
        % remove rows of A associated to boundary
        Abc2 = Abct + Abcb;
        [rows2,~,~] = find(Abc2);
        A(rows2,:) = sparse(numel(rows2),size(A,2));
        % update matrix A with boundary information
        A = A + Abc2;
        % remove b entries associated to bcs
        b(rows2) = 0;
    end

    if ~grid.bc.isPeriodic(3)
        [rz,~,~] = find(Abcz);
        [rf,~,~] = find(Abcf);
        rf = unique(rf);
        rz = unique(rz);
        % remove rows of A associated to boundary
        Abc3 = Abcf + Abcz;
        [rows3,~,~] = find(Abc3);
        A(rows3,:) = sparse(numel(rows3),size(A,2));
        % update matrix A with boundary information
        A = A + Abc3;
        % remove b entries associated to bcs
        b(rows3) = 0;
    end

    % update b with boundary information; the indices are passed in the
    % same [left; right; bottom; top; front; back] order as v
    if ~all(grid.bc.isPeriodic)
        b = addScalarBC3Drhs(b, grid, v, {rl; rr; rb; rt; rf; rz}, errorObj);
    end
end
