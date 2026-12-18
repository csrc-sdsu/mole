function [A, b] = addScalarBC2D(A, b, k, grid, v, errorObj)
% PURPOSE
% This function assumes that the unknown u, which represents the discrete
% solution of the continuous second-order 2D PDE
%                                   L u = f,
% with continuous boundary condition
%                              a0 u + b0 du/dn = g,
% is given at the 2D cell centers and boundary face centers. Furthermore,
% all discrete calculations are performed at the 2D cell centers and boundary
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
% and right coefficients are all zero, and grid.bc.isPeriodic(2) (y-axis)
% to true when the bottom and top coefficients are all zero.
%
% Periodic boundary conditions can be applied along some axes and
% non-periodic to some others.
%
% grid.bc.dc and grid.bc.nc are 4x1 vectors ordered [left; right; bottom;
% top], giving a0 and b0 on each edge. v is a 4x1 cell array in the same
% order, giving g on each edge.
%
% u is stored as U(:), where U has size [m + 2*~px, n + 2*~py] with x
% along the first array dimension, and px and py are grid.bc.isPeriodic(1)
% and grid.bc.isPeriodic(2). This is the array lap2D acts on. A periodic
% axis has only its cell centers; a nonperiodic axis also has its two
% boundary values.
%
% The four corners exist only when both axes are nonperiodic. They belong
% to the bottom and top edges, so that no row is set twice, and the left
% and right edges have one point per y cell center. The components of v
% for a nonperiodic axis are:
% v{1}, v{2} (left, right): n x 1, one value per y cell center, ordered
%                           with y increasing.
% v{3}, v{4} (bottom, top): (m+2) x 1 when the x-axis is nonperiodic,
%                           corners included, or m x 1 when it is
%                           periodic, ordered with x increasing.
% The components of a periodic axis are not used.
%
% The code assumes the following assertions:
% assert(k >= 2, 'k >= 2');
% assert(mod(k, 2) == 0, 'k % 2 = 0');
% assert(k <= 8, 'k <= 8');
% assert(grid.m >= 2*k, ['grid.m >= ' num2str(2*k) ' for k = ' num2str(k)]);
% assert(grid.n >= 2*k, ['grid.n >= ' num2str(2*k) ' for k = ' num2str(k)]);
% The bound on grid.m applies when the x-axis is nonperiodic and the bound
% on grid.n when the y-axis is. When either axis is nonperiodic,
% addScalarBC2Dlhs checks k and these bounds and reports a MOLE error when
% one fails.
%
% Parameters:
% output
%         A : Linear operator with boundary conditions added
%         b : Right hand side with boundary conditions added
%
% input
%         A : Linear operator without boundary conditions added. Unless
%             both axes are periodic it must be N by N, where
%             N = (grid.m + 2*~px)*(grid.n + 2*~py).
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, n, dx, dy, valid, bc.dc, bc.nc,
%             and bc.isPeriodic. grid.bc.dc holds a0 and grid.bc.nc holds
%             b0 (4x1 vectors for left, right, bottom, top boundaries,
%             resp.)
%         v : g (4x1 cell array of column vectors for left, right, bottom,
%             top boundaries, resp.)
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [A, b] = addScalarBC2D(A, b, k, grid, v)
% [A, b] = addScalarBC2D(A, b, k, grid, v, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC2D', true);
    end

    % verify grid.bc sizes, bc data and square linear system
    if ~isequal(size(grid.bc.dc), [4 1])
        params = 'grid.bc.dc needs to be a 4x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
    end
    if ~isequal(size(grid.bc.nc), [4 1])
        params = 'grid.bc.nc needs to be a 4x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
    end
    % v holds one vector of values per edge, so it must be a cell array.
    if ~iscell(v) || ~isequal(size(v), [4 1])
        params = 'v needs to be a 4x1 cell array';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
    end
    if size(A,1) ~= size(A,2)
        params = 'A needs to be a square matrix';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
    end
    if size(A,2) ~= numel(b)
        params = 'b size is not equal to A columns';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
    end

    m = grid.m;
    n = grid.n;

    % verify bc data sizes for non-periodic boundary condition. isequal also
    % rejects an array with more than two dimensions.
    cellsz = cellfun(@size,v,'uni',false);
    if ~grid.bc.isPeriodic(1)
        % left and right: one value per y cell center
        for i = 1:2
            if ~isequal(cellsz{i}, [n 1])
                params = sprintf('v{%d} needs to be a %dx1 vector', i, n);
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
            end
        end
    end

    if ~grid.bc.isPeriodic(2)
        % bottom and top: one value per x point, which includes the two
        % corners when the x-axis is nonperiodic
        if ~grid.bc.isPeriodic(1)
            nx = m+2;
        else
            nx = m;
        end
        for i = 3:4
            if ~isequal(cellsz{i}, [nx 1])
                params = sprintf('v{%d} needs to be a %dx1 vector', i, nx);
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2D', true, params);
            end
        end
    end

    % A must have one row per point of U, the size of the boundary matrices
    % that addScalarBC2Dlhs returns. When both axes are periodic A is
    % returned unchanged, so this check is made only when an axis is
    % nonperiodic.
    if ~all(grid.bc.isPeriodic)
        N = (m + 2*~grid.bc.isPeriodic(1))*(n + 2*~grid.bc.isPeriodic(2));
        if size(A,1) ~= N
            params = sprintf('A is %dx%d; a grid with m = %d and n = %d needs %dx%d', ...
                             size(A,1), size(A,2), m, n, N, N);
            errorObj.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', 'BC2D', true, params);
        end
    end

    % Placeholder indices for a periodic axis, which addScalarBC2Drhs does
    % not read. Each nonperiodic axis replaces its pair below.
    rl = 0; rr = 0; rb = 0; rt = 0;

    % get modifications of A for left, right, bottom, top edges, resp.
    [Abcl,Abcr,Abcb,Abct] = addScalarBC2Dlhs(k, grid, errorObj);

    % get rhs entries affected by bcs for left, right, bottom, top edges, resp.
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

    % update b with boundary information; the indices are passed in the
    % same [left; right; bottom; top] order as v
    if ~all(grid.bc.isPeriodic)
        b = addScalarBC2Drhs(b, grid, v, {rl; rr; rb; rt}, errorObj);
    end
end
