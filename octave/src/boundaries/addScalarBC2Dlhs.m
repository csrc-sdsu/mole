function [Abcl,Abcr,Abcb,Abct] = addScalarBC2Dlhs(k, grid, errorObj)
% PURPOSE
% This function uses geometry and boundary type conditions to create
% modifications of matrix A associated to each of the boundary edges.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where grid.bc.dc holds a0 and grid.bc.nc holds b0. Each nonperiodic axis
% is handled by addScalarBC1Dlhs on a 1D grid made from that axis. The 1D
% result is then repeated along the other axis with kron.
%
% The matrices act on U(:), where U has size [m + 2*~px, n + 2*~py] with x
% along the first array dimension, and px and py are grid.bc.isPeriodic(1)
% and grid.bc.isPeriodic(2). This is the array lap2D acts on. A periodic
% axis has only its cell centers; a nonperiodic axis also has its two
% boundary values.
%
% Abcl and Abcr are nonzero only in the rows of the left and right boundary
% points at the n y cell centers. On a nonperiodic y-axis this leaves out
% the corners, so that no row is set twice. Abcb and Abct are nonzero
% only in the rows of the bottom and top boundary points, corners included.
%
% Parameters:
% output
%      Abcl : Matrix coefficients associated to boundary conditions for left edge
%      Abcr : Matrix coefficients associated to boundary conditions for right edge
%      Abcb : Matrix coefficients associated to boundary conditions for bottom edge
%      Abct : Matrix coefficients associated to boundary conditions for top edge
%             Each is a sparse N by N matrix, N = (m + 2*~px)*(n + 2*~py),
%             or the scalar 0 when its axis is periodic.
%
% input
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, n, dx, dy, valid, bc.dc, bc.nc, and
%             bc.isPeriodic. grid.bc.dc holds the Dirichlet coefficients and
%             grid.bc.nc the Neumann coefficients (4x1 vectors for left,
%             right, bottom, top boundaries, resp.). grid.bc.isPeriodic
%             holds the periodic flags for the x and y axes. Each
%             nonperiodic axis needs at least 2*k cells.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [Abcl,Abcr,Abcb,Abct] = addScalarBC2Dlhs(k, grid)
% [Abcl,Abcr,Abcb,Abct] = addScalarBC2Dlhs(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC2Dlhs', true);
    end

    % A 1D grid has 2 coefficients, too few for four edges, and a 3D grid
    % has 6, which this 2D function would misread. Require exactly one
    % value per edge, so both get a MOLE error.
    if ~isequal(size(grid.bc.dc), [4 1])
        params = 'grid.bc.dc needs to be a 4x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2Dlhs', true, params);
    end
    if ~isequal(size(grid.bc.nc), [4 1])
        params = 'grid.bc.nc needs to be a 4x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2Dlhs', true, params);
    end

    m = grid.m;
    n = grid.n;
    dc = grid.bc.dc;
    nc = grid.bc.nc;

    % Check k and the cell count of each nonperiodic axis here, k first so
    % that an invalid k is reported as such. gradNonPeriodic checks them
    % too, but it sees each axis as a 1D grid with the cell count in m, so
    % it would report a short y-axis as grid.m. A periodic axis builds no
    % boundary rows, so it is not checked.
    if ~all(grid.bc.isPeriodic)
        if k < 2 || mod(k, 2) ~= 0 || k > 8
            params = sprintf('Order of accuracy k must be 2, 4, 6, or 8 but k: %s was given.', mat2str(k));
            errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'BC2Dlhs', true, params);
        end
        axisCells = [m n];
        axisNames = 'mn';
        for a = 1:numel(axisCells)
            if ~grid.bc.isPeriodic(a) && axisCells(a) < 2*k
                params = sprintf('grid.%s and k must meet %s >= %s for k = %s', ...
                                 axisNames(a), axisNames(a), num2str(2*k), mat2str(k));
                errorObj.log_error('MOLE_ERR_OP_INSUFFICIENT_CELLS', 'BC2Dlhs', true, params);
            end
        end
    end

    Abcl = 0; Abcr = 0; Abcb = 0; Abct = 0; % periodic case

    % Only a nonperiodic axis has boundary rows. For column-major U(:),
    % kron(Q, P) applies P along x and Q along y.

    % 2D boundary operator
    if ~grid.bc.isPeriodic(1)
        % addScalarBC1Dlhs reads the cell count from m and the step size
        % from dx, so the x-axis gets a 1D grid with the left and right
        % coefficients.
        xGrid = struct('valid', grid.valid, 'm', m, 'dx', grid.dx, ...
                       'bc', struct('dc', dc(1:2,1), 'nc', nc(1:2,1)));
        [Abcl0,Abcr0] = addScalarBC1Dlhs(k, xGrid, errorObj);
        % In picks the y points that take the left and right conditions:
        % all n of a periodic y-axis. A nonperiodic y-axis has n+2 points,
        % and its first and last (the corners) are left to the bottom and
        % top edges.
        if grid.bc.isPeriodic(2)
            In = speye(n);
        else
            In = speye(n+2);
            In(1, 1) = 0;
            In(end, end) = 0;
        end
        % left and right edges
        Abcl = kron(In, Abcl0);
        Abcr = kron(In, Abcr0);
    end

    if ~grid.bc.isPeriodic(2)
        % The y-axis values go in the m and dx fields, together with the
        % bottom and top coefficients.
        yGrid = struct('valid', grid.valid, 'm', n, 'dx', grid.dy, ...
                       'bc', struct('dc', dc(3:4,1), 'nc', nc(3:4,1)));
        [Abcb0,Abct0] = addScalarBC1Dlhs(k, yGrid, errorObj);
        % Im keeps every x point, corners included: the m points of a
        % periodic x-axis or the m+2 points of a nonperiodic one.
        if grid.bc.isPeriodic(1)
            Im = speye(m);
        else
            Im = speye(m+2);
        end
        % bottom and top edges
        Abcb = kron(Abcb0, Im);
        Abct = kron(Abct0, Im);
    end
end
