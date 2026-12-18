function [A, b] = addScalarBC(A, b, k, bcObj, v, errorObj)
% PURPOSE
% This function assumes that the unknown u, which represents the discrete
% solution of the continuous second-order 1D, 2D, or 3D PDE
%                                   L u = f,
% with continuous boundary condition
%                              a0 u + b0 du/dn = g,
% is given at the cell centers and boundary face centers. Furthermore, all
% discrete calculations are performed at the cell centers and boundary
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
% validateGrid sets the periodic flag of an axis to true when the
% coefficients of both of its sides are all zero, and makeBC copies the
% flags into bcObj.isPeriodic. Periodic boundary conditions can be applied
% along some axes and nonperiodic to others.
%
% bcObj.dc and bcObj.nc give a0 and b0 on each side, and v gives g. They
% are ordered [left; right] in 1D, [left; right; bottom; top] in 2D, and
% [left; right; bottom; top; front; back] in 3D. Left and right are the
% ends of the x-axis, bottom and top of the y-axis, and front and back of
% the z-axis, so side s lies on axis ceil(s/2).
%
% u is stored as U(:), where U has size [m + 2*~px, n + 2*~py, o + 2*~pz],
% one entry per axis of the grid, with x along the first array dimension,
% y along the second and z along the third, and px, py, and pz are
% bcObj.isPeriodic(1), bcObj.isPeriodic(2), and bcObj.isPeriodic(3). This
% is the array lap, lap2D, and lap3D act on. A periodic axis has only its
% cell centers; a nonperiodic axis also has its two boundary values.
%
% Points shared by two or three sides (corners and edges) belong to one
% side only, the side on the later axis, so that no row is set twice. With
% nx = m + 2*~px and ny = n + 2*~py, the number of x and y points, the
% components of v for a nonperiodic axis are column vectors:
% 1D: v{1}, v{2} (left, right): 1 x 1.
% 2D: v{1}, v{2} (left, right): n x 1, one value per y cell center.
%     v{3}, v{4} (bottom, top): nx x 1, one value per x point.
% 3D: v{1}, v{2} (left, right): (n*o) x 1, one value per y and z cell
%                               center.
%     v{3}, v{4} (bottom, top): (nx*o) x 1, one value per x point and z
%                               cell center.
%     v{5}, v{6} (front, back): (nx*ny) x 1, one value per x and y point.
% The values are ordered with x changing fastest, then y, then z. The
% components of a periodic axis are not used.
%
% The code assumes the following assertions:
% assert(k >= 2, 'k >= 2');
% assert(mod(k, 2) == 0, 'k % 2 = 0');
% assert(k <= 8, 'k <= 8');
% assert(bcObj.m >= 2*k, ['bcObj.m >= ' num2str(2*k) ' for k = ' num2str(k)]);
% and the same bound for bcObj.n and bcObj.o in 2D and 3D. Each bound
% applies when its axis is nonperiodic. When any axis is nonperiodic,
% addScalarBClhs checks k and these bounds and reports a MOLE error when
% one fails.
%
% Parameters:
% output
%         A : Linear operator with boundary conditions added
%         b : Right hand side with boundary conditions added
%
% input
%         A : Linear operator without boundary conditions added. Unless
%             every axis is periodic it must be N by N, where
%             N = (m + 2*~px)*(n + 2*~py)*(o + 2*~pz) over the axes of the
%             grid.
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%         k : Order of accuracy: 2, 4, 6, or 8
%     bcObj : Boundary condition object from makeBC, with dim, valid, m,
%             dx (and n, dy, o, dz as dim requires), dc, nc, and
%             isPeriodic
%         v : g ((2*dim)x1 cell array of column vectors, in the side order
%             above)
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [A, b] = addScalarBC(A, b, k, bcObj, v)
% [A, b] = addScalarBC(A, b, k, bcObj, v, errorObj)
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
    % Check whether the BC object is valid before reading its fields
    if ~bcObj.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC', true);
    end

    dim = bcObj.dim;
    numSides = 2*dim;

    % verify bc data and square linear system. v holds one vector of values
    % per side, so it must be a cell array.
    if ~iscell(v) || ~isequal(size(v), [numSides 1])
        params = sprintf('v needs to be a %dx1 cell array', numSides);
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC', true, params);
    end
    if size(A,1) ~= size(A,2)
        params = 'A needs to be a square matrix';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC', true, params);
    end
    if size(A,2) ~= numel(b)
        params = 'b size is not equal to A columns';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC', true, params);
    end

    % Cell count of each axis, x first, and its number of points: the cell
    % centers, plus the two boundary points when the axis is nonperiodic.
    axisNames = 'mno';
    cells = zeros(1, dim);
    for a = 1:dim
        cells(a) = bcObj.(axisNames(a));
    end
    numPoints = cells + 2*~bcObj.isPeriodic(:)';

    % verify bc data sizes for nonperiodic boundary condition. A side on
    % axis a has one value per point of the other axes: every point of an
    % earlier axis, and only the cell centers of a later axis, whose
    % boundary points belong to its own sides. isequal also rejects an
    % array with more than two dimensions.
    for s = 1:numSides
        a = ceil(s/2);
        if ~bcObj.isPeriodic(a)
            count = prod(numPoints(1:a-1))*prod(cells(a+1:end));
            if ~isequal(size(v{s}), [count 1])
                params = sprintf('v{%d} needs to be a %dx1 vector', s, count);
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC', true, params);
            end
        end
    end

    % A must have one row per point of U, the size of the matrices that
    % addScalarBClhs returns. When every axis is periodic A is returned
    % unchanged, so this check is made only when an axis is nonperiodic.
    if ~all(bcObj.isPeriodic)
        N = prod(numPoints);
        if size(A,1) ~= N
            params = sprintf('A is %dx%d; a grid with %s needs %dx%d', ...
                             size(A,1), size(A,2), localCellText(axisNames, cells), N, N);
            errorObj.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', 'BC', true, params);
        end
    end

    % get modifications of A for each side, in the order of v
    Abc = addScalarBClhs(k, bcObj, errorObj);

    % Placeholder indices for a periodic axis, which addScalarBCrhs does
    % not read. Each nonperiodic axis replaces its pair below.
    rows = num2cell(zeros(numSides, 1));

    % get rhs entries affected by bcs, one axis at a time. Sides 2*a-1 and
    % 2*a are the first and last side of axis a.
    for a = 1:dim
        if bcObj.isPeriodic(a)
            continue;
        end
        sides = [2*a - 1, 2*a];
        for s = sides
            [r,~,~] = find(Abc{s});
            rows{s} = unique(r);
        end
        % remove rows of A associated to boundary
        AbcAxis = Abc{sides(1)} + Abc{sides(2)};
        [axisRows,~,~] = find(AbcAxis);
        A(axisRows,:) = sparse(numel(axisRows),size(A,2));
        % update matrix A with boundary information
        A = A + AbcAxis;
        % remove b entries associated to bcs
        b(axisRows) = 0;
    end

    % update b with boundary information; the indices are passed in the
    % same side order as v
    if ~all(bcObj.isPeriodic)
        b = addScalarBCrhs(b, bcObj, v, rows, errorObj);
    end
end

function text = localCellText(axisNames, cells)
% Cell counts for the A size message: 'm = 9', 'm = 9 and n = 11', or
% 'm = 9, n = 11 and o = 13'.
    parts = cell(1, numel(cells));
    for a = 1:numel(cells)
        parts{a} = sprintf('%s = %d', axisNames(a), cells(a));
    end
    if numel(parts) == 1
        text = parts{1};
    else
        text = [strjoin(parts(1:end-1), ', ') ' and ' parts{end}];
    end
end
