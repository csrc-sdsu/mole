function [A, b] = addScalarBC(A, b, k, bcObj, valuesObj, errorObj)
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
%
% A periodic axis takes no condition on either of its two sides, so nothing
% is read there and nothing needs to be passed.
%
% For periodic bc, it is assumed that not only u but also du/dn are the
% same at both ends of the domain since a second-order PDE is assumed.
% An axis is periodic when grid.bc.isPeriodic says so, which makeBC and
% makeBCValues copy into bcObj.isPeriodic and valuesObj.isPeriodic, and
% never because of the values of its coefficients: zero is a valid
% coefficient. Periodic boundary conditions can be applied along some axes
% and nonperiodic to others.
%
% bcObj.alpha and bcObj.beta give a0 and b0 on each side, and valuesObj.v
% gives g. They are ordered [left; right] in 1D, [left; right; bottom; top]
% in 2D, and [left; right; bottom; top; front; back] in 3D. Left and right
% are the ends of the x-axis, bottom and top of the y-axis, and front and
% back of the z-axis, so side s lies on axis ceil(s/2).
%
% u is stored as U(:), where U has size [m + 2*~px, n + 2*~py, o + 2*~pz],
% one entry per axis of the grid, with x along the first array dimension,
% y along the second and z along the third, and px, py, and pz are
% bcObj.isPeriodic(1), bcObj.isPeriodic(2), and bcObj.isPeriodic(3). This
% is the array lap, lap2D, and lap3D act on. A periodic axis has only its
% cell centers; a nonperiodic axis also has its two boundary values.
%
% Points shared by two or three sides (corners and edges) belong to one
% side only, the side on the later axis, so that no row is set twice. The
% number of values each side needs follows from that, and makeBCValues
% checks it when valuesObj is built.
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
%     bcObj : Boundary condition object from makeBC, with dim, valid,
%             topology, m, dx (and n, dy, o, dz as dim requires), alpha,
%             beta, and isPeriodic
% valuesObj : Boundary value object from makeBCValues, with dim, valid,
%             isPeriodic, and v. It must be built from the same grid as
%             bcObj: only the dimension of the two is compared, and in 1D
%             every side takes one value whatever the cell count is, so a
%             pair from two different grids is not detected.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [A, b] = addScalarBC(A, b, k, bcObj, valuesObj)
% [A, b] = addScalarBC(A, b, k, bcObj, valuesObj, errorObj)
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
    if nargin < 5
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC', true, ...
                           ['addScalarBC expects A, b, k, bcObj, ' ...
                            'valuesObj, and an optional error object.']);
    end

    % Both objects may have been built by hand, so check they are structs
    % with the fields read below before reading any of them.
    localCheckStruct(bcObj, 'bcObj', ...
                     {'valid', 'dim', 'topology', 'isPeriodic'}, errorObj);
    localCheckStruct(valuesObj, 'valuesObj', {'valid', 'dim'}, errorObj);

    % Check whether the BC objects are usable before reading their fields
    if ~bcObj.valid || ~valuesObj.valid
        errorObj.log_error('MOLE_ERR_BC_NOT_APPLIED', 'BC', true);
    end

    % The boundary rows are built from a nonperiodic gradient of a uniform
    % axis, so a curvilinear grid is not supported.
    if ~ischar(bcObj.topology) || ~strcmpi(bcObj.topology, 'uniform')
        if ischar(bcObj.topology)
            params = ['topology = ' bcObj.topology];
        else
            params = sprintf('topology has class %s', class(bcObj.topology));
        end
        errorObj.log_error('MOLE_ERR_BC_UNSUPPORTED_TOPOLOGY', 'BC', true, ...
                           params);
    end

    dim = bcObj.dim;
    if ~isscalar(dim) || ~isnumeric(dim) || ~any(dim == [1, 2, 3])
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'BC', true, ...
                           sprintf(['bcObj.dim must be 1, 2, or 3; ' ...
                                    'received %s.'], mat2str(dim)));
    end
    % The cell counts and periodic flags are read below to size the system.
    allAxisNames = 'mno';
    localCheckStruct(bcObj, 'bcObj', cellstr(allAxisNames(1:dim)'), errorObj);
    if ~islogical(bcObj.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'BC', true);
    end
    if numel(bcObj.isPeriodic) ~= dim
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'BC', true, ...
                           sprintf(['bcObj.isPeriodic needs %d flags, ' ...
                                    'one per axis.'], dim));
    end
    % k is passed on to addScalarBClhs, which needs it to be usable. It is
    % checked for type here so the report names addScalarBC's own argument.
    if ~isnumeric(k) || ~isscalar(k)
        % mat2str only takes numeric and logical input, so a k of some
        % other class is described by its class instead.
        if isnumeric(k) || islogical(k)
            kText = mat2str(k);
        else
            kText = sprintf('a %s of size %s', class(k), mat2str(size(k)));
        end
        errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'BC', true, ...
                           sprintf(['k must be a numeric scalar; ' ...
                                    'received %s.'], kText));
    end

    numSides = 2*dim;

    % The coefficients and the values must describe the same grid: one
    % entry per side of the same dimension.
    if ~isequal(valuesObj.dim, dim)
        params = sprintf('bcObj has %d sides, valuesObj has %d', ...
                         numSides, 2*valuesObj.dim);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'BC', true, ...
                           params);
    end

    % verify the square linear system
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
    % The number of values on each side follows from these too, but that is
    % makeBCValues's check: it reads the same counts and flags from the grid.
    axisNames = 'mno';
    cells = zeros(1, dim);
    for a = 1:dim
        cells(a) = bcObj.(axisNames(a));
    end
    numPoints = cells + 2*~bcObj.isPeriodic(:)';

    % A must have one row per point of U, the size of the matrices that
    % addScalarBClhs returns. When every axis is periodic A is returned
    % unchanged, so this check is made only when an axis is nonperiodic.
    if ~all(bcObj.isPeriodic)
        N = prod(numPoints);
        if size(A,1) ~= N
            params = sprintf('A is %dx%d; a grid with %s needs %dx%d', ...
                             size(A,1), size(A,2), ...
                                  localCellText(axisNames, cells), N, N);
            errorObj.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', 'BC', ...
                               true, params);
        end
    end

    % get modifications of A for each side, in the side order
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
    % same side order as the values
    if ~all(bcObj.isPeriodic)
        b = addScalarBCrhs(b, bcObj, valuesObj, rows, errorObj);
    end
end

function localCheckStruct(obj, name, fields, errorObj)
% The object must be a scalar struct carrying every field this function
% reads. Reporting the first missing field by name is more use than the
% Octave error that would follow, which names the field but not the input.
    if ~isstruct(obj) || ~isscalar(obj)
        params = sprintf('%s must be a scalar struct; received class %s.', ...
                         name, class(obj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BC', true, params);
    end
    for i = 1:numel(fields)
        if ~isfield(obj, fields{i})
            params = sprintf('%s is missing the field %s.', name, fields{i});
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BC', true, ...
                               params);
        end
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
