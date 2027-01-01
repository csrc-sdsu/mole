function Abc = addScalarBClhs(k, bcObj, errorObj)
% PURPOSE
% This function uses geometry and boundary type conditions to create
% modifications of matrix A associated to each side of a 1D, 2D, or 3D
% grid.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where bcObj.alpha holds a0 and bcObj.beta holds b0. a0 is placed on the
% diagonal of a boundary row. b0 multiplies the row of the nonperiodic
% gradient at that boundary face. du/dn is the outward normal derivative,
% so the first side of each axis (left, bottom, front) uses -b0.
%
% Each nonperiodic axis is first handled as a 1D problem with the cell
% count and step size of that axis. The two 1D matrices are then repeated
% along the other axes with kron.
%
% The matrices act on U(:), where U has size
% [m + 2*~px, n + 2*~py, o + 2*~pz], one entry per axis of the grid, with
% x along the first array dimension, y along the second and z along the
% third, and px, py, and pz are bcObj.isPeriodic(1), bcObj.isPeriodic(2),
% and bcObj.isPeriodic(3). This is the array lap, lap2D, and lap3D act on.
% A periodic axis has only its cell centers; a nonperiodic axis also has
% its two boundary values.
%
% Points shared by two or three sides (corners and edges) are set by one
% side only, the side on the later axis, so that no row is set twice.
% Abc{s} is nonzero only in the rows of the boundary points of side s:
%   1D: left and right: the first and last row.
%   2D: left and right: the n y cell centers.
%       bottom and top: every x point, corners included.
%   3D: left and right: the n y cell centers and the o z cell centers.
%       bottom and top: every x point and the o z cell centers.
%       front and back: every x and y point, edges and corners included.
%
% This function is part of the public interface, so it assumes nothing about
% its inputs: a caller may build bcObj by hand rather than with makeBC. It
% checks that bcObj is a struct holding the fields read below, that its
% dimension is 1, 2, or 3, that isPeriodic is logical with one flag per
% axis, and that alpha and beta have one entry per side. Every failure is
% reported as a MOLE error through errorObj.
%
% On top of that, when any axis is nonperiodic it checks that k is one of
% 2, 4, 6, and 8, and that each nonperiodic axis has at least 2*k cells.
% Those two are skipped when every axis is periodic: no boundary rows are
% built then and k is never used.
%
% Parameters:
% output
%       Abc : (2*dim)x1 cell array of the matrices of the sides, ordered
%             [left; right] in 1D, [left; right; bottom; top] in 2D, and
%             [left; right; bottom; top; front; back] in 3D. Each is a
%             sparse N by N matrix, N = (m + 2*~px)*(n + 2*~py)*(o + 2*~pz)
%             over the axes of the grid, or the scalar 0 when its axis is
%             periodic.
%
% input
%         k : Order of accuracy: 2, 4, 6, or 8
%     bcObj : Boundary condition object from makeBC, with dim, valid, m,
%             dx (and n, dy, o, dz as dim requires), alpha, beta, and
%             isPeriodic
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% Abc = addScalarBClhs(k, bcObj)
% Abc = addScalarBClhs(k, bcObj, errorObj)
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
    if nargin < 2
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BClhs', true, ...
                           ['addScalarBClhs expects k, bcObj, and an ' ...
                            'optional error object.']);
    end

    axisNames = 'mno';
    stepNames = {'dx', 'dy', 'dz'};

    % bcObj may have been built by hand, so check it is a struct with the
    % fields read below before reading any of them. Without this a bad
    % input fails with an Octave error that names no MOLE cause.
    localCheckStruct(bcObj, 'bcObj', {'valid', 'dim', 'isPeriodic', ...
                     'alpha', 'beta'}, errorObj);

    % Check whether the BC object is usable before reading its fields. This
    % stays ahead of the shape checks: an object flagged invalid is
    % reported as such whatever else is wrong with it.
    if ~bcObj.valid
        errorObj.log_error('MOLE_ERR_BC_NOT_APPLIED', 'BClhs', true);
    end

    dim = bcObj.dim;
    if ~isscalar(dim) || ~isnumeric(dim) || ~any(dim == [1, 2, 3])
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'BClhs', true, ...
                           sprintf(['bcObj.dim must be 1, 2, or 3; ' ...
                                    'received %s.'], mat2str(dim)));
    end

    % The cell count and step size of every axis the dimension claims.
    localCheckStruct(bcObj, 'bcObj', ...
                     [cellstr(axisNames(1:dim)'); stepNames(1:dim)'], ...
                      errorObj);

    % One periodic flag per axis, logical as elsewhere in MOLE: numeric 0
    % and 1 are rejected even when the count is right.
    if ~islogical(bcObj.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'BClhs', true);
    end
    if numel(bcObj.isPeriodic) ~= dim
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'BClhs', ...
                           true, ...
                           sprintf(['bcObj.isPeriodic needs %d flags, ' ...
                                    'one per axis.'], dim));
    end

    % One coefficient per side, checked before bcObj.alpha(sides) indexes
    % them below.
    localCheckSideCount(bcObj.alpha, 2*dim, 'bcObj.alpha', errorObj);
    localCheckSideCount(bcObj.beta, 2*dim, 'bcObj.beta', errorObj);

    % Cell count and step size of each axis, x first
    cells = zeros(1, dim);
    steps = zeros(1, dim);
    for a = 1:dim
        cells(a) = bcObj.(axisNames(a));
        steps(a) = bcObj.(stepNames{a});
    end

    % Check k and the cell count of each nonperiodic axis here, k first so
    % that an invalid k is reported as such. gradNonPeriodic checks them
    % too, but it sees each axis as a 1D grid with the cell count in m, so
    % it would report a short y- or z-axis as grid.m. A periodic axis builds
    % no boundary rows, so it is not checked.
    if ~all(bcObj.isPeriodic)
        % k is tested for type first: an empty or non-scalar k would make
        % the comparisons below empty or elementwise, and an empty result
        % slips through the if as false rather than being rejected.
        if ~isnumeric(k) || ~isscalar(k) || k < 2 || mod(k, 2) ~= 0 || k > 8
            % mat2str only takes numeric and logical input, so a k of some
            % other class is described by its class instead.
            if isnumeric(k) || islogical(k)
                kText = mat2str(k);
            else
                kText = sprintf('a %s', class(k));
            end
            params = sprintf(['Order of accuracy k must be 2, 4, 6, or 8 ' ...
                              'but k: %s was given.'], kText);
            errorObj.log_error('MOLE_ERR_OP_INVALID_ORDER', 'BClhs', true, ...
                               params);
        end
        for a = 1:dim
            if ~bcObj.isPeriodic(a) && cells(a) < 2*k
                params = sprintf(['grid.%s and k must meet %s >= %s for ' ...
                                  'k = %s'], ...
                                 axisNames(a), axisNames(a), num2str(2*k), ...
                                     mat2str(k));
                errorObj.log_error('MOLE_ERR_OP_INSUFFICIENT_CELLS', ...
                                   'BClhs', true, params);
            end
        end
    end

    Abc = num2cell(zeros(2*dim, 1)); % periodic case

    % Only a nonperiodic axis has boundary rows. Sides 2*a-1 and 2*a are
    % the first and last side of axis a.
    for a = 1:dim
        if bcObj.isPeriodic(a)
            continue;
        end
        sides = [2*a - 1, 2*a];
        [first1D, last1D] = localAxisLhs(k, cells(a), steps(a), ...
         bcObj.alpha(sides), ...
                                         bcObj.beta(sides), bcObj.valid, ...
                                             errorObj);
        Abc{sides(1)} = localExpand(first1D, a, cells, bcObj.isPeriodic);
        Abc{sides(2)} = localExpand(last1D, a, cells, bcObj.isPeriodic);
    end
end

function localCheckStruct(obj, name, fields, errorObj)
% The object must be a scalar struct carrying every field this function
% reads. Reporting the first missing field by name is more use than the
% Octave error that would follow, which names the field but not the input.
    if ~isstruct(obj) || ~isscalar(obj)
        params = sprintf('%s must be a scalar struct; received class %s.', ...
                         name, class(obj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BClhs', true, ...
                           params);
    end
    for i = 1:numel(fields)
        if ~isfield(obj, fields{i})
            params = sprintf('%s is missing the field %s.', name, fields{i});
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BClhs', ...
                               true, params);
        end
    end
end

function localCheckSideCount(values, numSides, name, errorObj)
% One coefficient per side, as a column vector, the shape makeBC stores.
    if ~isnumeric(values) || ~isequal(size(values), [numSides 1])
        params = sprintf('%s needs to be a %dx1 vector', name, numSides);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'BClhs', true, ...
                           params);
    end
end

function [Al, Ar] = localAxisLhs(k, m, dx, alpha, beta, valid, errorObj)
% 1D matrices of the first (Al) and last (Ar) side of one axis with m cells
% of size dx and coefficients alpha and beta for those two sides. Each is
% m+2 by m+2 and nonzero only in its boundary row: Al in the first row and
% Ar in the last.

    % Dirichlet coefficient
    Al = sparse(m+2, m+2);
    Ar = sparse(m+2, m+2);
    if alpha(1) ~= 0; Al(1,1) = alpha(1); end
    if alpha(2) ~= 0; Ar(end,end) = alpha(2); end

    % Neumann coefficient
    % Bl and Br are m+2 by m+1, so they need the m+1 by m+2 nonperiodic
    % gradient. This axis is nonperiodic, so gradNonPeriodic is called
    % directly on a 1D grid made from it: it reads only valid, the cell
    % count from m, and the step size from dx. grad would also need
    % grid.bc.isPeriodic. Both sides use the same gradient, so it is built
    % once.
    Bl = sparse(m+2, m+1);
    Br = sparse(m+2, m+1);
    G = gradNonPeriodic(k, struct('valid', valid, 'm', m, 'dx', dx), ...
                        errorObj);
    if beta(1) ~= 0; Bl(1,1) = -beta(1); end
    if beta(2) ~= 0; Br(end,end) = beta(2); end

    % Robin coefficients
    Al = Al + Bl*G;
    Ar = Ar + Br*G;
end

function S = localExpand(side1D, sideAxis, cells, isPeriodic)
% Repeats the 1D matrix of a side on axis sideAxis along the other axes. For
% column-major U(:), kron(kron(R, Q), P) applies P along x, Q along y, and
% R along z, so the factors are combined from the last axis to the first.
% An earlier axis keeps all its points. A later axis keeps only its cell
% centers: its boundary points belong to its own sides.
    numAxes = numel(cells);
    factors = cell(1, numAxes);
    for a = 1:numAxes
        if a == sideAxis
            factors{a} = side1D;
        else
            factors{a} = localAxisIdentity(cells(a), isPeriodic(a), ...
                                           a > sideAxis);
        end
    end
    S = factors{numAxes};
    for a = numAxes-1:-1:1
        S = kron(S, factors{a});
    end
end

function I = localAxisIdentity(numCells, periodic, dropEnds)
% Sparse identity over the points of one axis: its numCells cell centers
% when the axis is periodic, or those and its two boundary points when it
% is not. With dropEnds true, the entries of the two boundary points are
% zeroed, so the side being built leaves those points to another side.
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
