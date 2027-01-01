function b = addScalarBCrhs(b, bcObj, valuesObj, rows, errorObj)
% PURPOSE
% This function places the nonperiodic boundary condition values of each
% side of a 1D, 2D, or 3D grid into the right-hand side vector b.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where valuesObj.v holds g. The values and rows are both ordered
% [left; right] in 1D, [left; right; bottom; top] in 2D, and [left; right;
% bottom; top; front; back] in 3D, and b(rows{s}) is set to v{s} for each
% side s. Side s lies on axis ceil(s/2). The periodic flags are read from
% bcObj.isPeriodic, and the indices and values of a periodic axis are not
% used.
%
% rows{s} holds the rows in which the matrix of side s from addScalarBClhs
% is nonzero, in increasing order, which is the order of the values in
% v{s}. addScalarBC finds them this way.
%
% This function is part of the public interface, so it assumes nothing
% about its inputs: a caller may build the objects by hand rather than with
% makeBC and makeBCValues. It checks that both are structs holding the
% fields read below, that the dimension is 1, 2, or 3, that isPeriodic is
% logical with one flag per axis, that b is a numeric vector, and that
% every index in rows addresses an entry b already has. That last one
% matters: Octave grows a vector to fit an out-of-range assignment, so an
% unchecked index would pad b with zeros and return a wrong right-hand side
% without raising anything.
%
% Parameters:
% output
%         b : Right hand side with boundary conditions added
%
% input
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%     bcObj : Boundary condition object from makeBC, with dim, valid, and
%             isPeriodic
% valuesObj : Boundary value object from makeBCValues, with valid and v,
%             where v is g ((2*dim)x1 cell array of vectors, in the side
%             order above)
%      rows : indices of the entries of b on each side ((2*dim)x1 cell
%             array, in the side order above). rows{s} has one index per
%             value in v{s}.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% b = addScalarBCrhs(b, bcObj, valuesObj, rows)
% b = addScalarBCrhs(b, bcObj, valuesObj, rows, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 5
        errorObj = MOLE_errors();
    end
    if nargin < 4
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, ...
                           ['addScalarBCrhs expects b, bcObj, valuesObj, ' ...
                            'rows, and an optional error object.']);
    end

    % Both objects may have been built by hand, so check they are structs
    % with the fields read below before reading any of them.
    localCheckStruct(bcObj, 'bcObj', {'valid', 'dim', 'isPeriodic'}, ...
                     errorObj);
    localCheckStruct(valuesObj, 'valuesObj', {'valid', 'v'}, errorObj);

    % Check whether the BC objects are usable before reading their fields.
    % This stays ahead of the shape checks, so an object flagged invalid is
    % reported as such whatever else is wrong with it.
    if ~bcObj.valid || ~valuesObj.valid
        errorObj.log_error('MOLE_ERR_BC_NOT_APPLIED', 'BCrhs', true);
    end

    dim = bcObj.dim;
    if ~isscalar(dim) || ~isnumeric(dim) || ~any(dim == [1, 2, 3])
        errorObj.log_error('MOLE_ERR_INVALID_GRID_DIM', 'BCrhs', true, ...
                           sprintf(['bcObj.dim must be 1, 2, or 3; ' ...
                                    'received %s.'], mat2str(dim)));
    end
    if ~islogical(bcObj.isPeriodic)
        errorObj.log_error('MOLE_ERR_ISPERIODIC_TYPE', 'BCrhs', true);
    end
    if numel(bcObj.isPeriodic) ~= dim
        errorObj.log_error('MOLE_ERR_INVALID_ISPERIODIC_DIM', 'BCrhs', ...
                           true, ...
                           sprintf(['bcObj.isPeriodic needs %d flags, ' ...
                                    'one per axis.'], dim));
    end

    % b is assigned into below, so it must be something that can hold the
    % values without changing shape.
    if ~isnumeric(b) || ~isvector(b)
        params = sprintf(['b must be a numeric vector; received class %s ' ...
                          'with size %s.'], ...
                         class(b), mat2str(size(b)));
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, params);
    end

    numSides = 2*dim;
    v = valuesObj.v;

    % The values and rows hold one vector per side, so both must be cell
    % arrays. The values are named for their field, since v is no longer an
    % argument of this function.
    if ~iscell(v) || ~isequal(size(v), [numSides 1])
        params = sprintf('valuesObj.v needs to be a %dx1 cell array', ...
                         numSides);
        errorObj.log_error('MOLE_ERR_BC_WRONG_SIDE_COUNT', 'BCrhs', true, ...
                           params);
    end
    if ~iscell(rows) || ~isequal(size(rows), [numSides 1])
        params = sprintf('rows needs to be a %dx1 cell array', numSides);
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, params);
    end

    % rhs for nonperiodic boundary conditions. Side s lies on axis
    % ceil(s/2). Linear indexing keeps the shape of b, so a row vector b
    % stays a row vector.
    for s = 1:numSides
        if ~bcObj.isPeriodic(ceil(s/2))
            % each index in rows{s} takes one value of v{s}
            if numel(rows{s}) ~= numel(v{s})
                params = sprintf(['rows{%d} and v{%d} need the same ' ...
                                  'length but have %d and %d entries'], ...
                                 s, s, numel(rows{s}), numel(v{s}));
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, ...
                                   params);
            end
            % Every index must address an entry b already has. Octave grows
            % a vector to fit an out-of-range assignment, so without this
            % check a bad index pads b with zeros and returns a longer, and
            % wrong, right-hand side with no error at all.
            r = rows{s}(:);
            if ~isnumeric(r) || any(r < 1 | r > numel(b) | r ~= fix(r))
                params = sprintf(['rows{%d} must hold integer indices in ' ...
                    '1 to %d; ' ...
                                  'received %s'], s, numel(b), mat2str(r'));
                errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BCrhs', true, ...
                                   params);
            end
            b(rows{s}) = v{s};
        end
    end
end

function localCheckStruct(obj, name, fields, errorObj)
% The object must be a scalar struct carrying every field this function
% reads. Reporting the first missing field by name is more use than the
% Octave error that would follow, which names the field but not the input.
    if ~isstruct(obj) || ~isscalar(obj)
        params = sprintf('%s must be a scalar struct; received class %s.', ...
                         name, class(obj));
        errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BCrhs', true, ...
                           params);
    end
    for i = 1:numel(fields)
        if ~isfield(obj, fields{i})
            params = sprintf('%s is missing the field %s.', name, fields{i});
            errorObj.log_error('MOLE_ERR_INVALID_INPUT_TYPE', 'BCrhs', ...
                               true, params);
        end
    end
end
