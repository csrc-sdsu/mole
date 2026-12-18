function b = addScalarBC1Drhs(b, v, vec, errorObj)
% PURPOSE
% This function places the non-periodic boundary condition values at the
% left and right vertices into the right-hand side vector b.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where v holds g. The entries b(vec(1)) and b(vec(2)) are set to v(1) and
% v(2), the left and right values.
%
% Parameters:
% output
%         b : Right hand side with boundary conditions added
%
% input
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%         v : g (2x1 vector for left and right vertices, resp.)
%       vec : indices of the entries of b associated to the left and right
%             vertices (2 values)
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% b = addScalarBC1Drhs(b, v, vec)
% b = addScalarBC1Drhs(b, v, vec, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 4
        errorObj = MOLE_errors();
    end

    % Each vertex needs exactly one value and one index in b.
    if ~isequal(size(v), [2 1])
        params = 'v needs to be a 2x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1Drhs', true, params);
    end
    if numel(vec) ~= 2
        params = 'vec needs to hold 2 indices';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1Drhs', true, params);
    end

    % rhs for non-periodic boundary conditions
    b(vec) = v;
end
