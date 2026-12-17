function b = addScalarBC2Drhs(b, grid, v, rl, rr, rb, rt, errorObj)
% PURPOSE
% This function places the non-periodic boundary condition values of each
% edge into the right-hand side vector b.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where v holds g. When the x-axis is nonperiodic, b(rl) and b(rr) are set
% to v{1} and v{2}, the left and right values. When the y-axis is
% nonperiodic, b(rb) and b(rt) are set to v{3} and v{4}, the bottom and
% top values. The periodic flags are read from grid.bc.isPeriodic. The
% indices and values of a periodic axis are not used.
%
% Parameters:
% output
%         b : Right hand side with boundary conditions added
%
% input
%         b : Right hand side without boundary conditions added
%      grid : MOLE grid object with valid and bc.isPeriodic (periodic
%             flags for the x and y axes)
%         v : g (4x1 cell array of vectors for left, right, bottom, top
%             boundaries, resp.)
%        rl : indices of the entries of b on the left edge
%        rr : indices of the entries of b on the right edge
%        rb : indices of the entries of b on the bottom edge
%        rt : indices of the entries of b on the top edge
%             Each index vector has one entry per value of its edge in v.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% b = addScalarBC2Drhs(b, grid, v, rl, rr, rb, rt)
% b = addScalarBC2Drhs(b, grid, v, rl, rr, rb, rt, errorObj)
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
%

    if nargin < 8
        errorObj = MOLE_errors();
    end

    % Check whether the grid is valid before reading its fields
    if ~grid.valid
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC2Drhs', true);
    end

    % v holds one vector of values per edge, so it must be a cell array.
    if ~iscell(v) || any(size(v) ~= [4 1])
        params = 'v needs to be a 4x1 cell array';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC2Drhs', true, params);
    end

    % rhs for non-periodic boundary conditions (assumes data given in cell array)
    if ~grid.bc.isPeriodic(1)
        b(rl,1) = v{1}; % left boundary
        b(rr,1) = v{2}; % right boundary
    end

    if ~grid.bc.isPeriodic(2)
        b(rb,1) = v{3}; % bottom boundary
        b(rt,1) = v{4}; % top boundary
    end
end
