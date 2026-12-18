function [Al, Ar] = addScalarBC1Dlhs(k, grid, errorObj)
% PURPOSE
% This function uses geometry and boundary type conditions to create
% modifications of matrix A associated to each of the boundary faces.
%
% DESCRIPTION
% The boundary conditions have the form
%                              a0 u + b0 du/dn = g,
% where grid.bc.dc holds a0 and grid.bc.nc holds b0. a0 is placed on the
% diagonal of the boundary row. b0 multiplies the row of the nonperiodic
% gradient at that boundary face. du/dn is the outward normal derivative, so
% the left boundary uses -b0.
%
% Parameters:
% output
%        Al : modification of matrix A due to left boundary condition
%             (grid.m+2 by grid.m+2, nonzero only in the first row)
%        Ar : modification of matrix A due to right boundary condition
%             (grid.m+2 by grid.m+2, nonzero only in the last row)
%
% input
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, dx, valid, bc.dc, and bc.nc.
%             grid.bc.dc holds the Dirichlet coefficients and grid.bc.nc
%             the Neumann coefficients (2x1 vectors for left and right
%             vertices, resp.). The grid needs at least 2*k cells.
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [Al, Ar] = addScalarBC1Dlhs(k, grid)
% [Al, Ar] = addScalarBC1Dlhs(k, grid, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC1Dlhs', true);
    end

    % A 2D or 3D grid has 4 or 6 coefficients, which this 1D function
    % would misread, so require exactly one left and one right value.
    if ~isequal(size(grid.bc.dc), [2 1])
        params = 'grid.bc.dc needs to be a 2x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1Dlhs', true, params);
    end
    if ~isequal(size(grid.bc.nc), [2 1])
        params = 'grid.bc.nc needs to be a 2x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1Dlhs', true, params);
    end

    m = grid.m;
    dc = grid.bc.dc;
    nc = grid.bc.nc;

    % Dirichlet coefficient
    Al = sparse(m+2, m+2);
    Ar = sparse(m+2, m+2);
    if dc(1,1) ~= 0; Al(1,1) = dc(1,1); end
    if dc(2,1) ~= 0; Ar(end,end) = dc(2,1); end

    % Neumann coefficient
    % Bl and Br are m+2 by m+1, so they need the m+1 by m+2 nonperiodic
    % gradient. grad would return the m by m periodic operator when
    % grid.bc.isPeriodic is true so gradNonPeriodic is called directly
    % It also checks k and grid.m >= 2*k. Both boundaries use the same
    % gradient so it is built once
    Bl = sparse(m+2, m+1);
    Br = sparse(m+2, m+1);
    Gl = gradNonPeriodic(k, grid, errorObj);
    Gr = Gl;
    if nc(1,1) ~= 0; Bl(1,1) = -nc(1,1); end
    if nc(2,1) ~= 0; Br(end,end) = nc(2,1); end


    % Robin coefficients
    Al = Al + Bl*Gl;
    Ar = Ar + Br*Gr;
end
