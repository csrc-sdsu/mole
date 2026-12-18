function [A, b] = addScalarBC1D(A, b, k, grid, v, errorObj)
% PURPOSE
% This function assumes that the unknown u, which represents the discrete
% solution of the continuous second-order 1D PDE
%                                   L u = f,
% with continuous boundary condition
%                              a0 u + b0 du/dn = g,
% is given at the 1D cell centers and boundary face centers. Furthermore,
% all discrete calculations are performed at the 1D cell centers and boundary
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
% validateGrid sets grid.bc.isPeriodic to true when the boundary
% coefficients grid.bc.dc and grid.bc.nc are all zero.
%
% grid.bc.dc, grid.bc.nc, and v are each 2x1 vectors ordered [left; right],
% giving a0, b0, and g respectively at the left and right boundary of the
% 1D domain.
%
% The code assumes the following assertions:
% assert(k >= 2, 'k >= 2');
% assert(mod(k, 2) == 0, 'k % 2 = 0');
% assert(k <= 8, 'k <= 8');
% assert(grid.m >= 2*k, ['grid.m >= ' num2str(2*k) ' for k = ' num2str(k)]);
% They apply to a nonperiodic grid, where gradNonPeriodic, reached through
% addScalarBC1Dlhs, checks them and reports a MOLE error when one fails.
%
% Parameters:
% output
%         A : Linear operator with boundary conditions added
%         b : Right hand side with boundary conditions added
%
% input
%         A : Linear operator without boundary conditions added. On a
%             nonperiodic grid it must be grid.m+2 by grid.m+2.
%         b : Right hand side without boundary conditions added, a column
%             or row vector. Its shape is kept.
%         k : Order of accuracy: 2, 4, 6, or 8
%      grid : MOLE grid object with m, dx, valid, bc.dc, bc.nc, and
%             bc.isPeriodic. grid.bc.dc holds a0 and grid.bc.nc holds b0
%             (2x1 vectors for left and right vertices, resp.)
%         v : g (2x1 vector for left and right vertices, resp.)
%  errorObj : (optional) MOLE_errors object that records errors.
%             A new MOLE_errors object is used when omitted.
%
% SYNTAX
% [A, b] = addScalarBC1D(A, b, k, grid, v)
% [A, b] = addScalarBC1D(A, b, k, grid, v, errorObj)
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
        errorObj.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', 'BC1D', true);
    end

    % verify grid.bc sizes and square linear system
    if ~isequal(size(grid.bc.dc), [2 1])
        params = 'grid.bc.dc needs to be a 2x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1D', true, params);
    end
    if ~isequal(size(grid.bc.nc), [2 1])
        params = 'grid.bc.nc needs to be a 2x1 vector';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1D', true, params);
    end
    if size(A,1) ~= size(A,2)
        params = 'A needs to be a square matrix';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1D', true, params);
    end
    if size(A,2) ~= numel(b)
        params = 'b size is not equal to A columns';
        errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1D', true, params);
    end


    if ~grid.bc.isPeriodic
        % verify non-periodic boundata data size
        if ~isequal(size(v), [2 1])
            params = 'v needs to be a 2x1 vector';
            errorObj.log_error('MOLE_ERR_INVALID_ARGS', 'BC1D', true, params);
        end
        % A must hold the m cell centers and the two boundary values, the
        % size of the boundary matrices that addScalarBC1Dlhs returns.
        % A periodic system has only the m cell centers, so this check is
        % made only on a nonperiodic grid.
        if size(A, 1) ~= grid.m + 2
            params = sprintf('A is %dx%d; a grid with m = %d needs %dx%d', ...
                             size(A, 1), size(A, 2), grid.m, grid.m + 2, grid.m + 2);
            errorObj.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', 'BC1D', true, params);
        end
        % remove first and last rows of A
        vec = sparse(2,1);
        vec(1) = 1;
        vec(2) = size(A,1);
    
        [rows,cols,s] = find(A(vec,:));
        A = A - sparse(vec(rows), cols, s, size(A,1), size(A,2));
    
        % remove first and last coefficients of right-hand-side vector b
        b(vec) = 0;
        
        [Abcl,Abcr] = addScalarBC1Dlhs(k, grid, errorObj);
        A = A + Abcl + Abcr;
        b = addScalarBC1Drhs(b, v, vec);
    end
end
