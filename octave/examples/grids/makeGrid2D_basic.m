%% Construct a Two-Dimensional Grid with a Periodic Axis
%
% Build a uniform grid whose x axis is periodic and whose y axis has
% boundaries. The periodic flags are an input of the grid, one per axis
% and ordered x then y, and validation keeps them as supplied.

% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------

clear; clc;

%% Library Paths
exampleDir = fileparts(mfilename('fullpath'));
octaveDir = fileparts(fileparts(exampleDir));
addpath(fullfile(octaveDir, 'src', 'grids'));
addpath(fullfile(octaveDir, 'src', 'sys'));

% Report unexpected results through the MOLE error catalog.
exampleErrors = MOLE_errors();

%% Problem Parameters
% dim = 2, m = n = 3 cells, and dx = dy = 1 give the domain [0, 3]^2.
% isPeriodic holds one flag per axis, ordered x then y: the x direction
% wraps around and the y direction has boundaries. The boundary
% coefficients are not grid fields; they go to makeBC(alpha, beta, grid).

%% Grid Setup
% A top-level isPeriodic is a shorthand for bc.isPeriodic, the field the
% operators read, so this call is the same as passing
% 'bc', struct('isPeriodic', [true; false]).
grid = makeGrid('dim', 2, 'm', 3, 'n', 3, 'dx', 1, 'dy', 1, ...
                'topology', 'uniform', 'isPeriodic', [true; false]);

%% Validation
if ~(isequal(grid.dim, 2))
    details = sprintf('Expected dimension %s; received %s.', mat2str(2), mat2str(grid.dim));
    exampleErrors.log_error('MOLE_ERR_INVALID_GRID_DIM', 'makeGrid2D_basic', true, details);
end
if ~(isequal(grid.topology, 'uniform'))
    details = 'Expected topology ''uniform''; periodicity is not a topology.';
    exampleErrors.log_error('MOLE_ERR_INVALID_GRID_TOPOLOGY', 'makeGrid2D_basic', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [true; false]))
    details = 'Periodic boundary flags do not match the expected flags for this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', 'makeGrid2D_basic', true, details);
end
if isfield(grid, 'isPeriodic')
    details = 'The isPeriodic shorthand must be folded into grid.bc.isPeriodic.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', 'makeGrid2D_basic', true, details);
end
[expectedX, expectedY] = ndgrid(0:3, 0:3);
if ~(isequal(grid.nodes.X, expectedX))
    details = 'Nodal coordinates do not match the expected values for this example.';
    exampleErrors.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', 'makeGrid2D_basic', true, details);
end
if ~(isequal(grid.nodes.Y, expectedY))
    details = 'Nodal coordinates do not match the expected values for this example.';
    exampleErrors.log_error('MOLE_ERR_INVALID_NODAL_COORDINATES', 'makeGrid2D_basic', true, details);
end

%% Results
fprintf('Grid built OK, nodes.X is %d x %d.\n', size(grid.nodes.X));
fprintf('Topology: %s\n', grid.topology);
fprintf('Periodic in x: %d\n', grid.bc.isPeriodic(1));
fprintf('Periodic in y: %d\n', grid.bc.isPeriodic(2));

