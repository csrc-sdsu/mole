function varargout = axis_fixtures(grid)
% PURPOSE
% Split a 2D or 3D grid fixture into the 1D grid of each axis.
%
% SYNTAX
% [x, y] = axis_fixtures(grid)
% [x, y, z] = axis_fixtures(grid)
%
% DESCRIPTION
% grid : A struct from grid_fixture2D or grid_fixture3D.
%
% Returns one 1D grid per axis, built the same way grad2D, div2D, grad3D,
% and div3D build them: the axis's cell count and spacing, its own periodic
% flag, and the topology and valid fields of the parent grid. Suites apply
% the 1D operators to these grids to form the expected 2D or 3D result.
% Raises MOLETests:InvalidInput if more outputs are requested than the grid
% has axes.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargout > grid.dim
        error('MOLETests:InvalidInput', ...
              'A %dD grid has only %d axes.', grid.dim, grid.dim);
    end
    % Field names for the cell count and spacing of the x, y, and z axes.
    countFields = {'m', 'n', 'o'};
    spacingFields = {'dx', 'dy', 'dz'};
    varargout = cell(1, grid.dim);
    for index = 1:grid.dim
        varargout{index} = struct('dim', 1, 'topology', grid.topology, ...
            'valid', grid.valid, 'm', grid.(countFields{index}), ...
            'dx', grid.(spacingFields{index}), ...
            'bc', struct('isPeriodic', grid.bc.isPeriodic(index)));
    end
end
