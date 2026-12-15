function grid = polynomial_test_grid(m, dx, n, dy, o, dz)
% PURPOSE
% Construct a uniform, nonperiodic grid fixture for the polynomial suites.
%
% SYNTAX
% grid = polynomial_test_grid(m, dx)
% grid = polynomial_test_grid(m, dx, n, dy)
% grid = polynomial_test_grid(m, dx, n, dy, o, dz)
%
% DESCRIPTION
% Supplies the dim, topology, valid, cell-count, spacing, and bc.isPeriodic
% fields read by grad, grad2D, grad3D, div, div2D, div3D, lap, lap2D, and
% lap3D. Arguments follow the order of the older operator signatures, such as
% div2D(k, m, dx, n, dy), so the number of count/spacing pairs supplied
% selects the dimension. Every axis is nonperiodic, matching the older
% calls made without boundary coefficients.
% Coordinate arrays are not generated: the suites build their own fields.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Each axis needs both a cell count and a spacing.
    if ~any(nargin == [2, 4, 6])
        error('MOLETests:InvalidInput', ...
              'polynomial_test_grid expects 2, 4, or 6 inputs (count/spacing pairs).');
    end
    dim = nargin / 2;
    % One logical flag per axis, all false. The 2D and 3D operators reject
    % numeric 0/1 flags.
    grid = struct('dim', dim, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'dx', dx, ...
                  'bc', struct('isPeriodic', false(1, dim)));
    if dim >= 2
        grid.n = n;
        grid.dy = dy;
    end
    if dim == 3
        grid.o = o;
        grid.dz = dz;
    end
end
