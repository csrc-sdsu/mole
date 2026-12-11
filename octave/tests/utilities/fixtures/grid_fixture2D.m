function grid = grid_fixture2D(m, n, px, py)
% PURPOSE
% Build a minimal two-dimensional grid struct for the operator suites.
%
% SYNTAX
% grid = grid_fixture2D(m, n, px, py)
%
% DESCRIPTION
% m, n   : Number of cells along x and y.
% px, py : Logical scalars; true makes that axis periodic.
%
% Sets only the fields grad2D, div2D, and lap2D read; no coordinate arrays
% are generated. The spacings are fixed at dx = .125 and dy = .23. Because
% they differ, an operator that swaps the axes gives a different result;
% pass different m and n for the same reason.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    grid = struct('dim', 2, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'dx', .125, 'dy', .23, ...
                  'bc', struct('isPeriodic', [px; py]));
end
