function grid = grid_fixture3D(m, n, o, flags)
% PURPOSE
% Build a minimal three-dimensional grid struct for the operator suites.
%
% SYNTAX
% grid = grid_fixture3D(m, n, o, flags)
%
% DESCRIPTION
% m, n, o : Number of cells along x, y, and z.
% flags   : Periodic flags, one logical per axis. They are stored in
%           bc.isPeriodic exactly as given and are not checked here, so the
%           error tests can pass a wrong count or type on purpose.
%
% Sets only the fields grad3D, div3D, and lap3D read; no coordinate arrays
% are generated. The spacings are fixed at dx = .125, dy = .23, and
% dz = .375. Because they differ, an operator that swaps two axes gives a
% different result; pass different m, n, and o for the same reason.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    grid = struct('dim', 3, 'topology', 'uniform', 'valid', true, ...
                  'm', m, 'n', n, 'o', o, 'dx', .125, 'dy', .23, 'dz', .375, ...
                  'bc', struct('isPeriodic', flags));
end
