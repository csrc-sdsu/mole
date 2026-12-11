function grid = grid_fixture1D(m, dx, isPeriodic)
% PURPOSE
% Build a minimal one-dimensional grid struct for the operator suites.
%
% SYNTAX
% grid = grid_fixture1D(m, dx, isPeriodic)
%
% DESCRIPTION
% m          : Number of cells.
% dx         : Cell width (step size).
% isPeriodic : Logical scalar; true makes grad, div, and lap return their
%              periodic operator.
%
% Sets only the fields grad, div, and lap read: valid, m, dx, and
% bc.isPeriodic, so the suites do not depend on validateGrid. Tests that
% need a complete grid build it with validateGrid instead.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    grid = struct('m', m, 'dx', dx, 'valid', true, ...
                  'bc', struct('isPeriodic', isPeriodic));
end
