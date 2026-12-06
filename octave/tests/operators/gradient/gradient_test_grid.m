function grid = gradient_test_grid(m, dx, isPeriodic)
% PURPOSE
% Build a minimal one-dimensional grid struct for the gradient tests.
% SYNTAX
% grid = gradient_test_grid(m, dx, isPeriodic)
% DESCRIPTION
% Sets only the fields grad reads: valid, m (number of cells), dx (step
% size), and bc.isPeriodic. Tests that need a complete grid build it with
% validateGrid instead.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    grid = struct('m', m, 'dx', dx, 'valid', true, ...
                  'bc', struct('isPeriodic', isPeriodic));
end
