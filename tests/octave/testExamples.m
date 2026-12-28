% Runs the scripts in examples/octave, each in its own Octave without a display, and fails if one stops with an error.

% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.

function testExamples ()
endfunction


%!function files = scripts_in (folder)
%!  files = {};
%!  entries = dir (folder);
%!  for i = 1:numel (entries)
%!    name = entries(i).name;
%!    if (entries(i).isdir && name(1) != ".")
%!      files = [files, scripts_in(fullfile (folder, name))];
%!    elseif (regexp (name, '\.m$'))
%!      files{end+1} = fullfile (folder, name);
%!    endif
%!  endfor
%!endfunction


%!test
%!  % Functions that the other examples call with arguments.
%!  functions = {"genCurvGrid", "wave1D_solver", "wave1D_solver_fd", ...
%!               "finite_diff_two_way_wave_eq", ...
%!               "finite_diff_two_way_wave_eq_neumann", ...
%!               "mimetic_diff_two_way_wave_eq", ...
%!               "mimetic_diff_two_way_wave_eq_neumann"};
%!
%!  % Each of these takes about a minute or more.
%!  slow = {"convection_diffusion3D", "curvConvergenceTest", ...
%!          "cylinder_flow_2D", "helmholtz2D_wifi", "richards", ...
%!          "elliptic3DXDirichletYDirichletZDirichlet", ...
%!          "elliptic3DXDirichletYPerZNeumann", ...
%!          "elliptic3DXDirichletYPerZPer", ...
%!          "elliptic3DXDirichletYPeriodicZPeriodic", ...
%!          "elliptic3DXNeumannYPeriodicZPeriodic"};
%!
%!  files = scripts_in ("../../examples/octave");
%!  assert (! isempty (files));
%!  failed = {};
%!
%!  for i = 1:numel (files)
%!    [folder, name] = fileparts (files{i});
%!    if (any (strcmp (name, [functions, slow])))
%!      continue;
%!    endif
%!
%!    code = sprintf (["graphics_toolkit gnuplot; " ...
%!                     "set (0, 'defaultfigurevisible', 'off'); " ...
%!                     "cd ('%s'); %s"], folder, name);
%!    [status, output] = system ( ...
%!        sprintf ('octave --no-gui --quiet --eval "%s" 2>&1', code));
%!    if (status != 0)
%!      failed{end+1} = sprintf ("%s:\n%s", files{i}, output);
%!    endif
%!  endfor
%!
%!  assert (isempty (failed), "%s", strjoin (failed, "\n"));
