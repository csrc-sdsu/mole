function paths = gradient_test_setup()
% PURPOSE
% Add gradient sources and test helpers to the GNU Octave search path.
% SYNTAX
% paths = gradient_test_setup()
% DESCRIPTION
% Assumes this helper is stored in octave/tests/operators/gradient.
% Moves up three parent folders to locate octave, then finds its src folder.
% Adds that source tree and this test folder to the search path.
% Returns paths.tests (this helper's folder) and paths.src (octave/src).
% Checks that the required function and class names can be resolved.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Use this file's location so setup works from any working directory.
    paths.tests = fileparts(mfilename('fullpath'));
    % From gradient, the three parent folders are operators, tests, octave.
    octaveDir = fileparts(fileparts(fileparts(paths.tests)));
    paths.src = fullfile(octaveDir, 'src');
    % Stop before changing the path if the expected source tree is missing.
    if ~isfolder(paths.src)
        error('MOLETests:Setup', 'Place these tests in octave/tests/operator/gradient beside octave/src.');
    end
    % genpath builds a recursive path list; this does not filter old_version.
    addpath(genpath(paths.src));
    % Add this test folder so its helper functions are callable by name.
    addpath(paths.tests);
    % Both the gradient operators and their logger/grid dependencies are needed.
    required = {'grad', 'gradPeriodic', 'gradNonPeriodic', ...
                'MOLE_errors', 'validateGrid'};
    for i = 1:numel(required)
        % Check name visibility, not implementation correctness or version.
        % An empty result identifies a missing dependency before tests start.
        if isempty(which(required{i}))
            error('MOLETests:Setup', 'Required function or class %s is not on the MATLAB or Octave path.', required{i});
        end
    end
end
