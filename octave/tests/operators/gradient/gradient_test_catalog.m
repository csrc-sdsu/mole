function cases = gradient_test_catalog()
% PURPOSE
% Return the named gradient test cases without executing them.
%
% SYNTAX
% cases = gradient_test_catalog()
%
% DESCRIPTION
% Returns a scalar structure of zero-input function handles. Each field
% combines its suite name and case name. The same case functions are used
% by the portable runners and the CI reporting adapter.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Resolve suite folders from this file, independent of the working folder.
    testDir = fileparts(mfilename('fullpath'));
    addpath(testDir);
    addpath(fullfile(fileparts(testDir), 'gradient2D'));
    % This explicit list includes the 1D and 2D suites; extend it for new suites.
    suiteNames = {'test_grad', 'test_gradPeriodic', ...
                  'test_gradNonPeriodic', 'test_grad2D'};
    % Map report identifiers to handles that runners will execute later.
    cases = struct();
    for i = 1:numel(suiteNames)
        % false requests registered handles and counts without running cases.
        [~, total, functions] = feval(suiteNames{i}, false);
        % Reject missing or inconsistent registrations instead of skipping tests.
        if total == 0 || total ~= numel(functions)
            error('MOLETests:CountMismatch', ...
                  'Suite %s did not provide a nonempty case list.', suiteNames{i});
        end
        for j = 1:numel(functions)
            % Require callable handles rather than names or arbitrary values.
            if ~isa(functions{j}, 'function_handle')
                error('MOLETests:InvalidCase', 'Every case must be a function handle.');
            end
            % Remove scope prefixes such as suite>case from local-function names.
            caseName = regexprep(func2str(functions{j}), '^.*[>/]', '');
            % Qualify each case with its suite to distinguish shared case names.
            name = [suiteNames{i} '_' caseName];
            % Keep valid structure fields and prevent duplicate overwrites.
            if ~isvarname(name) || isfield(cases, name)
                error('MOLETests:InvalidCase', 'Invalid or duplicate case name: %s', name);
            end
            cases.(name) = functions{j};
        end
    end
end
