function cases = mole_test_catalog()
% PURPOSE
% Discover every current portable MOLE test case under tests.
%
% SYNTAX
% cases = mole_test_catalog()
%
% DESCRIPTION
% Finds suites whose filenames start or end with test, case-insensitively.
% Each suite exposes [passed,total,functions] = suite(false) for discovery.
% Returns named zero-input case handles without executing test bodies.
% Raises an error for unsupported or empty suites instead of skipping them.
% Each case name, suite_case, must be a unique valid identifier of at most
% namelengthmax (63) characters; otherwise raises MOLETests:InvalidCase.
% old_version folders and the utilities folder are excluded by setup.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Configure current paths and collect suites using the setup exclusions.
    paths = mole_test_setup();
    % Missing tests must not be mistaken for a successful test run.
    if isempty(paths.suiteFiles)
        error('MOLETests:NoTests', 'No current test suites were found.');
    end
    % Map unique case names to handles that the runners can invoke later.
    % Setup has already rejected duplicate file names across the tree.
    cases = struct();
    for i = 1:numel(paths.suiteFiles)
        file = paths.suiteFiles{i};
        [folder, name] = fileparts(file);
        % Ensure calls by name reach this exact file, not a shadowing copy.
        addpath(folder);
        if ~strcmp(which(name), file)
            error('MOLETests:Setup', 'Suite %s resolved to the wrong file.', name);
        end
        % Require the input/output interface used by discovery.
        if nargin(name) < 1 || nargout(name) < 3
            error('MOLETests:UnsupportedSuite', ...
                  'Suite %s must expose [passed,total,functions] = %s(false).', file, name);
        end
        % Request handles and counts without executing the registered cases.
        [~, total, functions] = feval(name, false);
        % Reject empty case lists and inconsistent registration counts.
        if ~iscell(functions) || isempty(functions) || total ~= numel(functions)
            error('MOLETests:CountMismatch', 'Invalid or empty case list in %s.', file);
        end
        for j = 1:numel(functions)
            % Every registered entry must be a callable function handle.
            if ~isa(functions{j}, 'function_handle')
                error('MOLETests:InvalidCase', 'Invalid case handle in %s.', file);
            end
            % Remove scope prefixes from local function names.
            caseName = regexprep(func2str(functions{j}), '^.*[>/]', '');
            % Prefix each case with its suite name to distinguish shared names.
            key = [name '_' caseName];
            % Keys become structure field names, so they must fit within
            % namelengthmax (63 characters) to stay valid in MATLAB compatible
            % environments. GNU Octave's isvarname does not check the length,
            % so check it here to catch a long name before CI does.
            if numel(key) > namelengthmax
                error('MOLETests:InvalidCase', ...
                      'Case name %s has %d characters; the limit is %d. Shorten the suite or case name.', ...
                      key, numel(key), namelengthmax);
            end
            % Catalog keys must be valid identifiers and unique across suites.
            if ~isvarname(key) || isfield(cases, key)
                error('MOLETests:InvalidCase', 'Invalid or duplicate case name: %s', key);
            end
            % Store the handle only; the selected runner executes it later.
            cases.(key) = functions{j};
        end
    end
end
