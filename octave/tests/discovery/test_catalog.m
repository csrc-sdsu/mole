function [passed, total, testFunctions] = test_catalog(runTests)
% PURPOSE
% Test the case-name length limit of the portable test catalog.
%
% SYNTAX
% test_catalog()
% [passed, total] = test_catalog()
% [~, total, testFunctions] = test_catalog(false)
%
% DESCRIPTION
% Checks that mole_test_catalog accepts a case name of exactly namelengthmax
% characters and rejects a longer one with MOLETests:InvalidCase.
% A suite with an over-length name cannot live in the real test tree, since
% it would stop every run, so each case builds a temporary tree with copies
% of the current catalog and setup files and a single probe suite. The real
% tree is never changed, and the search path is restored after each case.
% Passing false lists case handles without executing them.
% Without output arguments, raises MOLETests:Failed if any case fails.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1
        runTests = true;
    elseif ~islogical(runTests) || ~isscalar(runTests)
        error('MOLETests:InvalidInput', 'runTests must be a logical scalar.');
    end
    % Register cases for discovery and normal suite execution.
    testFunctions = {@testNameAtLimit, @testNameOverLimit};
    total = numel(testFunctions);
    passed = 0;
    % Discovery returns handles and counts without executing case bodies.
    if ~runTests
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testNameAtLimit()
    % A name of exactly namelengthmax characters is registered unchanged.
    [key, cleanup] = probe_tree(namelengthmax);
    % The probe tree's copy of the catalog is first on the path.
    cases = mole_test_catalog();
    assert(isequal(fieldnames(cases), {key}), ...
           'A case name at the length limit was not registered.');
end

function testNameOverLimit()
    % One character over the limit is rejected before the identifier check,
    % so the diagnostic names the length rather than an invalid name.
    [~, cleanup] = probe_tree(namelengthmax+1);
    caught = false;
    try
        % The probe tree's copy of the catalog is first on the path.
        mole_test_catalog();
    catch err
        caught = true;
        assert(strcmp(err.identifier, 'MOLETests:InvalidCase'), ...
               'Expected MOLETests:InvalidCase, received %s.', err.identifier);
        expected = sprintf('has %d characters; the limit is %d', ...
                           namelengthmax+1, namelengthmax);
        assert(~isempty(strfind(err.message, expected)), ...
               'The diagnostic does not report the length: %s', err.message);
    end
    assert(caught, 'A case name over the length limit was accepted.');
end

function [key, cleanup] = probe_tree(keyLength)
    % Build a temporary octave/src and octave/tests tree whose only suite
    % registers one case with a catalog key of keyLength characters, then put
    % that tree's copy of the catalog first on the path. The caller keeps
    % cleanup until its case finishes, which restores the path and deletes
    % the tree.
    suiteName = 'test_catalog_probe';
    % The key is suiteName, an underscore, and the case name.
    caseName = ['probe' repmat('x', 1, keyLength-numel(suiteName)-1-numel('probe'))];
    key = [suiteName '_' caseName];
    root = tempname();
    % Save the path now; the cleanup function runs later and must not read it
    % then. Create cleanup before any change, so a failed step still restores.
    originalPath = path();
    cleanup = onCleanup(@() restore_path(originalPath, root));
    testsDir = fullfile(root, 'octave', 'tests');
    utilitiesDir = fullfile(testsDir, 'utilities');
    % Setup requires the src folder; an empty one leaves nothing to cover.
    mkdir(fullfile(root, 'octave', 'src'));
    mkdir(utilitiesDir);
    mkdir(fullfile(testsDir, 'probe'));
    % Copy the current catalog and setup from this tree's utilities folder,
    % found from this file's location rather than from the search path.
    realUtilities = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'utilities');
    copyfile(fullfile(realUtilities, 'mole_test_catalog.m'), utilitiesDir);
    copyfile(fullfile(realUtilities, 'mole_test_setup.m'), utilitiesDir);
    write_probe_suite(fullfile(testsDir, 'probe', [suiteName '.m']), suiteName, caseName);
    % addpath prepends, so calls by name reach the copies in the probe tree.
    addpath(utilitiesDir);
end

function write_probe_suite(filename, suiteName, caseName)
    % Write a minimal suite with the discovery interface and one empty case.
    % Discovery only lists the case; it is never executed.
    lines = {sprintf('function [passed, total, testFunctions] = %s(runTests)', suiteName), ...
             sprintf('    testFunctions = {@%s};', caseName), ...
             '    total = numel(testFunctions);', ...
             '    passed = 0;', ...
             'end', ...
             sprintf('function %s()', caseName), ...
             'end'};
    fid = fopen(filename, 'w');
    assert(fid >= 0, 'Cannot write the probe suite %s.', filename);
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end

function restore_path(originalPath, root)
    % Restore the path first so the real catalog and setup resolve again,
    % then drop any cached probe copies and delete the temporary tree.
    path(originalPath);
    clear('mole_test_catalog', 'mole_test_setup', 'test_catalog_probe');
    if isfolder(root)
        rmdir(root, 's');
    end
end
