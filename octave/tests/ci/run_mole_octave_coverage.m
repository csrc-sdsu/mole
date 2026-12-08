function report = run_mole_octave_coverage(mocovRoot)
% PURPOSE
% Run the current Octave tests once and write JUnit and line coverage XML.
%
% SYNTAX
% report = run_mole_octave_coverage(mocovRoot)
%
% DESCRIPTION
% mocovRoot is the root of the pinned MOcov checkout. Report paths are
% relative to the MOLE repository root. Failing cases raise an error after
% both reports are written. Use a fresh Octave process for each run.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    ciDir = fileparts(mfilename('fullpath'));
    testsDir = fileparts(ciDir);
    octaveDir = fileparts(testsDir);
    repoDir = fileparts(octaveDir);
    srcDir = fullfile(octaveDir, 'src');
    mocovDir = fullfile(mocovRoot, 'MOcov');
    if ~isfile(fullfile(mocovDir, 'mocov.m'))
        error('MOLETests:CoverageSetup', 'MOcov not found in %s.', mocovDir);
    end
    previousPath = path();
    restorePath = onCleanup(@() path(previousPath));
    addpath(mocovDir);

    junitFile = fullfile(repoDir, 'test-results', 'octave-results.xml');
    coverageDir = fullfile(repoDir, 'code-coverage');
    if ~isfolder(coverageDir)
        [ok, message] = mkdir(coverageDir);
        if ~ok
            error('MOLETests:CoverageSetup', '%s', message);
        end
    end
    coverageFile = fullfile(coverageDir, 'octave-coverage.xml');
    % The callback is a local function, not a nested one, because Octave
    % does not run onCleanup in a nested function or in its parent.
    report = mocov('-cover', srcDir, '-cover_exclude', 'old_version', ...
        '-cover_method', 'file', '-cover_xml_file', coverageFile, ...
        '-expression', @() runInstrumentedTests(srcDir, testsDir, junitFile));

    % Keep the failure outside the callback so MOcov can write coverage.
    if ~report.ok
        error('MOLETests:Failed', '%d of %d tests failed.', ...
              report.failed, report.total);
    end
end

function testReport = runInstrumentedTests(srcDir, testsDir, junitFile)
    % MOcov prepends a temporary source tree before calling this function.
    instrumentedSrc = fileparts(fileparts(which('makeGrid')));
    if isempty(instrumentedSrc) || strcmp(instrumentedSrc, srcDir)
        error('MOLETests:CoverageSetup', 'Instrumented sources not found.');
    end

    % Setup finds src beside tests relative to its own file. Give it a
    % temporary copy of tests with instrumented sources as its sibling.
    scratch = tempname();
    [ok, message] = mkdir(scratch);
    if ~ok
        error('MOLETests:CoverageSetup', '%s', message);
    end
    callbackPath = path();
    cleanup = onCleanup(@() removeScratch(scratch, callbackPath));
    stagedSrc = fullfile(scratch, 'src');
    stagedTests = fullfile(scratch, 'tests');
    copyRequired(instrumentedSrc, stagedSrc);
    copyRequired(testsDir, stagedTests);

    % The logger reads errors.json beside MOLE_errors.m at runtime.
    % MOcov instruments .m files and does not copy this data file.
    copyRequired(fullfile(srcDir, 'sys', 'errors.json'), ...
                 fullfile(stagedSrc, 'sys', 'errors.json'));
    addpath(stagedTests);
    if ~strcmp(which('run_mole_tests'), ...
               fullfile(stagedTests, 'run_mole_tests.m'))
        error('MOLETests:CoverageSetup', 'Staged test runner is shadowed.');
    end
    testReport = run_mole_tests(junitFile);
end

function copyRequired(source, destination)
    [ok, message] = copyfile(source, destination);
    if ~ok
        error('MOLETests:CoverageSetup', 'Cannot copy %s: %s', source, message);
    end
end

function removeScratch(folder, previousPath)
    path(previousPath);
    confirm_recursive_rmdir(false, 'local');
    rmdir(folder, 's');
end
