function paths = mole_test_setup()
% PURPOSE
% Find current MOLE sources and tests while excluding old_version folders.
%
% SYNTAX
% paths = mole_test_setup()
%
% DESCRIPTION
% Recursively adds current source and test-helper folders to the path.
% Returns sourceFiles for coverage and suiteFiles for portable test discovery.
% The ci folder contains reporting adapters and is not a portable suite.
% Raises MOLETests:DuplicateName if two current .m files on the path share a
% function name, because the copy that runs would depend on path order.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Resolve paths from this file, independent of the working directory.
    paths.tests = fileparts(mfilename('fullpath'));
    paths.src = fullfile(fileparts(paths.tests), 'src');
    % Stop early if the expected source tree is missing.
    if ~isfolder(paths.src)
        error('MOLETests:Setup', 'Missing source directory: %s', paths.src);
    end
    % Remove legacy paths from this checkout, leaving unrelated paths alone.
    entries = strsplit(path, pathsep);
    octaveRoot = [fileparts(paths.tests) filesep];
    for i = 1:numel(entries)
        % Match complete directory names with either path separator
        if strncmpi(entries{i}, octaveRoot, numel(octaveRoot)) && ...
                ~isempty(regexpi(entries{i}, '(^|[\\/])old_version([\\/]|$)', 'once'))
            rmpath(entries{i});
        end
    end
    % Collect .m files for coverage and discovery; exclude CI adapters
    [sourceDirs, paths.sourceFiles] = localWalk(paths.src, '');
    [testDirs, testFiles] = localWalk(paths.tests, fullfile(paths.tests, 'ci'));
    % Check before changing the path so a conflict leaves it untouched.
    localRequireUniqueNames([localOnPath(paths.sourceFiles, paths.src), ...
                             localOnPath(testFiles, paths.tests)]);
    % Add current source and test-helper folders to the search path
    localAddFolders(sourceDirs, paths.src);
    localAddFolders(testDirs, paths.tests);
    % Suite filenames start or end with "test", ignoring case
    paths.suiteFiles = {};
    for i = 1:numel(testFiles)
        [~, name] = fileparts(testFiles{i});
        if ~isempty(regexpi(name, '(^test|test$)', 'once'))
            paths.suiteFiles{end+1} = testFiles{i};
        end
    end
    % Keep discovery and coverage file lists in a consistent order.
    paths.suiteFiles = sort(paths.suiteFiles);
    paths.sourceFiles = sort(paths.sourceFiles);
end

function [folders, files] = localWalk(root, excluded)
    % Return folders for path setup and .m files for coverage or discovery.
    % Store the root before descendants to preserve parent-first ordering.
    folders = {root};
    files = {};
    entries = dir(root);
    for i = 1:numel(entries)
        name = entries(i).name;
        % Skip hidden entries (including . and ..) and legacy content.
        if isempty(name) || name(1) == '.' || strcmpi(name, 'old_version')
            continue;
        end
        % Keep full paths so later steps do not depend on the working folder.
        fullName = fullfile(root, name);
        % Skip the excluded subtree entirely, including its descendants.
        if strcmp(fullName, excluded)
            continue;
        end
        if entries(i).isdir
            % Accumulate the subdirectory's folders and source files.
            [children, childFiles] = localWalk(fullName, excluded);
            folders = [folders, children];
            files = [files, childFiles];
        else
            [~, ~, extension] = fileparts(name);
            % Ignore data files and other repository assets.
            if strcmpi(extension, '.m')
                files{end+1} = fullName;
            end
        end
    end
end

function localAddFolders(folders, root)
    % addpath prepends; reverse traversal puts parents before descendants.
    for i = numel(folders):-1:1
        if ~localIsScoped(folders{i}, root)
            addpath(folders{i});
        end
    end
end

function scoped = localIsScoped(folder, root)
    % Package, class, and private folders resolve through their parents.
    % They and their descendants are never direct search-path entries.
    % Inspect only components inside this root, not its ancestor folders.
    parts = regexp(folder(numel(root)+1:end), '[\\/]', 'split');
    scoped = false;
    for j = 1:numel(parts)
        if ~isempty(parts{j}) && (parts{j}(1) == '+' || parts{j}(1) == '@' || strcmp(parts{j}, 'private'))
            scoped = true;
            return;
        end
    end
end

function files = localOnPath(files, root)
    % Keep files whose folders become direct search-path entries.
    keep = true(size(files));
    for i = 1:numel(files)
        keep(i) = ~localIsScoped(fileparts(files{i}), root);
    end
    files = files(keep);
end

function localRequireUniqueNames(files)
    % Function names are case-insensitive on some file systems.
    names = cell(size(files));
    for i = 1:numel(files)
        [~, names{i}] = fileparts(files{i});
    end
    [sortedNames, order] = sort(lower(names));
    for i = 2:numel(sortedNames)
        if strcmp(sortedNames{i}, sortedNames{i-1})
            error('MOLETests:DuplicateName', ...
                  'Function %s is defined by more than one file:\n  %s\n  %s', ...
                  names{order(i)}, files{order(i-1)}, files{order(i)});
        end
    end
end

