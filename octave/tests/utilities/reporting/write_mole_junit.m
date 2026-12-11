function write_mole_junit(report, filename)
% PURPOSE
% Write portable MOLE test results as UTF-8 JUnit XML.
%
% SYNTAX
% write_mole_junit(report, filename)
%
% DESCRIPTION
% report is the structure returned by run_mole_tests. filename is a nonempty
% character vector, relative to the working directory or an absolute path.
% Creates missing parent directories and replaces an existing report.
% Each result becomes one testcase with its name, duration, and diagnostics.
% Serializes existing results without executing tests or measuring coverage.
% Raises MOLETests:InvalidInput for an invalid filename and
% MOLETests:ReportWrite if the destination cannot be written.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Require a single nonempty character row as the output path.
    if ~ischar(filename) || isempty(filename) || ~isrow(filename)
        error('MOLETests:InvalidInput', 'filename must be a nonempty character vector.');
    end
    % An empty parent means a filename relative to the working directory.
    parent = fileparts(filename);
    % Create missing directories only when a parent path was supplied.
    if ~isempty(parent) && ~isfolder(parent)
        [ok, message] = mkdir(parent);
        if ~ok
            error('MOLETests:ReportWrite', 'Cannot create %s: %s', parent, message);
        end
    end
    % 'w' creates or truncates the file; the encoding is explicitly UTF-8.
    [fid, message] = fopen(filename, 'w', 'n', 'UTF-8');
    if fid < 0
        error('MOLETests:ReportWrite', 'Cannot open %s: %s', filename, message);
    end
    try
        % Derive totals from the case entries that will actually be written.
        results = report.results;
        total = numel(results);
        failures = sum(~[results.passed]);
        % Sum recorded case durations; this function does not time the run.
        duration = sum([results.duration]);
        fprintf(fid, '<?xml version="1.0" encoding="UTF-8"?>\n');
        % Results distinguish pass/fail only, so errors and skipped stay zero.
        fprintf(fid, ['<testsuite name="MOLE" tests="%d" failures="%d" ' ...
                      'errors="0" skipped="0" time="%.9f">\n'], ...
                      total, failures, duration);
        % Emit one testcase per result, with its recorded duration in seconds.
        for index = 1:total
            result = results(index);
            fprintf(fid, '  <testcase classname="MOLE" name="%s" time="%.9f"', ...
                    localXml(result.name), result.duration);
            % A passing case closes immediately and has no failure child.
            if result.passed
                fprintf(fid, '/>\n');
            else
                % Failure type holds the ID; message is an attribute and text.
                fprintf(fid, '>\n    <failure type="%s" message="%s">%s</failure>\n', ...
                        localXml(result.identifier), localXml(result.message), ...
                        localXml(result.message));
                fprintf(fid, '  </testcase>\n');
            end
        end
        fprintf(fid, '</testsuite>\n');
        % Inspect the stream before closing; close can reveal more write errors.
        [message, writeError] = ferror(fid);
    catch err
        % Close the file before rethrowing the original serialization error.
        fclose(fid);
        rethrow(err);
    end
    % Closing flushes buffered output; either write or close failure is fatal.
    closeStatus = fclose(fid);
    if writeError ~= 0 || closeStatus ~= 0
        error('MOLETests:ReportWrite', 'Cannot finish %s: %s', filename, message);
    end
end

function value = localXml(value)
    % Below code 32, XML allows only tab (9), LF (10), and CR (13).
    codes = double(value);
    value(codes < 32 & codes ~= 9 & codes ~= 10 & codes ~= 13) = [];
    % Escape '&' first so the references inserted below are not escaped again.
    value = strrep(value, '&', '&amp;');
    % Escape markup and quotes for use in attributes and element text.
    value = strrep(value, '<', '&lt;');
    value = strrep(value, '>', '&gt;');
    value = strrep(value, '"', '&quot;');
    value = strrep(value, '''', '&apos;');
    % Numeric references preserve tabs/newlines during attribute parsing.
    value = strrep(value, char(9), '&#9;');
    value = strrep(value, char(10), '&#10;');
    value = strrep(value, char(13), '&#13;');
end
