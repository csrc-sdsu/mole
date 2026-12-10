function [passed, total, testFunctions] = testLaplacian(runTests)
% PURPOSE
% Test that the one-dimensional Laplacian annihilates a constant field.
% SYNTAX
% testLaplacian()
% [passed, total] = testLaplacian()
% [~, total, testFunctions] = testLaplacian(false)
% DESCRIPTION
% Builds nonperiodic operators with lap at orders 2, 4, 6, and 8 and
% requires the second derivative of a constant to vanish at every center,
% including the two zero boundary rows.
% Runs named cases in MATLAB or GNU Octave and reports every result.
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
    testFunctions = { ...
        @testNullityOfLaplacian};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testNullityOfLaplacian()
    % A constant field has zero second derivative, so L*field must vanish
    % everywhere.
    ks = [2, 4, 6, 8];  % Different orders of accuracy
    tol = 1e-10;

    for k = ks
        % lap requires at least 2*k + 1 cells; this is that minimum.
        m = 2 * k + 1;
        dx = 1 / m;

        % Supply the fields lap needs; a nonperiodic grid makes lap return the
        % (m+2) x (m+2) operator acting on the m cell centers plus the two
        % boundary values.
        grid = struct('m', m, 'dx', dx, 'valid', true, ...
                      'bc', struct('isPeriodic', false));
        L = lap(k, grid);

        field = ones(m + 2, 1);

        sol = L * field;

        assert(norm(sol) < tol, ...
               sprintf('Nullity test failed for k = %d: norm(sol) = %.3g, tol = %.3g.', ...
                       k, norm(sol), tol));
    end
end
