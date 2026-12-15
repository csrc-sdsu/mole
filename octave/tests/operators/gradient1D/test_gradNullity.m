function [passed, total, testFunctions] = test_gradNullity(runTests)
% PURPOSE
% Test the nullity property: the one-dimensional gradient maps a constant
% field to zero.
%
% SYNTAX
% test_gradNullity()
% [passed, total] = test_gradNullity()
% [~, total, testFunctions] = test_gradNullity(false)
%
% DESCRIPTION
% Builds nonperiodic operators with grad at orders 2, 4, 6, and 8 and
% requires the derivative of a constant to vanish at every face, including
% both boundary faces.
% Runs named cases in GNU Octave (MATLAB compatible) and reports every result.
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
        @testNullityOfGradient};
    total = numel(testFunctions);
    if ~runTests
        passed = 0;
        return;
    end
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testNullityOfGradient()
    % A constant field has zero derivative, so G*field must vanish everywhere.
    ks = [2, 4, 6, 8];  % Orders of accuracy to test.
    tol = 1e-10;
    for k = ks
        % grad requires at least 2*k cells; 2*k + 1 satisfies that.
        m = 2*k+1;
        dx = 1/m;

        % A nonperiodic grid makes grad return the (m+1) x (m+2) operator,
        % which acts on the m cell centers plus the two boundary values.
        G = grad(k, grid_fixture1D(m, dx, false));
        field = ones(m+2, 1);
        sol = G*field;

        assert(norm(sol) < tol, ...
               sprintf('Nullity test failed for k = %d: norm(sol) = %.3g, tol = %.3g.', ...
                       k, norm(sol), tol));
    end
end
