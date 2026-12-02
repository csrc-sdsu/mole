function caughtError = expect_gradient_error(action, errors, errorName)
% PURPOSE
% Require an invalid gradient input to raise a recorded MOLE error.
% SYNTAX
% caughtError = expect_gradient_error(action, errors, errorName)
% DESCRIPTION
% action    : Zero-input handle calling the gradient operation under test.
% errors    : MOLE_errors logger supplied to that operation.
% errorName : Expected catalog key without the MOLE: prefix.
%
% Requires the expected exception, exactly one additional logged error, and
% haveErrors() returning true. Returns the captured error details only after
% all assertions pass.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    % Compare against the starting count; the logger need not begin empty.
    before = errors.getNumErrors();
    % Track whether the action throws separately from its error details.
    caught = false;
    caughtError = struct();
    % Invoke the operation without arguments and retain any thrown error.
    try
        action();
    catch err
        caught = true;
        caughtError = err;
    end
    % Convert the catalog key into the full namespaced exception identifier.
    expectedId = ['MOLE:' errorName];
    % Fail here if nothing was thrown, before accessing exception fields.
    assert(caught, ['Expected ' expectedId ' to be raised.']);
    % An unrelated exception must fail the test; include its ID and message.
    assert(strcmp(caughtError.identifier, expectedId), ...
           sprintf('Expected %s; received "%s": %s', ...
                   expectedId, caughtError.identifier, caughtError.message));
    % Throwing the right exception must also record exactly one MOLE error.
    assert(isequal(errors.getNumErrors(), before + 1), 'Expected exactly one newly recorded error.');
    % Check that the logger status agrees with the updated error count.
    assert(isequal(errors.haveErrors(), true), 'The logger must report a recorded error.');
end
