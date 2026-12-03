function caughtError = expect_mole_error(action, errorName, errors)
% PURPOSE
% Require an action to raise a specific MOLE error.
%
% SYNTAX
% caughtError = expect_mole_error(action, errorName)
% caughtError = expect_mole_error(action, errorName, errors)
%
% DESCRIPTION
% action    : Zero-input function handle calling the code under test.
% errorName : Expected catalog key without the MOLE: prefix, for example
%             'MOLE_ERR_OP_INVALID_ORDER'.
% errors    : Optional MOLE_errors logger that action passes to the code
%             under test. When supplied, the call must record exactly one
%             additional error and leave haveErrors() returning true.
%
% Fails an assertion if action raises nothing or raises a different
% identifier; an unrelated exception's identifier and message are included
% in the diagnostic. Returns the caught exception after all checks pass.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    checkLogger = nargin >= 3;
    % Compare against the starting count; the logger need not begin empty.
    if checkLogger
        before = errors.getNumErrors();
    end
    caught = false;
    caughtError = struct();
    try
        action();
    catch err
        caught = true;
        caughtError = err;
    end
    expectedId = ['MOLE:' errorName];
    % Fail here if nothing was thrown, before reading exception fields.
    assert(caught, ['Expected ' expectedId ' to be raised.']);
    assert(strcmp(caughtError.identifier, expectedId), ...
           sprintf('Expected %s; received "%s": %s', ...
                   expectedId, caughtError.identifier, caughtError.message));
    if checkLogger
        assert(isequal(errors.getNumErrors(), before + 1), ...
               'Expected exactly one newly recorded error.');
        assert(isequal(errors.haveErrors(), true), ...
               'The logger must report a recorded error.');
    end
end
