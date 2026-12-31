%% 1D Poisson with Robin Boundaries at Both Ends
%
% Solve the boundary value problem
%
%     -u'' = pi^2*sin(pi*x),  0 < x < 1,
%     a*u(0) + u'(0) = c,  b*u(1) + u'(1) = d,
%
% whose exact solution is u(x) = sin(pi*x) + E*x + F, with
% E = (b*c - a*d - (a + b)*pi)/(b - a*(b + 1)) and
% F = (d - (b + 1)*c + (b + 2)*pi)/(b - a*(b + 1)).
%
% Taken from https://www.scirp.org/journal/paperinformation?paperid=50586
%
% With a = -200, b = 400, c = 10 and d = 15 this gives E = (35 - pi)/403
% and F = (402*pi - 3995)/80600.
%
% Both sides mix a value and a slope, so both have nonzero alpha and beta.
% Note that alpha is allowed to be negative; nothing in the boundary
% condition requires a particular sign.
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------

close all; clc;

%% Library Paths
exampleDir = fileparts(mfilename('fullpath'));
octaveDir = fileparts(fileparts(fileparts(exampleDir)));
addpath(fullfile(octaveDir, 'src', 'grids'));
addpath(fullfile(octaveDir, 'src', 'sys'));
addpath(fullfile(octaveDir, 'src', 'operators'));
addpath(fullfile(octaveDir, 'src', 'boundaries'));

% Report unexpected results through the MOLE error catalog.
exampleErrors = MOLE_errors();

%% Problem Parameters
k = 2;          % Order of accuracy.
bvp = 6;        % Figure number, kept from the original test numbering.
m = 20;         % Cells.
dx = 1/m;       % Cell width on the unit interval.

%% Grid Setup
% No periodic flag is given, so both ends of x are boundaries.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx));

% The unknowns of the system: the m cell centers plus the two boundary
% points. The grid owns these coordinates, so they are not rebuilt here.
xc = grid.centers.X;

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right] and du/dn the outward normal derivative.
alpha = [-200; 400];    % a0: the a and b of the two Robin conditions.
beta  = [1; 1];         % b0: nonzero on both, so both sides are Robin.
v     = {10; 15};       % g:  c = 10 on the left, d = 15 on the right.

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = sin(pi*xc) + (35 - pi)*xc/403 + (402*pi - 3995)/80600;  % Exact solution.
A = -lap(k, grid);                                           % -u'' at the unknowns.
b = pi^2 * sin(pi*xc);                                       % Right-hand side f.

% Replace the two boundary rows of A and entries of b with the conditions.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                         % Approximate solution.

%% Validation
% A coarse gate on a coarse grid: it catches a conversion that broke, it is
% not a convergence test.
tol = 0.1;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic1DLeftRobinRightRobin', true, details);
end
if ~(isequal(size(A0, 1), numel(xc)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      numel(xc), numel(xc), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic1DLeftRobinRightRobin', true, details);
end
if ~(all(isfinite(ua)))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic1DLeftRobinRightRobin', true, details);
end
if ~(max(abs(ua - ue)) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ua - ue)), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DLeftRobinRightRobin', true, details);
end

%% Results
fprintf('Cells: %d, unknowns: %d\n', m, numel(xc));
fprintf('Maximum error: %.3e\n', max(abs(ua - ue)));

t = '- u" = sin(pi x), 0 < x < 1, -200 u(0) + u''(0) = 10, 400 u(1) + u''(1) = 15, with exact solution u(x) = sin(pi x) + (35-pi)x/403 + (402 pi - 3995)/80600';
figure(bvp)
plot(xc, ue, 'b*', xc, ua, 'ro');
title(t);
xlabel('x');
ylabel('u');
legend({'exact', 'approx'});
