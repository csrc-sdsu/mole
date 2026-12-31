%% 1D Poisson with Neumann Boundaries at Both Ends
%
% Solve the boundary value problem
%
%     -u'' = x - 1/2,  0 < x < 1,  u'(0) = 0,  u'(1) = 0,
%
% whose exact solution is u(x) = constant + x^2/4 - x^3/6.
%
% Prescribing the flux at both ends leaves the solution undetermined up to
% an additive constant, so the discrete system is singular and the computed
% solution is shifted at the end to line up with the exact one. The data
% satisfies the compatibility condition that makes the problem solvable:
%
%     integ(f) = integ(-u'') = -u'(1) + u'(0) = 0.
%
% Note the coefficients: alpha is zero on both sides and only beta is
% nonzero. Periodicity used to be inferred from the coefficients, and this
% case escaped being read as periodic only because the Neumann coefficients
% happened to be nonzero. Now the grid states that it is nonperiodic and
% the coefficients carry no such meaning.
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
bvp = 4;        % Figure number, kept from the original test numbering.
m = 10;         % Cells.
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
alpha = [0; 0];     % a0: zero on both ends, so neither end is Dirichlet.
beta  = [1; 1];     % b0: nonzero on both ends, so both are Neumann.
v     = {0; 0};     % g:  zero flux through each end.

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = (1/4)*(xc.^2) - (1/6)*(xc.^3);   % Exact solution, for comparison.
A = -lap(k, grid);                    % -u'' discretized at the unknowns.
b = xc - 0.5*ones(size(A, 2), 1);     % Right-hand side f = x - 1/2.

% Replace the two boundary rows of A and entries of b with the conditions.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                 % One of infinitely many solutions.

% Pin the free constant by matching the exact solution at the first point.
ua = ua - ua(1) + ue(1);

%% Validation
% A coarse gate on a coarse grid: it catches a conversion that broke, it is
% not a convergence test.
tol = 0.1;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic1DLeftNeumannRightNeumann', true, details);
end
if ~(isequal(size(A0, 1), numel(xc)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      numel(xc), numel(xc), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic1DLeftNeumannRightNeumann', true, details);
end
if ~(all(isfinite(ua)))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic1DLeftNeumannRightNeumann', true, details);
end
if ~(max(abs(ua - ue)) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ua - ue)), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DLeftNeumannRightNeumann', true, details);
end

%% Results
fprintf('Cells: %d, unknowns: %d\n', m, numel(xc));
fprintf('Maximum error after shifting: %.3e\n', max(abs(ua - ue)));

t = '- u" = x - 1/2, 0 < x < 1, u''(0) = 0, u''(1) = 0, with exact solution u(x) = constant + x^2/4 - x^3/6';
figure(bvp)
plot(xc, ue, 'b*', xc, ua, 'ro');
title(t);
xlabel('x');
ylabel('u');
legend({'exact', 'approx'});
