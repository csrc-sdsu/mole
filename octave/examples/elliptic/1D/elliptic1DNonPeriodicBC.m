%% 1D Poisson with Explicitly Non-Periodic Boundaries
%
% Solve the boundary value problem
%
%     -u'' = 1,  0 < x < 1,  u(0) = 0,  u(1) = 0,
%
% whose exact solution is u(x) = x(1-x)/2. The problem is the same one
% solved in elliptic1DHomogeneousDirichlet; what this example shows is the
% periodic flag being set to false on purpose.
%
% Declaring it matters because periodicity is now a property of the grid.
% It used to be inferred from the boundary coefficients, so an all-zero
% coefficient pair was the only way to ask for a periodic axis. Today the
% grid is asked directly and the coefficients are free to be anything.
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
bvp = 1;        % Figure number, kept from the original test numbering.
m = 2*k + 1;    % Cells. The Laplacian needs at least 2*k + 1 of them.
dx = 1/m;       % Cell width on the unit interval.

%% Grid Setup
% isPeriodic is stated rather than left to its default, since a non-periodic
% x-axis is the point of this example. One flag per axis, so one value here.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx, ...
                           'bc', struct('isPeriodic', false)));

% The unknowns of the system: the m cell centers plus the two boundary
% points. A periodic axis would have no boundary points to add.
xc = grid.centers.X;

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right] and du/dn the outward normal derivative.
alpha = [1; 1];     % a0: nonzero on both ends makes this Dirichlet.
beta  = [0; 0];     % b0: no normal-derivative term.
v     = {0; 0};     % g:  one value per side, zero here, hence homogeneous.

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = 0.5*xc.*(1 - xc);              % Exact solution, for comparison.
A = -lap(k, grid);                  % -u'' discretized at the unknowns.
b = ones(size(A, 2), 1);            % Right-hand side f = 1.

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
        'elliptic1DNonPeriodicBC', true, details);
end
if ~(isequal(grid.bc.isPeriodic, false))
    details = 'The x-axis must be nonperiodic in this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DNonPeriodicBC', true, details);
end
if ~(isequal(size(A0, 1), numel(xc)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      numel(xc), numel(xc), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic1DNonPeriodicBC', true, details);
end
if ~(all(isfinite(ua)))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic1DNonPeriodicBC', true, details);
end
if ~(max(abs(ua - ue)) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ua - ue)), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DNonPeriodicBC', true, details);
end

%% Results
fprintf('Cells: %d, unknowns: %d (a periodic axis would give %d)\n', ...
        m, numel(xc), m);
fprintf('Maximum error: %.3e\n', max(abs(ua - ue)));

t = '- u" = 1, 0 < x < 1, u(0) = 0, u(1) = 0, with exact solution u(x) = x(1-x)/2';
figure(bvp)
plot(xc, ue, 'b*', xc, ua, 'ro');
title(t);
xlabel('x');
ylabel('u');
legend({'exact', 'approx'});
