%% 1D Poisson with Neumann on the Left and Dirichlet on the Right
%
% Solve the boundary value problem
%
%     -u'' = 1,  0 < x < 1,  u'(0) = 0,  u(1) = 0,
%
% whose exact solution is u(x) = (1 - x^2)/2. The two ends carry different
% kinds of condition, which needs nothing special: each side has its own
% alpha and beta.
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
bvp = 3;        % Figure number, kept from the original test numbering.
m = 2*k + 1;    % Cells. The Laplacian needs at least 2*k + 1 of them.
dx = 1/m;       % Cell width on the unit interval.

%% Grid Setup
% No periodic flag is given, so both ends of x are boundaries.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx));

% The unknowns of the system: the m cell centers plus the two boundary
% points. The grid owns these coordinates, so they are not rebuilt here.
xc = grid.centers.X;

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right] and du/dn the outward normal derivative. Mixing kinds is a
% matter of which coefficient is nonzero on which side.
alpha = [0; 1];     % a0: zero on the left, so the left is not Dirichlet.
beta  = [1; 0];     % b0: nonzero on the left, so the left is Neumann.
v     = {0; 0};     % g:  u'(0) = 0 on the left, u(1) = 0 on the right.

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = 0.5*(1 - xc.*xc);              % Exact solution, for comparison.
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
        'elliptic1DLeftNeumannRightDirichlet', true, details);
end
if ~(isequal(size(A0, 1), numel(xc)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      numel(xc), numel(xc), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic1DLeftNeumannRightDirichlet', true, details);
end
if ~(all(isfinite(ua)))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic1DLeftNeumannRightDirichlet', true, details);
end
if ~(max(abs(ua - ue)) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ua - ue)), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DLeftNeumannRightDirichlet', true, details);
end

%% Results
fprintf('Cells: %d, unknowns: %d\n', m, numel(xc));
fprintf('Maximum error: %.3e\n', max(abs(ua - ue)));

t = '- u" = 1, 0 < x < 1, u''(0) = 0, u(1) = 0, with exact solution u(x) = (1-x^2)/2';
figure(bvp)
plot(xc, ue, 'b*', xc, ua, 'ro');
title(t);
xlabel('x');
ylabel('u');
legend({'exact', 'approx'});
