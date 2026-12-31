%% 1D Poisson with a Periodic Axis
%
% Solve the boundary value problem
%
%     -u'' = 4*pi^2*sin(2*pi*x),  0 < x < 1,
%     u(0) = u(1),  u'(0) = u'(1),
%
% whose exact solution is u(x) = sin(2*pi*x) + constant. Matching both the
% value and the slope at the two ends makes the axis periodic, which leaves
% the solution undetermined up to an additive constant, so the computed
% solution is shifted at the end to line up with the exact one.
%
% This example is where the boundary condition API changed meaning. The
% coefficients below are all zero, exactly as they were before, but they no
% longer cause anything: periodicity is requested from the grid through
% isPeriodic. makeBC skips the two sides of a periodic axis without reading
% or judging what was passed there, so zero is now simply a coefficient
% rather than a signal.
%
% A periodic axis has no boundary points, so the system holds only the m
% cell centers rather than the m+2 points of the nonperiodic examples.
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
bvp = 5;        % Figure number, kept from the original test numbering.
m = 20;         % Cells.
dx = 1/m;       % Cell width on the unit interval.

%% Grid Setup
% One flag per axis, and in 1D that is a single value. Setting it is what
% makes the axis periodic; the coefficients below have no say in it.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx, ...
                           'bc', struct('isPeriodic', true)));

% The unknowns of the system. A periodic axis contributes only its cell
% centers, so the two boundary entries of grid.centers.X are dropped.
xc = grid.centers.X(2:end-1);

%% Boundary Conditions
% The two sides of a periodic axis keep their slots so the side order never
% changes, but nothing reads them. Any value would do; zeros are kept here
% to match the original example.
alpha = [0; 0];
beta  = [0; 0];
v     = {[]; []};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = sin(2*pi*xc);                  % Exact solution, for comparison.
A = -lap(k, grid);                  % -u'' discretized at the cell centers.
b = 4*pi^2 * sin(2*pi*xc);          % Right-hand side f.

% With every axis periodic there are no boundary rows to replace, so A and
% b come back untouched. The call is kept to show the pattern holds.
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
        'elliptic1DPeriodicBC', true, details);
end
if ~(isequal(grid.bc.isPeriodic, true))
    details = 'The x-axis must be periodic in this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DPeriodicBC', true, details);
end
if ~(isequal(size(A0, 1), m))
    details = sprintf('A periodic axis gives an %d by %d system; received %s.', ...
                      m, m, mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic1DPeriodicBC', true, details);
end
if ~(all(isfinite(ua)))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic1DPeriodicBC', true, details);
end
if ~(max(abs(ua - ue)) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ua - ue)), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic1DPeriodicBC', true, details);
end

%% Results
fprintf('Cells: %d, unknowns: %d (no boundary points on a periodic axis)\n', ...
        m, numel(xc));
fprintf('Maximum error after shifting: %.3e\n', max(abs(ua - ue)));

t = '- u" = 4 pi^2 sin(2 pi x), 0 < x < 1, u(0) = u(1), u''(0) = u''(1), with exact solution u(x) = sin(2 pi x) + constant';
figure(bvp)
plot(xc, ue, 'b*', xc, ua, 'ro');
title(t);
xlabel('x');
ylabel('u');
legend({'exact', 'approx'});
