%% 2D Poisson, Periodic in x and Dirichlet in y
%
% Solve the boundary value problem
%
%     -(u_xx + u_yy) = 2*sin(2*pi*x)*(1 + 2*pi^2*y*(1-y)),  0 < x,y < 1,
%     periodic along x,  u(x,0) = 0 = u(x,1),
%
% whose exact solution is u(x,y) = y*(1-y)*sin(2*pi*x).
%
% This is the mixed case: one axis wraps around and the other has real
% boundaries. Periodicity is a property of the grid, declared per axis, so
% the two x-sides simply have no boundary to apply a condition to. Their
% slots in alpha, beta and v are kept so the side order never changes, but
% nothing reads them.
%
% The sizes follow from that. A periodic x-axis contributes only its m cell
% centers, so the unknowns form an m by (n+2) array, and the bottom and top
% sides take m values each rather than m+2 -- there are no x boundary
% points for them to own.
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
m = 20;         % Cells along x.
n = m + 1;      % Cells along y.
dx = 1/m;       % The domain is the unit square.
dy = 1/n;

%% Grid Setup
% One flag per axis, ordered [x; y]: x wraps around, y does not.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, ...
                           'dx', dx, 'dy', dy, ...
                           'bc', struct('isPeriodic', [true; false])));

% The unknowns of the system, an m by (n+2) array. The periodic x-axis
% contributes only its cell centers, so the two x boundary entries of the
% grid's coordinate arrays are dropped; y keeps all of its points.
X = grid.centers.X(2:end-1, :);
Y = grid.centers.Y(2:end-1, :);

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top] and du/dn the outward normal derivative.
alpha = [0; 0; 1; 1];   % a0: Dirichlet on bottom and top.
beta  = [0; 0; 0; 0];   % b0: no normal-derivative term.

% The left and right sides lie on the periodic axis and are never read, so
% they are left empty rather than given a value that would not be used.
bcl = [];
bcr = [];
bcb = zeros(m, 1);      % One value per x cell center, u = 0 along y = 0.
bct = zeros(m, 1);      % Likewise along y = 1.
v = {bcl; bcr; bcb; bct};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = Y.*(1-Y).*sin(2*pi*X);                     % Exact solution.
A = -lap2D(k, grid);                            % -(u_xx + u_yy).
b = 2*sin(2*pi*X).*(1 + 2*pi^2*Y.*(1-Y));       % Right-hand side f.
b = reshape(b, [], 1);

% Only the bottom and top rows are replaced; the periodic axis has none.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                         % Approximate solution.
ua = reshape(ua, m, n+2);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test. The measured error on this grid is about 1.7e-3.
tol = 1e-2;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic2DXPerYDirichlet', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [true; false]))
    details = 'Expected x periodic and y nonperiodic in this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic2DXPerYDirichlet', true, details);
end
if ~(isequal(size(A0, 1), m*(n+2)))
    details = sprintf('A periodic x-axis gives a %d by %d system; received %s.', ...
                      m*(n+2), m*(n+2), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic2DXPerYDirichlet', true, details);
end
if ~(all(all(isfinite(ua))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic2DXPerYDirichlet', true, details);
end
if ~(max(max(abs(ue - ua))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(max(abs(ue - ua))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic2DXPerYDirichlet', true, details);
end

%% Results
fprintf('Cells: %d by %d, unknowns: %d (x periodic, so m not m+2 along x)\n', ...
        m, n, numel(ua));
fprintf('Maximum error: %.3e\n', max(max(abs(ue - ua))));

figure(bvp)
surf(X, Y, ua);
title('Approximate Solution: 2D Poisson with Periodic BC along X and Dirichlet on Y');
shading interp;
figure(bvp+10)
surf(X, Y, ue);
title('Exact Solution: 2D Poisson with Periodic BC along X and Dirichlet on Y');
shading interp;
