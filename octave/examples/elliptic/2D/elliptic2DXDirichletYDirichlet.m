%% 2D Laplace with Dirichlet Boundaries on All Four Sides
%
% Solve the boundary value problem
%
%     u_xx + u_yy = 0,  0 < x,y < pi,
%     u(x,0) = e^x,     u(x,pi) = -e^x,
%     u(0,y) = cos(y),  u(pi,y) = e^pi*cos(y),
%
% whose exact solution is u(x,y) = e^x*cos(y). The boundary data below is
% sampled from that exact solution, so the computed error measures the
% discretization alone.
%
% The four sides need different numbers of values, which is what the trims
% below are doing. A side on the x-axis takes one value per y cell center
% (n of them), while a side on the y-axis takes one value per x point and
% so owns the corners (m+2 of them). No point is claimed twice.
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
m = 99;         % Cells along x; it should be odd.
n = m + 2;      % Cells along y; it should be odd.
dx = pi/m;      % The domain is [0, pi] in both directions.
dy = pi/n;

%% Grid Setup
% No periodic flag is given, so all four sides are boundaries.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, ...
                           'dx', dx, 'dy', dy));

% The unknowns of the system, laid out as an (m+2) by (n+2) array: the cell
% centers plus the boundary points of each axis. The grid owns these
% coordinates, so they are not rebuilt here.
X = grid.centers.X;
Y = grid.centers.Y;

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top] and du/dn the outward normal derivative.
alpha = [1; 1; 1; 1];   % a0: nonzero everywhere makes all four Dirichlet.
beta  = [0; 0; 0; 0];   % b0: no normal-derivative term.

% g on each side, read off the exact solution. Values run with x changing
% fastest, matching the ordering of the unknowns.
ue = exp(X).*cos(Y);            % Exact solution, also the boundary data.
bcl = squeeze(ue(1, :))';       % Left, along increasing y.
bcr = squeeze(ue(end, :))';     % Right, along increasing y.
bcb = squeeze(ue(:, 1));        % Bottom, along increasing x, corners included.
bct = squeeze(ue(:, end));      % Top, along increasing x, corners included.

% The corners belong to the bottom and top sides, so the left and right
% sides drop their first and last entries and keep n values each.
bcl = bcl(2:end-1, 1);
bcr = bcr(2:end-1, 1);
v = {bcl; bcr; bcb; bct};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
A = -lap2D(k, grid);                % -(u_xx + u_yy) at the unknowns.
b = zeros(m+2, n+2);                % Laplace: no source term.
b = reshape(b, [], 1);

% Replace the boundary rows of A and entries of b with the conditions.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                         % Approximate solution.
ua = reshape(ua, m+2, n+2);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test. The measured error on this grid is about 2.6e-4.
tol = 1e-2;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic2DXDirichletYDirichlet', true, details);
end
if ~(isequal(size(A0, 1), (m+2)*(n+2)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      (m+2)*(n+2), (m+2)*(n+2), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic2DXDirichletYDirichlet', true, details);
end
if ~(all(all(isfinite(ua))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic2DXDirichletYDirichlet', true, details);
end
if ~(max(max(abs(ue - ua))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(max(abs(ue - ua))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic2DXDirichletYDirichlet', true, details);
end

%% Results
fprintf('Cells: %d by %d, unknowns: %d\n', m, n, numel(ua));
fprintf('Maximum error: %.4f\n', max(max(abs(ue-ua))))
fprintf('Relative error: %.4f%%\n', 100*max(max(abs(ue-ua)))/(max(max(ue)) - min(min(ue))))

figure(bvp)
surf(X, Y, ua);
title('Approximate Solution: 2D Laplace with Dirichlet BC');
shading interp;
figure(bvp+10)
surf(X, Y, ue);
title('Exact Solution: 2D Laplace with Dirichlet BC');
shading interp;
