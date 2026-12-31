%% 3D Poisson, Dirichlet in x, Periodic in y, Neumann in z
%
% Solve the boundary value problem
%
%     -(u_xx + u_yy + u_zz) = 2*sin(2*pi*y)*z*(1 + 2*pi^2*x*(1-x)),
%     0 < x,y,z < 1,
%     u(0,y,z) = 0,  u(1,y,z) = 0,  periodic along y,
%     du/dn prescribed on the two z faces,
%
% whose exact solution is u(x,y,z) = x*(1-x)*sin(2*pi*y)*z.
%
% All three kinds of condition appear at once: Dirichlet on x, periodic on
% y, Neumann on z. Each axis is independent, so this needs nothing beyond
% putting the right coefficients on the right sides.
%
% KNOWN ISSUE, carried over unchanged from the original example. The exact
% solution has du/dz = x*(1-x)*sin(2*pi*y), so the outward normal
% derivative is minus that at z = 0 and plus that at z = 1. The example
% passes zeros on both z faces instead, which is inconsistent with the
% stated exact solution and is why the reported error is about 3.6e-2
% rather than the 6.0e-4 the correct data gives. The behaviour is
% preserved here so the conversion changes nothing; fixing the data is a
% separate decision.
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
bvp = 2;        % Figure number, kept from the original test numbering.
m = 29;         % Cells along x; odd so a middle slice can be plotted.
n = m + 2;      % Cells along y; likewise.
o = m + 4;      % Cells along z; likewise.
dx = 1/m;       % The domain is the unit cube.
dy = 1/n;
dz = 1/o;

%% Grid Setup
% One flag per axis, ordered [x; y; z]: only y wraps around.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, 'o', o, ...
                           'dx', dx, 'dy', dy, 'dz', dz, ...
                           'bc', struct('isPeriodic', [false; true; false])));

% The unknowns of the system, an (m+2) by n by (o+2) array. The periodic
% y-axis contributes only its cell centers, so its boundary entries are
% dropped; x and z keep all of their points.
X = grid.centers.X(:, 2:end-1, :);
Y = grid.centers.Y(:, 2:end-1, :);
Z = grid.centers.Z(:, 2:end-1, :);

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top; front; back].
alpha = [1; 1; 0; 0; 0; 0];     % a0: Dirichlet on the two x faces.
beta  = [0; 0; 0; 0; 1; 1];     % b0: Neumann on the two z faces.

% The x faces take one value per y and z point, and the z faces one per x
% and y point. The y faces lie on the periodic axis and are never read.
bcl = zeros(n*o, 1);
bcr = zeros(n*o, 1);
bcb = []; bct = [];
bcf = zeros(n*(m+2), 1);        % See the known issue in the header.
bcz = zeros(n*(m+2), 1);
v = {bcl; bcr; bcb; bct; bcf; bcz};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = X.*(1-X).*sin(2*pi*Y).*Z;                  % Exact solution.
A = -lap3D(k, grid);                            % -(u_xx + u_yy + u_zz).
b = 2*sin(2*pi*Y).*Z.*(1+2*pi^2*X.*(1-X));      % Right-hand side f.
b = reshape(b,[],1);

[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                     % Approximate solution.
ua = reshape(ua, m+2, n, o+2);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test.
tol = 0.1;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic3DXDirichletYPerZNeumann', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [false; true; false]))
    details = 'The periodic flags are not the ones this example sets up.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXDirichletYPerZNeumann', true, details);
end
if ~(isequal(size(A0, 1), (m+2)*n*(o+2)))
    details = sprintf('Expected an (m+2) by n by (o+2) layout, a %d by %d system; received %s.', ...
                      (m+2)*n*(o+2), (m+2)*n*(o+2), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic3DXDirichletYPerZNeumann', true, details);
end
if ~(all(isfinite(ua(:))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic3DXDirichletYPerZNeumann', true, details);
end
if ~(max(abs(ue(:) - ua(:))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ue(:) - ua(:))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXDirichletYPerZNeumann', true, details);
end

%% Results
fprintf('Cells: %d by %d by %d, unknowns: %d (y periodic)\n', ...
        m, n, o, numel(ua));

% plot slices as surfaces
figure(bvp)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ua((m+3)/2,:,:)));
title('Approximate Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+10)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ue((m+3)/2,:,:)));
title('Exact Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+20)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ua(:,(n+3)/2,:)));
title('Approximate Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+30)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ue(:,(n+3)/2,:)));
title('Exact Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+40)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ua(:,:,(o+3)/2)));
title('Approximate Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;
figure(bvp+50)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ue(:,:,(o+3)/2)));
title('Exact Solution: 3D Poisson, x Dirichlet, y Periodic, z Neumann (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;

fprintf('Maximum error: %.4f\n', max(max(max(abs(ue-ua)))))
fprintf('Relative error: %.4f%%\n', 100*max(max(max(abs(ue-ua))))/(max(max(max(ue))) - min(min(min(ue)))))
