%% 3D Poisson with Dirichlet Boundaries on All Six Faces
%
% Solve the boundary value problem
%
%     -(u_xx + u_yy + u_zz) = -6*(x + y + z),  -1 < x,y,z < 1,
%
% with u prescribed on all six faces from the exact solution
%
%     u(x,y,z) = x^3 + y^3 + z^3.
%
% The boundary data is sampled from that solution, so the computed error
% measures the discretization alone.
%
% The six faces need different numbers of values, which is what the trims
% below are doing. A point shared by two faces belongs to the face on the
% later axis, so the z faces own everything on them, the y faces own every
% x point but only the z cell centers, and the x faces are left with the y
% and z cell centers alone. No point is claimed twice.
%
% The domain runs from -1 to 1 while a MOLE grid always starts at the
% origin, so the grid supplies the spacing and the coordinates are shifted
% onto the physical domain below.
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
m = 29;         % Cells along x; odd so the middle slice can be plotted.
n = m + 2;      % Cells along y; likewise.
o = m + 4;      % Cells along z; likewise.
dx = 2/m;       % The domain is [-1, 1] on every axis, so length 2.
dy = 2/n;
dz = 2/o;

%% Grid Setup
% No periodic flag is given, so all six faces are boundaries.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, 'o', o, ...
                           'dx', dx, 'dy', dy, 'dz', dz));

% The unknowns of the system, an (m+2) by (n+2) by (o+2) array of cell
% centers plus the boundary points of each axis. Subtracting 1 moves the
% grid onto [-1, 1].
X = grid.centers.X - 1;
Y = grid.centers.Y - 1;
Z = grid.centers.Z - 1;

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top; front; back].
alpha = [1; 1; 1; 1; 1; 1];     % a0: nonzero everywhere, so all Dirichlet.
beta  = [0; 0; 0; 0; 0; 0];     % b0: no normal-derivative term.

% g on each face, read off the exact solution.
ue = X.^3 + Y.^3 + Z.^3;        % Exact solution, also the boundary data.
bcl = squeeze(ue(1,:,:));       % Left:   y along rows, z along columns.
bcr = squeeze(ue(end,:,:));     % Right:  likewise.
bcb = squeeze(ue(:,1,:));       % Bottom: x along rows, z along columns.
bct = squeeze(ue(:,end,:));     % Top:    likewise.
bcf = squeeze(ue(:,:,1));       % Front:  x along rows, y along columns.
bcz = squeeze(ue(:,:,end));     % Back:   likewise.

% Trim each face down to the points it actually owns, then flatten with x
% changing fastest, which is the order the unknowns use.
bcl = reshape(bcl(2:end-1,2:end-1), [], 1);     % n*o
bcr = reshape(bcr(2:end-1,2:end-1), [], 1);     % n*o
bcb = reshape(bcb(:,2:end-1), [], 1);           % (m+2)*o
bct = reshape(bct(:,2:end-1), [], 1);           % (m+2)*o
bcf = reshape(bcf, [], 1);                      % (m+2)*(n+2)
bcz = reshape(bcz, [], 1);                      % (m+2)*(n+2)
v = {bcl; bcr; bcb; bct; bcf; bcz};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
A = -lap3D(k, grid);                % -(u_xx + u_yy + u_zz).
b = -6*(X + Y + Z);                 % Right-hand side f.
b = reshape(b, [], 1);

% Replace the boundary rows of A and entries of b with the conditions.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                         % Approximate solution.
ua = reshape(ua, m+2, n+2, o+2);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test. The measured error on this grid is about 1.2e-4.
tol = 1e-2;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic3DXDirichletYDirichletZDirichlet', true, details);
end
if ~(isequal(size(A0, 1), (m+2)*(n+2)*(o+2)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      (m+2)*(n+2)*(o+2), (m+2)*(n+2)*(o+2), mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic3DXDirichletYDirichletZDirichlet', true, details);
end
if ~(all(isfinite(ua(:))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic3DXDirichletYDirichletZDirichlet', true, details);
end
if ~(max(abs(ue(:) - ua(:))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ue(:) - ua(:))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXDirichletYDirichletZDirichlet', true, details);
end

%% Results
fprintf('Cells: %d by %d by %d, unknowns: %d\n', m, n, o, numel(ua));

% plot slices as surfaces
figure(bvp)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ua((m+3)/2,:,:)));
title('Approximate Solution: 3D Poisson with Dirichlet BC (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+10)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ue((m+3)/2,:,:)));
title('Exact Solution: 3D Poisson with Dirichlet BC (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+20)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ua(:,(n+3)/2,:)));
title('Approximate Solution: 3D Poisson with Dirichlet BC (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+30)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ue(:,(n+3)/2,:)));
title('Exact Solution: 3D Poisson with Dirichlet BC (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+40)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ua(:,:,(o+3)/2)));
title('Approximate Solution: 3D Poisson with Dirichlet BC (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;
figure(bvp+50)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ue(:,:,(o+3)/2)));
title('Exact Solution: 3D Poisson with Dirichlet BC (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;

fprintf('Maximum error: %.4f\n', max(max(max(abs(ue-ua)))))
fprintf('Relative error: %.4f%%\n', 100*max(max(max(abs(ue-ua))))/(max(max(max(ue))) - min(min(min(ue)))))
