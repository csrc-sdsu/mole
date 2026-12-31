%% 3D Poisson, Dirichlet in x with Periodic y and z
%
% Solve the boundary value problem
%
%     -(u_xx + u_yy + u_zz) = f(x,y,z),  -1 < x < 1,  0 < y,z < 2*pi,
%     u(-1,y,z) = 0,  u(1,y,z) = 0,  periodic along y and z,
%
% with
%
%     f = 16*(1-x^2)*cos(4x) - 16*x*sin(4x)
%         + 2*(cos(4x) + sin(2y) + sin(4z))
%         + (1-x^2)*(4*sin(2y) + 16*sin(4z)),
%
% whose exact solution is u(x,y,z) = (cos(4x) + sin(2y) + sin(4z))*(1-x^2).
%
% Two of the three axes wrap around. Periodicity is a property of the
% grid, declared per axis, so the four sides on y and z simply have no
% boundary to apply a condition to. Their slots in alpha, beta and v are
% kept so the side order never changes, but nothing reads them.
%
% The sizes follow from that: the unknowns form an (m+2) by n by o array,
% since only x contributes boundary points.
%
% The x domain runs from -1 to 1 while a MOLE grid always starts at the
% origin, so the grid supplies the spacing and x is shifted below. The y
% and z domains already start at the origin and need no shift.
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
m = 49;         % Cells along x; odd so a middle slice can be plotted.
n = m + 2;      % Cells along y; likewise.
o = m + 4;      % Cells along z; likewise.
dx = 2/m;       % x spans [-1, 1], y and z span [0, 2*pi].
dy = 2*pi/n;
dz = 2*pi/o;

%% Grid Setup
% One flag per axis, ordered [x; y; z]: y and z wrap around, x does not.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, 'o', o, ...
                           'dx', dx, 'dy', dy, 'dz', dz, ...
                           'bc', struct('isPeriodic', [false; true; true])));

% The unknowns of the system, an (m+2) by n by o array. The periodic axes
% contribute only their cell centers, so their boundary entries are
% dropped; x keeps all of its points. Subtracting 1 moves x onto [-1, 1].
X = grid.centers.X(:, 2:end-1, 2:end-1) - 1;
Y = grid.centers.Y(:, 2:end-1, 2:end-1);
Z = grid.centers.Z(:, 2:end-1, 2:end-1);

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top; front; back].
alpha = [1; 1; 0; 0; 0; 0];     % a0: Dirichlet on the two x faces.
beta  = [0; 0; 0; 0; 0; 0];     % b0: no normal-derivative term.

% The x faces take one value per y and z cell center. The y and z faces
% lie on periodic axes and are never read, so they are left empty rather
% than given a value that would not be used.
bcl = zeros(n*o, 1);
bcr = zeros(n*o, 1);
bcb = []; bct = []; bcf = []; bcz = [];
v = {bcl; bcr; bcb; bct; bcf; bcz};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = (cos(4*X)+sin(2*Y)+sin(4*Z)).*(1-X.^2);        % Exact solution.
A = -lap3D(k, grid);                                % -(u_xx + u_yy + u_zz).
b = 16*(1-X.^2).*cos(4*X) - 16*X.*sin(4*X) + 2*(cos(4*X)+sin(2*Y)+sin(4*Z)) + (1-X.^2).*(4*sin(2*Y) + 16*sin(4*Z));
b = reshape(b,[],1);

% Only the two x faces are replaced; the periodic axes have no rows.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                     % Approximate solution.
ua = reshape(ua, m+2, n, o);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test. The error on this grid is a few times 1e-2; the
% solution oscillates several times across the domain, so a second-order
% scheme does not resolve it tightly at this resolution.
tol = 0.1;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic3DXDirichletYPeriodicZPeriodic', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [false; true; true]))
    details = 'Expected x nonperiodic with y and z periodic in this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXDirichletYPeriodicZPeriodic', true, details);
end
if ~(isequal(size(A0, 1), (m+2)*n*o))
    details = sprintf('Two periodic axes give a %d by %d system; received %s.', ...
                      (m+2)*n*o, (m+2)*n*o, mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic3DXDirichletYPeriodicZPeriodic', true, details);
end
if ~(all(isfinite(ua(:))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic3DXDirichletYPeriodicZPeriodic', true, details);
end
if ~(max(abs(ue(:) - ua(:))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ue(:) - ua(:))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXDirichletYPeriodicZPeriodic', true, details);
end

%% Results
fprintf('Cells: %d by %d by %d, unknowns: %d (y and z periodic)\n', ...
        m, n, o, numel(ua));

% plot slices as surfaces
figure(bvp)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ua((m+3)/2,:,:)));
title('Approximate Solution: 3D Poisson with Periodic BC (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+10)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ue((m+3)/2,:,:)));
title('Exact Solution: 3D Poisson with Periodic BC (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+20)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ua(:,(n+3)/2,:)));
title('Approximate Solution: 3D Poisson with Periodic BC (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+30)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ue(:,(n+3)/2,:)));
title('Exact Solution: 3D Poisson with Periodic BC (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+40)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ua(:,:,(o+3)/2)));
title('Approximate Solution: 3D Poisson with Periodic BC (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;
figure(bvp+50)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ue(:,:,(o+3)/2)));
title('Exact Solution: 3D Poisson with Periodic BC (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;

fprintf('Maximum error: %.4f\n', max(max(max(abs(ue-ua)))))
fprintf('Relative error: %.4f%%\n', 100*max(max(max(abs(ue-ua))))/(max(max(max(ue))) - min(min(min(ue)))))
