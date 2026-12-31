%% 3D Poisson, Neumann in x with Periodic y and z
%
% Solve the boundary value problem
%
%     -(u_xx + u_yy + u_zz) = f(x,y,z),  -1 < x < 1,  0 < y,z < 2*pi,
%     du/dn prescribed on the two x faces,  periodic along y and z,
%
% with
%
%     f = 16*(1-x^2)*cos(4x) - 16*x*sin(4x)
%         + 2*(cos(4x) + sin(2y) + sin(4z))
%         + (1-x^2)*(4*sin(2y) + 16*sin(4z)),
%
% whose exact solution is u(x,y,z) = (cos(4x) + sin(2y) + sin(4z))*(1-x^2).
%
% Every face carries either a Neumann condition or no condition at all, so
% nothing pins the level of the solution: it is determined only up to an
% additive constant and is shifted at the end to line up with the exact
% one.
%
% The flux data is derived from the exact solution. Differentiating gives
% du/dx = -4*sin(4x)*(1-x^2) - 2*x*(cos(4x) + sin(2y) + sin(4z)), and at
% both x = -1 and x = 1 the outward normal derivative works out to
% -2*(cos(4) + sin(2y) + sin(4z)), which is what is used below.
%
% The x domain runs from -1 to 1 while a MOLE grid always starts at the
% origin, so the grid supplies the spacing and x is shifted below.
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
m = 39;         % Cells along x; odd so a middle slice can be plotted.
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
% dropped. Subtracting 1 moves x onto [-1, 1].
X = grid.centers.X(:, 2:end-1, 2:end-1) - 1;
Y = grid.centers.Y(:, 2:end-1, 2:end-1);
Z = grid.centers.Z(:, 2:end-1, 2:end-1);

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top; front; back].
alpha = [0; 0; 0; 0; 0; 0];     % a0: zero everywhere, so nothing is Dirichlet.
beta  = [1; 1; 0; 0; 0; 0];     % b0: Neumann on the two x faces.

% The outward normal derivative on both x faces, one value per y and z
% cell center. The y and z faces lie on periodic axes and are never read.
flux = -2*(cos(4) + sin(2*Y) + sin(4*Z));
bcl = reshape(squeeze(flux(1,:,:)), [], 1);
bcr = reshape(squeeze(flux(end,:,:)), [], 1);
bcb = []; bct = []; bcf = []; bcz = [];
v = {bcl; bcr; bcb; bct; bcf; bcz};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
ue = (cos(4*X)+sin(2*Y)+sin(4*Z)).*(1-X.^2);        % Exact solution.
A = -lap3D(k, grid);                                % -(u_xx + u_yy + u_zz).
b = 16*(1-X.^2).*cos(4*X) - 16*X.*sin(4*X) + 2*(cos(4*X)+sin(2*Y)+sin(4*Z)) + (1-X.^2).*(4*sin(2*Y) + 16*sin(4*Z));
b = reshape(b,[],1);

[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                     % One of infinitely many solutions.
ua = reshape(ua, m+2, n, o);

% Pin the free constant by matching the exact solution at the first point.
ua = ua - ua(1) + ue(1);

%% Validation
% A coarse gate: it catches a conversion that broke, it is not a
% convergence test.
tol = 0.1;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic3DXNeumannYPeriodicZPeriodic', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [false; true; true]))
    details = 'The periodic flags are not the ones this example sets up.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXNeumannYPeriodicZPeriodic', true, details);
end
if ~(isequal(size(A0, 1), (m+2)*n*o))
    details = sprintf('Expected an (m+2) by n by o layout, a %d by %d system; received %s.', ...
                      (m+2)*n*o, (m+2)*n*o, mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic3DXNeumannYPeriodicZPeriodic', true, details);
end
if ~(all(isfinite(ua(:))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic3DXNeumannYPeriodicZPeriodic', true, details);
end
if ~(max(abs(ue(:) - ua(:))) <= tol)
    details = sprintf('Maximum error %.3e exceeds the tolerance %.3e.', ...
                      max(abs(ue(:) - ua(:))), tol);
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DXNeumannYPeriodicZPeriodic', true, details);
end

%% Results
fprintf('Cells: %d by %d by %d, unknowns: %d (y and z periodic)\n', ...
        m, n, o, numel(ua));

% plot slices as surfaces
figure(bvp)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ua((m+3)/2,:,:)));
title('Approximate Solution: 3D Poisson, x Neumann, y and z Periodic (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+10)
surf(squeeze(Y((m+3)/2,:,:)),squeeze(Z((m+3)/2,:,:)),squeeze(ue((m+3)/2,:,:)));
title('Exact Solution: 3D Poisson, x Neumann, y and z Periodic (Middle YZ slice)');
xlabel('Y');
ylabel('Z');
shading interp;
figure(bvp+20)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ua(:,(n+3)/2,:)));
title('Approximate Solution: 3D Poisson, x Neumann, y and z Periodic (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+30)
surf(squeeze(X(:,(n+3)/2,:)),squeeze(Z(:,(n+3)/2,:)),squeeze(ue(:,(n+3)/2,:)));
title('Exact Solution: 3D Poisson, x Neumann, y and z Periodic (Middle XZ slice)');
xlabel('X');
ylabel('Z');
shading interp;
figure(bvp+40)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ua(:,:,(o+3)/2)));
title('Approximate Solution: 3D Poisson, x Neumann, y and z Periodic (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;
figure(bvp+50)
surf(squeeze(X(:,:,(o+3)/2)),squeeze(Y(:,:,(o+3)/2)),squeeze(ue(:,:,(o+3)/2)));
title('Exact Solution: 3D Poisson, x Neumann, y and z Periodic (Middle XY slice)');
xlabel('X');
ylabel('Y');
shading interp;

fprintf('Maximum error: %.4f\n', max(max(max(abs(ue-ua)))))
fprintf('Relative error: %.4f%%\n', 100*max(max(max(abs(ue-ua))))/(max(max(max(ue))) - min(min(min(ue)))))
