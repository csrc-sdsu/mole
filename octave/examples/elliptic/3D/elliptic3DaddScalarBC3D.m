%% 3D Staggered Laplacian on a Dirichlet Box
%
% Solve Laplace's equation on a box of 5 by 6 by 7 cells with unit
% spacing, holding one face at 100 and the other five at 0:
%
%     u_xx + u_yy + u_zz = 0,
%     u = 100 on the front face,  u = 0 on the other five.
%
% There is no closed-form solution here; the example exists to show the
% staggered 3D layout and the shape of the result, which is a smooth decay
% from the hot face across the box.
%
% The six sides need different numbers of values, and the counts are what
% the corner-ownership rule produces: a point shared by two faces belongs
% to the face on the later axis. So the z faces own everything on them,
% the y faces own every x point but only the z cell centers, and the x
% faces are left with the y and z cell centers alone.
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
m = 5;          % Cells along x, giving m+2 = 7 unknowns on that axis.
n = 6;          % Cells along y, giving n+2 = 8.
o = 7;          % Cells along z, giving o+2 = 9.

%% Grid Setup
% Unit spacing on every axis, and no periodic flag, so all six faces are
% boundaries.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, 'o', o, ...
                           'dx', 1, 'dy', 1, 'dz', 1));

%% Boundary Conditions
% Each side carries a0*u + b0*du/dn = g, with the sides ordered
% [left; right; bottom; top; front; back].
alpha = [1; 1; 1; 1; 1; 1];     % a0: nonzero everywhere, so all Dirichlet.
beta  = [0; 0; 0; 0; 0; 0];     % b0: no normal-derivative term.

% One value per boundary point of each face. The counts differ because of
% which face owns the shared edges and corners.
bcl = zeros(n*o, 1);                % Left:   y and z cell centers only.
bcr = zeros(n*o, 1);                % Right:  likewise.
bcb = zeros((m+2)*o, 1);            % Bottom: every x point, z centers only.
bct = zeros((m+2)*o, 1);            % Top:    likewise.
bcf = 100*ones((n+2)*(m+2), 1);     % Front:  every x and y point, held at 100.
bcz = zeros((n+2)*(m+2), 1);        % Back:   every x and y point.
v = {bcl; bcr; bcb; bct; bcf; bcz};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
L = lap3D(k, grid);                 % 3D mimetic Laplacian.
RHS = zeros(m+2, n+2, o+2);         % Laplace: no source term.
RHS = reshape(RHS, [], 1);

% Replace the boundary rows of L and entries of RHS with the conditions.
[L0, RHS0] = addScalarBC(L, RHS, k, bcObj, valuesObj);

%% Solve
SOL = L0\RHS0;
SOL = reshape(SOL, m+2, n+2, o+2);

%% Validation
% There is no exact solution, but the maximum principle gives a real
% check: a harmonic function cannot exceed the range of its boundary data,
% so every value must land between 0 and 100.
slack = 1e-8;
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic3DaddScalarBC3D', true, details);
end
if ~(isequal(size(L0, 1), (m+2)*(n+2)*(o+2)))
    details = sprintf('Expected a %d by %d system; received %s.', ...
                      (m+2)*(n+2)*(o+2), (m+2)*(n+2)*(o+2), mat2str(size(L0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic3DaddScalarBC3D', true, details);
end
if ~(all(isfinite(SOL(:))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic3DaddScalarBC3D', true, details);
end
if ~(min(SOL(:)) >= -slack && max(SOL(:)) <= 100 + slack)
    details = sprintf(['The solution leaves the range of its boundary data: ' ...
                       '[%.4f, %.4f] is not within [0, 100].'], ...
                      min(SOL(:)), max(SOL(:)));
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic3DaddScalarBC3D', true, details);
end

%% Results
fprintf('Cells: %d by %d by %d, unknowns: %d\n', m, n, o, numel(SOL));
fprintf('Solution range: [%.4f, %.4f]\n', min(SOL(:)), max(SOL(:)));

p = 2; % Page to be displayed

page = SOL(:, :, p);

imagesc(page)
title([num2str(p) ' page'])
xlabel('m')
ylabel('n')
set(gca, 'YDir', 'Normal')
colorbar
