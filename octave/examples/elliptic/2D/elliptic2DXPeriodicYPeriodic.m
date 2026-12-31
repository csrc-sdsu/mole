%% 2D Poisson on a Doubly Periodic Domain, Refined Grid
%
% Solve
%
%     u_xx + u_yy = exp(-10*(x^2 + y^2)),  -1 < x,y < 1,
%
% with both axes periodic. This is the same problem as elliptic2DPeriodic
% on a much finer grid: 299 by 301 cells rather than 49 by 51, which is
% about ninety thousand unknowns.
%
% There is no closed-form solution to compare against, and with every axis
% periodic the solution is determined only up to an additive constant, so
% it is pinned at a single point at the end.
%
% Note how periodicity is requested: the grid is told, through isPeriodic.
% The coefficients below are all zero exactly as they were before, but they
% no longer cause anything -- makeBC skips the sides of a periodic axis
% without reading or judging what was passed there.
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
bvp = 2;        % Figure number, kept from the original test numbering.
m = 299;        % Cells along x; it should be odd.
n = m + 2;      % Cells along y; it should be odd.
dx = 2/m;       % The domain is [-1, 1] in both directions, so length 2.
dy = 2/n;

%% Grid Setup
% One flag per axis, ordered [x; y]: both wrap around.
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'n', n, ...
                           'dx', dx, 'dy', dy, ...
                           'bc', struct('isPeriodic', [true; true])));

% The unknowns of the system, an m by n array: a periodic axis contributes
% only its cell centers, so the boundary entries of the grid's coordinate
% arrays are dropped. Subtracting 1 moves the grid onto [-1, 1].
X = grid.centers.X(2:end-1, 2:end-1) - 1;
Y = grid.centers.Y(2:end-1, 2:end-1) - 1;

%% Boundary Conditions
% Every side lies on a periodic axis, so none of these is read. The slots
% are kept so that the side order [left; right; bottom; top] never changes.
alpha = [0; 0; 0; 0];
beta  = [0; 0; 0; 0];
bcl = []; bcr = []; bcb = []; bct = [];
v = {bcl; bcr; bcb; bct};

bcObj     = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);

%% Linear System
src = -exp(-10*(X.^2 + Y.^2));      % Source term, kept for plotting.
A = -lap2D(k, grid);                % -(u_xx + u_yy) at the cell centers.
b = reshape(src, [], 1);

% With every axis periodic there are no boundary rows to replace, so A and
% b come back untouched. The call is kept to show the pattern holds.
[A0, b0] = addScalarBC(A, b, k, bcObj, valuesObj);

%% Solve
ua = A0\b0;                 % One of infinitely many solutions.
ua = reshape(ua, m, n);

% Pin the free constant at a single point. The index is the one the
% original example used and is kept so the output is unchanged; note it
% differs by one column from the center used in elliptic2DPeriodic.
ua = ua - ua((m+1)/2, (n+3)/2);

%% Validation
% There is no exact solution here, so the checks are structural: the right
% problem was set up and the solve produced usable numbers.
if ~(grid.valid)
    details = 'The grid did not validate.';
    exampleErrors.log_error('MOLE_ERR_OP_GRID_HAS_ERRORS', ...
        'elliptic2DXPeriodicYPeriodic', true, details);
end
if ~(isequal(grid.bc.isPeriodic, [true; true]))
    details = 'Both axes must be periodic in this example.';
    exampleErrors.log_error('MOLE_ERR_GRID_CONSTRUCTION_FAILED', ...
        'elliptic2DXPeriodicYPeriodic', true, details);
end
if ~(isequal(size(A0, 1), m*n))
    details = sprintf('Two periodic axes give a %d by %d system; received %s.', ...
                      m*n, m*n, mat2str(size(A0)));
    exampleErrors.log_error('MOLE_ERR_OP_INPUT_SIZE_MISMATCH', ...
        'elliptic2DXPeriodicYPeriodic', true, details);
end
if ~(all(all(isfinite(ua))))
    details = 'The computed solution contains non-finite values.';
    exampleErrors.log_error('MOLE_ERR_NAN_VALUE', ...
        'elliptic2DXPeriodicYPeriodic', true, details);
end

%% Results
fprintf('Cells: %d by %d, unknowns: %d (no boundary points on a periodic axis)\n', ...
        m, n, numel(ua));
fprintf('Solution range after pinning: [%.4f, %.4f]\n', ...
        min(min(ua)), max(max(ua)));

figure(bvp)
surf(X, Y, ua);
title('Approximate Solution: 2D Poisson with Periodic BC');
shading interp;
figure(bvp+10)
surf(X, Y, src);
title('Source term: 2D Poisson with Periodic BC');
shading interp;
