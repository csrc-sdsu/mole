% ====================== Test 7 =====================
% 1D Helmholtz Sturm Liouville: Dirichlet, Robin BC
% u'' + mu^2 u = 0, 0 < x < 1, u'(0) = 0, u(1) + u'(1) = cos(mu) - mu*sin(mu)
% exact solution: u(x) = cos(mu*x)
% ===================================================
% example that uses addScalarBC
%
close all; clc;

exampleDir = fileparts(mfilename('fullpath'));
octaveDir = fileparts(fileparts(exampleDir));
addpath(fullfile(octaveDir, 'src', 'grids'));
addpath(fullfile(octaveDir, 'src', 'sys'));
addpath(fullfile(octaveDir, 'src', 'operators'));
addpath(fullfile(octaveDir, 'src', 'boundaries'));

k = 2;
bvp = 7; 
m = 150;
dx = 1/m;

% MOLE grid the operator and the boundary conditions are both defined on
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx));

xc = [0 dx/2: dx:1-dx/2 1]';
t = 'Helmholtz DE u" + mu^2 u = 0, 0 < x < 1, u''(0) = 0, u(1) + u''(1) = cos(mu) - mu sin(mu), with exact solution u(x) = cos(mu x)';
ue = cos(0.86*xc); % exact solution
% a0 u + b0 du/dn = g on each side, ordered [left; right]
alpha = [0;1];      % a0: zero on the left makes it Neumann there
beta = [1;1];       % b0: nonzero on both, so the right side is Robin
v = {0;cos(0.86) - 0.86*sin(0.86)};     % g:  one value per side
bcObj = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);
A = lap(k,grid) + (0.86^2)*speye(m+2,m+2); % mu = 0.86
b = zeros(size(A,2),1);
[A0,b0] = addScalarBC(A,b,k,bcObj,valuesObj);
ua = A0\b0; % approximate solution

% plot
figure(bvp)
plot(xc,ue,'b*',xc,ua,'ro');
title(t); %,'interpreter','latex');
xlabel('x');
ylabel('u');
legend({'exact','approx'});
