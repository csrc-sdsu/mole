% ====================== Test 6 =====================
% 1D Helmholtz Sturm Liouville: Dirichlet, Dirichlet BC
% u'' + u = 0, 0 < x < 3, u(0) = 0, u(3) = sin(3)
% exact solution: u(x) = sin(x)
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
bvp = 6; 
m = 40;
dx = 3/m;

% MOLE grid the operator and the boundary conditions are both defined on
grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx));

xc = [0 dx/2: dx:3-dx/2 3]';
t = 'Helmholtz DE u" + u = 0, 0 < x < 3, u(0) = 0, u(3) = sin(3), with exact solution u(x) = sin(x)';
ue = sin(xc); % exact solution
% a0 u + b0 du/dn = g on each side, ordered [left; right]
alpha = [1;1];      % a0: nonzero on both ends makes this Dirichlet
beta = [0;0];       % b0: no normal-derivative term
v = {0;sin(3)};     % g:  one value per side
bcObj = makeBC(alpha, beta, grid);
valuesObj = makeBCValues(v, grid);
A = lap(k,grid) + speye(m+2,m+2);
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
