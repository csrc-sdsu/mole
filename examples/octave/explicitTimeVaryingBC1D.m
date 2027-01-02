function result = explicitTimeVaryingBC1D(m, equation, boundary)
% EXPLICITTIMEVARYINGBC1D Manufactured heat/wave solution with nonzero BCs.
%   result = explicitTimeVaryingBC1D(m, equation, boundary)
%   m: number of cells (default 40), equation: 'heat' or 'wave',
%   boundary: 'neumann-neumann' or 'neumann-robin'.
%   No plots or interactive input: returns final state and error diagnostics.
%
%   Spatial discretization: order-two mimetic Laplacian on [0,1].
%   Time discretization: forward Euler for heat, centered differences for wave.
%   Boundary equations are algebraic constraints, solved AFTER the interior
%   update using the boundary data at the NEW time. No full implicit PDE solve.
%
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1; m = 40; end
    if nargin < 2; equation = 'heat'; end
    if nargin < 3; boundary = 'neumann-robin'; end
    assert(isscalar(m) && m >= 5 && m == floor(m), 'm must be an integer >= 5');
    assert(any(strcmp(equation, {'heat', 'wave'})), 'Unknown equation');
    assert(any(strcmp(boundary, {'neumann-neumann', 'neumann-robin'})), 'Unknown boundary case');

    % Make the example runnable from any working directory, without changing
    % the caller's path after it finishes.
    old_path = path;
    restore_path = onCleanup(@() path(old_path));
    here = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(here, '..', '..', 'src', 'octave')));

    k = 2;
    dx = 1/m;
    x = [0, ((1:m)-0.5)*dx, 1]';
    I = 2:m+1;
    B = [1, m+2];
    alpha = 0.3;
    c = 1;
    T = 0.2;

    % Exact solution u(x,t) = exp(-t)*(1+x+sin(pi*x)).
    phi = 1 + x + sin(pi*x);
    phi_xx = -pi^2*sin(pi*x);
    exact = @(t) exp(-t)*phi;

    % a*u + b*du/dn = g, where du/dn=-u_x at x=0 and +u_x at x=1.
    dc = [0;0];
    nc = [1;1];
    if strcmp(boundary, 'neumann-robin')
        dc(2) = 1;
    end
    g = @(t) exp(-t)*(dc.*[1;2] + nc.*[-(1+pi);1-pi]);

    if strcmp(equation, 'heat')
        source = @(t) exp(-t)*(-phi-alpha*phi_xx);
        dt_limit = 0.2*dx^2/alpha;
    else
        source = @(t) exp(-t)*(phi-c^2*phi_xx);
        dt_limit = 0.2*dx/c;
    end
    steps = ceil(T/dt_limit);
    dt = T/steps;  % land at exactly T

    L = lap(k, m, dx);
    G = grad(k, m, dx);

    % Extract ONLY the boundary rows from addScalarBC1D. Since the
    % coefficients dc,nc are constant, these rows can be cached. g(t) varies.
    [Abc, ~] = addScalarBC1D(speye(m+2), zeros(m+2,1), ...
                             k, m, dx, dc, nc, g(0));
    C = Abc(B,:);
    Cbb = C(:,B);
    Cbi = C(:,I);

    % Initial interior values are exact; project the boundary values to
    % satisfy the discrete (not merely continuous) boundary constraints.
    u = exact(0);
    u(B) = Cbb \ (g(0)-Cbi*u(I));
    residual = norm(boundary_residual(u, 0, G, dc, nc, g), inf);
    stale_residual = 0;
    start = 0;

    % The wave equation needs a second time level. A Taylor step using the
    % known initial velocity u_t(x,0)=-phi and PDE acceleration is second order.
    if strcmp(equation, 'wave')
        previous = u;
        acceleration = c^2*L*previous + source(0);
        u(I) = previous(I) - dt*phi(I) + 0.5*dt^2*acceleration(I);
        u(B) = Cbb \ (g(dt)-Cbi*u(I));
        residual = max(residual, norm(boundary_residual(u, dt, G, dc, nc, g), inf));
        stale_residual = max(stale_residual, norm(boundary_residual(u, 0, G, dc, nc, g), inf));
        start = 1;
    end

    for j = start:steps-1
        t = j*dt;
        t_new = (j+1)*dt;
        lu = L*u;
        f = source(t);
        next = zeros(m+2,1);

        % Evolve only the cell-center unknowns.
        if strcmp(equation, 'heat')
            next(I) = u(I) + dt*(alpha*lu(I) + f(I));
        else
            next(I) = 2*u(I) - previous(I) + dt^2*(c^2*lu(I) + f(I));
        end

        % The two boundary unknowns are determined by the new interior
        % values and new-time boundary data, never by an Euler/leapfrog step.
        next(B) = Cbb \ (g(t_new)-Cbi*next(I));

        % Check directly against the outward derivative, rather than
        % merely reusing the linear system that imposed the condition.
        residual = max(residual, norm(boundary_residual(next, t_new, G, dc, nc, g), inf));
        % A negative control: the same final values must NOT satisfy stale BC data.
        stale_residual = max(stale_residual, norm(boundary_residual(next, t, G, dc, nc, g), inf));
        if strcmp(equation, 'wave')
            previous = u;
        end
        u = next;
    end

    result = struct('x', x, 'u', u, 'exact', exact(T), ...
                    'max_error', norm(u-exact(T), inf), ...
                    'max_boundary_residual', residual, ...
                    'max_stale_boundary_residual', stale_residual, ...
                    'dt', dt, 'steps', steps, 'final_time', T);
end

function r = boundary_residual(u, t, G, dc, nc, g)
    du = G*u;
    r = dc.*u([1,end]) + nc.*[-du(1);du(end)] - g(t);
end
