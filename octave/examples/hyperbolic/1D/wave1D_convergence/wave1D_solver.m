function [R_error, dx, u_num_centers, x_centers] = wave1D_solver(m,dt)
% WAVE1D_SOLVER Solves the 1D Wave Equation using Mimetic Finite Differences.
%
%   formulation: d2u/dt2 = c^2 * div(grad(u))
%   scheme:      Spatial: 2nd Order Mimetic Operators (MOLE library)
%                Temporal: Velocity Verlet (Leapfrog)
%
%   Input:
%       m : Number of cells in the spatial grid.
%       dt : Time step size.
%
%   Outputs:
%       R_error       : Discrete Relative L2 norm error against exact solution.
%       dx            : Grid spacing.
%       u_num_centers : Numerical solution vector (interior points).
%       x_centers     : Coordinate vector of cell centers.

    % =========================================================================
    % 1. Physical Parameters and Grid Configuration
    % =========================================================================
    k = 2;              % Spatial order of accuracy
    a = 0; b = 1;       % Domain boundaries [0, 1]
    dx = (b-a)/m;       % Grid spacing
    c = 2;              % Wave speed
    T_final = 0.35;      % Simulation duration
    Nt = ceil(T_final/dt);

    % Coordinate system: Cell centers (staggered grid)
    % Used for evaluating initial functions on the interior nodes.
    x_centers = (a + dx/2 : dx : b - dx/2)'; % Column vector of size m

    % =========================================================================
    % 2. Mimetic Operators Setup
    % =========================================================================
    % Build the MOLE grid the operator is defined on. The domain [0, 1]
    % already starts at the origin, so no shift is needed. No periodic flag
    % is given, so both ends of x are boundaries.
    grid = validateGrid(struct('topology', 'uniform', 'm', m, 'dx', dx));

    % Initialize Mimetic Laplacian operator
    % Size is (m+2) x (m+2) to accommodate boundary values (ghost points)
    L = lap(k, grid);

    % Impose Boundary Conditions on the operator matrix (Dirichlet u=0)
    % This ensures the operator behaves correctly at the edges.
    L(1, :) = 0;
    L(1, 1) = 1;       % Left boundary
    L(end, :) = 0;
    L(end, end) = 1;  % Right boundary

    % Define the Force Function (RHS)
    % F = c^2 * Laplacian * u
    F_op = @(u) (c^2) .* (L * u);

    % =========================================================================
    % 3. Initial Conditions
    % =========================================================================
    % Initialize state vector 'u' with size m+2 (includes boundaries)
    u = zeros(m+2, 1);

    % Populate interior nodes (indices 2 to m+1)
    ICU = @(x) sin(pi*x) + sin(2*pi*x);
    u(2:end-1) = ICU(x_centers);

    % Enforce Boundary Conditions (indices 1 and m+2)
    u(1) = 0;
    u(end) = 0;

    % Initialize velocity vector 'v' (du/dt = 0 initially)
    v = zeros(m+2, 1);

    % =========================================================================
    % 4. Time Integration (Velocity Verlet / Leapfrog)
    % =========================================================================

    % Calculate initial acceleration
    acc = F_op(u);

    % Enforce zero acceleration at boundaries to maintain strict Dirichlet BCs
    acc(1) = 0; acc(end) = 0;

    for t = 1:Nt
        % a) Half-step velocity update
        %v = v + 0.5 * dt * acc;
        u = u + dt * v + 0.5 * dt^2 * acc;
        acc_old = acc;

        % b) Recalculate forces (acceleration) based on new position
        acc = F_op(u);
        acc(1) = 0; acc(end) = 0;

        % d) Full-step velocity update
        v = v + 0.5 * dt * (acc_old + acc);
    end

    % =========================================================================
    % 5. Error Analysis
    % =========================================================================
    % Analytical solution
    T_simulated = Nt * dt;

    % Analytical solution evaluated at cell centers using T_simulated
    u_exact_centers = sin(pi*x_centers)*cos(pi*c*T_simulated) + ...
                  sin(2*pi*x_centers)*cos(2*pi*c*T_simulated);
    u_num_centers = u(2:end-1);
    % Compute discrete relative Error Norm
    diff = u_num_centers - u_exact_centers;
    norm_error = sqrt(sum(diff.^2) * dx);
    norm_exact = sqrt(sum(u_exact_centers.^2) * dx);
    R_error = norm_error / norm_exact;

end
