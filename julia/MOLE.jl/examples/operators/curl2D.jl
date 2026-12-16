"""
A Julia script that uses the 2D mimetic curl operator on the Taylor-Green vortex

u(x, y) =  sin(x) cos(y)
v(x, y) = -cos(x) sin(y)

0 < x < 2 pi
0 < y < 2 pi

1. Vorticity: the scalar curl of the velocity (u, v) is compared with the exact
   vorticity

   omega(x, y) = dv/dx - du/dy = 2 sin(x) sin(y)

   for orders of accuracy k = 2, 4, 6 on successively refined grids.

2. Stream function: the same velocity is the curl of (0, 0, psi) with
   psi(x, y) = sin(x) sin(y). The velocity computed this way is checked to be
   divergence free to machine precision, as the identity div(curl) = 0 holds
   exactly for the mimetic operators.
"""

using LinearAlgebra
using SparseArrays
using Printf
using Plots

import MOLE: Operators

path = joinpath(@__DIR__, "output") # Output path to store generated plots
mkpath(path)

# Exact fields
u_exact(x, y) = sin(x) * cos(y)
v_exact(x, y) = -cos(x) * sin(y)
omega_exact(x, y) = 2 * sin(x) * sin(y)
psi_exact(x, y) = sin(x) * sin(y)

# Cell centers and nodes of a uniform axis with q cells of size d
centers(q, d) = ((1:q) .- 0.5) .* d
nodes(q, d) = collect(0:q) .* d

"""
    vorticity(k, m, n)

Computes the vorticity of the Taylor-Green vortex with the mimetic curl of order `k`
on an `m × n` grid, and returns it at the cell centers with the grid.
"""
function vorticity(k, m, n)
    dx = 2pi / m
    dy = 2pi / n
    xc, yc = centers(m, dx), centers(n, dy)
    xn, yn = nodes(m, dx), nodes(n, dy)

    C = Operators.curl(k, m, dx, n, dy)

    # Input layout of curl: u at (x centers, y nodes), v at (x nodes, y centers),
    # and the z-component at the nodes (zero for this planar flow)
    u = vec([u_exact(x, y) for x in xc, y in yn])
    v = vec([v_exact(x, y) for x in xn, y in yc])
    w = zeros((m + 1) * (n + 1))

    # The third block of the output is the scalar curl at the cell centers
    omega = (C * [u; v; w])[(end - m * n + 1):end]

    return reshape(omega, m, n), xc, yc
end

# 1. Vorticity and its convergence
println("Vorticity of the Taylor-Green vortex, maximum error")
println(" k    m = n    error        rate")
for k in (2, 4, 6)
    err_prev = NaN
    for m in (20, 40, 80)
        omega, xc, yc = vorticity(k, m, m)
        err = maximum(abs, omega - [omega_exact(x, y) for x in xc, y in yc])
        rate = isnan(err_prev) ? "" : @sprintf("%.2f", log2(err_prev / err))
        @printf(" %d    %3d      %.3e    %s\n", k, m, err, rate)
        err_prev = err
    end
end

# 2. Velocity from the stream function, and its divergence
k = 4
m = 40
n = 40
dx = 2pi / m
dy = 2pi / n
xc, yc = centers(m, dx), centers(n, dy)
xn, yn = nodes(m, dx), nodes(n, dy)

C = Operators.curl(k, m, dx, n, dy)
D = Operators.div(k, m, dx, n, dy)

# Curl of (0, 0, psi): the first two output blocks are (dpsi/dy, -dpsi/dx), on the
# x-faces and the y-faces, which is the input layout of the 2D divergence
psi = vec([psi_exact(x, y) for x in xn, y in yn])
velocity = (C * [zeros(m * (n + 1) + (m + 1) * n); psi])[1:(end - m * n)]

div_velocity = D * velocity
@printf("\nMaximum divergence of curl(0, 0, psi): %.3e\n", maximum(abs, div_velocity))

u_faces = reshape(velocity[1:((m + 1) * n)], m + 1, n)
u_err = maximum(abs, u_faces - [u_exact(x, y) for x in xn, y in yc])
@printf("Maximum error of u = dpsi/dy:          %.3e\n", u_err)

# Plot the computed vorticity with the velocity field
omega, xc, yc = vorticity(k, m, n)
plt = Plots.heatmap(
    xc,
    yc,
    omega',
    title = "Taylor-Green vortex: mimetic vorticity (k = $k)",
    xlabel = "x",
    ylabel = "y",
    colorbar_title = "ω(x,y)",
    aspect_ratio = :equal,
    xlims = (0, 2pi),
    ylims = (0, 2pi),
    colormap = :balance,
    show = false,
)
s = 1:4:m # Subsample the arrows
Plots.quiver!(
    plt,
    vec([x for x in xc[s], y in yc[s]]),
    vec([y for x in xc[s], y in yc[s]]),
    quiver = (
        0.4 .* vec([u_exact(x, y) for x in xc[s], y in yc[s]]),
        0.4 .* vec([v_exact(x, y) for x in xc[s], y in yc[s]]),
    ),
    color = :black,
)
Plots.png(plt, joinpath(path, "curl2D_vorticity.png"))
