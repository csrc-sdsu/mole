"""
A Julia script that solves the 3D Poisson equation with Dirichlet boundary
conditions on all six faces using mimetic operators.

-(u_xx + u_yy + u_zz) = -6(x + y + z)

-1 < x < 1
-1 < y < 1
-1 < z < 1

Boundary Conditions:
u(-1, y, z) = -1 + y^3 + z^3
u( 1, y, z) =  1 + y^3 + z^3
u(x, -1, z) = -1 + x^3 + z^3
u(x,  1, z) =  1 + x^3 + z^3
u(x, y, -1) = -1 + x^3 + y^3
u(x, y,  1) =  1 + x^3 + y^3

Exact Solution:
u(x, y, z) = x^3 + y^3 + z^3
"""

using LinearAlgebra
using SparseArrays
using Plots

import MOLE: Operators

# Parameters
k = 2       # Order of accuracy
m = 29      # Number of cells in x-direction (odd, to plot the middle slice)
n = m + 2   # Number of cells in y-direction
o = m + 4   # Number of cells in z-direction
dx = 2 / m  # Step size in x-direction
dy = 2 / n  # Step size in y-direction
dz = 2 / o  # Step size in z-direction

path = joinpath(@__DIR__, "output") # Output path to store generated plots
mkpath(path)

# Grid: cell centers plus the boundary faces
xc = [-1; (-1 + dx / 2):dx:(1 - dx / 2); 1]
yc = [-1; (-1 + dy / 2):dy:(1 - dy / 2); 1]
zc = [-1; (-1 + dz / 2):dz:(1 - dz / 2); 1]

# Exact Solution
ue = [x^3 + y^3 + z^3 for x in xc, y in yc, z in zc]

# Operator
dc = (1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
A = -Operators.lap(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)

# RHS
b = vec([-6 * (x + y + z) for x in xc, y in yc, z in zc])

# Apply BCs: a u + b du/dn = g with a = 1 and b = 0 (Dirichlet) on every face.
# The rows of the 3D Laplacian at the boundary points are empty, so each one is
# replaced by u = g, with g the exact solution on that face.
boundary = vec([
    i in (1, m + 2) || j in (1, n + 2) || l in (1, o + 2) for i in 1:(m + 2),
    j in 1:(n + 2), l in 1:(o + 2)
])
A0 = spdiagm(0 => float.(.!boundary)) * A + spdiagm(0 => float.(boundary))
b0 = ifelse.(boundary, vec(ue), b)

# Approximate Solution
ua = A0 \ b0
ua = reshape(ua, m + 2, n + 2, o + 2)

# Plot the middle XY slice (z = 0)
p = (o + 3) ÷ 2
slice_plot(field, title) = Plots.heatmap(
    xc,
    yc,
    field',
    title = title,
    xlabel = "X",
    ylabel = "Y",
    aspect_ratio = :equal,
    xlims = (-1, 1),
    ylims = (-1, 1),
    colormap = :jet1,
)
Plots.png(
    Plots.plot(
        slice_plot(ua[:, :, p], "Approximate Solution u(x,y,0)"),
        slice_plot(abs.(ue[:, :, p] - ua[:, :, p]), "Absolute Error |ue - ua| (z = 0)"),
        layout = (1, 2),
        size = (1100, 450),
        margin = 5Plots.mm,
        show = false,
    ),
    joinpath(path, "elliptic3DXDYDZD.png"),
)

max_err = maximum(abs, ue - ua)
println("Maximum error: $max_err")
rel_err = 100 * max_err / (maximum(ue) - minimum(ue))
println("Relative error: $rel_err %")
