#=
    SPDX-License-Identifier: GPL-3.0-or-later
    © 2008-2024 San Diego State University Research Foundation (SDSURF).
    See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
=#

using LinearAlgebra
using SparseArrays

# ------------------
# 2-D Curl Operators
# ------------------

@doc raw"""
    curl(k, m, dx, n, dy)

Returns a two-dimensional non periodic mimetic curl operator with three components. This
is often called a 2.5D curl operator. It computes the standard 3D curl of a vector field
``U(x, y) = (u(x, y, z), v(x, y, z), w(x, y, z))`` that has three directional components
but only varies across a 2D plane (``\frac{\partial}{\partial z} = 0``). Setting
``\frac{\partial}{\partial z} = 0`` in a standard 3D curl formula, we obtain

```math
\nabla_{2D} \times U = \frac{\partial w}{\partial y} \hat{\mathbf{i}}
- \frac{\partial w}{\partial x} \hat{\mathbf{j}}
+ \left( \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} \right) \hat{\mathbf{k}}
```

The input is a vector field with three components, stacked in this order (x varies
fastest within each block):

1. the x-component, at the `m × (n+1)` points with x at cell centers and y at nodes
2. the y-component, at the `(m+1) × n` points with x at nodes and y at cell centers
3. the z-component, at the `(m+1) × (n+1)` nodes

The output stacks the three components of the curl:

1. `∂w/∂y`, at the `(m+1) × n` points with x at nodes and y at cell centers
2. `-∂w/∂x`, at the `m × (n+1)` points with x at cell centers and y at nodes
3. `∂v/∂x - ∂u/∂y`, the scalar curl, at the `m × n` cell centers

so the operator is a sparse matrix of size
`(n(m+1) + (n+1)m + nm) × ((n+1)m + n(m+1) + (n+1)(m+1))`.

# Arguments
- `k::Int`: Order of accuracy
- `m::Int`: Number of cells in x-direction
- `dx`: Step size in x-direction
- `n::Int`: Number of cells in y-direction
- `dy`: Step size in y-direction
"""
function curl(k::Int, m::Int, dx, n::Int, dy)

    # Interior rows of the one-dimensional divergences: derivatives from the faces
    # (or nodes) of an axis to its cell centers
    Dx = divNonPeriodic(k, m, dx)[2:(end - 1), :]
    Dy = divNonPeriodic(k, n, dy)[2:(end - 1), :]

    nu = m * (n + 1)        # x-component unknowns
    nv = (m + 1) * n        # y-component unknowns
    nw = (m + 1) * (n + 1)  # z-component unknowns

    C = [
        spzeros(nv, nu) spzeros(nv, nv) kron(Dy, sparse(I, m + 1, m + 1))
        spzeros(nu, nu) spzeros(nu, nv) -kron(sparse(I, n + 1, n + 1), Dx)
        -kron(Dy, sparse(I, m, m)) kron(sparse(I, n, n), Dx) spzeros(m * n, nw)
    ]

end
