# Elliptic3D X Dirichlet Y Dirichlet Z Dirichlet

Solves the 3D Poisson equation with non-homogeneous Dirichlet boundary conditions on all six faces of a cube

```math
- \nabla^2 u(x,y,z) = -6(x + y + z)
```

with $x \in [-1, 1]$, $y \in [-1, 1]$, and $z \in [-1, 1]$.

The boundary conditions are given by

```math
a u + b \nabla u \cdot \hat n = g
```

with $a = 1$, $b = 0$, and $g(x,y,z) = x^3 + y^3 + z^3$ on every face, which is equivalent to Dirichlet conditions on each face.

The true solution is

```math
u(x,y,z) = x^3 + y^3 + z^3
```

## Implementation

The grid has $m = 29$ cells in $x$, $n = m + 2$ cells in $y$, and $o = m + 4$ cells in $z$, with order of accuracy $k = 2$. The unknowns live at the cell centers and the boundary faces, giving $(m+2)(n+2)(o+2)$ unknowns.

The operator is the negated 3D mimetic Laplacian, `A = -lap(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)`, with `dc` $= (1.0, 1.0, 1.0, 1.0, 1.0, 1.0)$ and `nc` $= (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)$ for the left, right, bottom, top, front, and back faces.

MOLE.jl does not have a 3D version of `addScalarBC!` yet. With $b = 0$ it is not needed: the rows of the 3D Laplacian at the boundary points are empty, so each one is replaced by the equation $u = g$, with $g$ the exact solution on that face. This gives the same linear system as `addScalarBC3D` in the Octave version of this example.

## Results

The script plots the approximate solution and its absolute error on the middle $XY$ slice ($z = 0$), and prints the maximum and relative error. With the default grid the maximum absolute error is $1.2 \times 10^{-4}$, and the relative error (the maximum error divided by the range of the exact solution) is $0.002\%$, the same as the Octave version.

Refining the grid, the error decreases by about a factor of 8 each time the cell size is halved, as expected for $k = 2$:

| $m$ | Maximum error |
|---|---|
| 9 | $3.6 \times 10^{-3}$ |
| 19 | $4.2 \times 10^{-4}$ |
| 39 | $5.0 \times 10^{-5}$ |

With $k = 4$ the error is at the level of machine precision, as the fourth-order operators are exact for the cubic solution.

---
This example is implemented in [`elliptic3DXDirichletYDirichletZDirichlet.jl`](https://github.com/csrc-sdsu/mole/blob/main/julia/MOLE.jl/examples/elliptic/elliptic3DXDirichletYDirichletZDirichlet.jl)
