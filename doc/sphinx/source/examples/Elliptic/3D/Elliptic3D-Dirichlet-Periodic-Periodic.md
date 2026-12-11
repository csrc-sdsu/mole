### Elliptic3D Dirichlet in X, Periodic in Y and Z

Solves the 3D Poisson equation with homogeneous Dirichlet boundary conditions on the $x$-faces and periodic boundary conditions in $y$ and $z$, and validates the numerical solution against a known exact solution.

$$
-\nabla^2 u(x,y,z) = f(x,y,z)
$$

with domain $x \in [-1,1]$, $y, z \in [0, 2\pi]$, forcing term

$$
f(x,y,z) = 16(1-x^2)\cos(4x) - 16x\sin(4x) + 2\big(\cos(4x) + \sin(2y) + \sin(4z)\big) + (1-x^2)\big(4\sin(2y) + 16\sin(4z)\big),
$$

and boundary conditions:

$$
\begin{aligned}
u(-1,y,z) &= 0, & u(1,y,z) &= 0, \\
u(x,0,z) &= u(x,2\pi,z), & u_y(x,0,z) &= u_y(x,2\pi,z), \\
u(x,y,0) &= u(x,y,2\pi), & u_z(x,y,0) &= u_z(x,y,2\pi).
\end{aligned}
$$

#### Mathematical Background

The exact solution is

$$
u(x,y,z) = \big(\cos(4x) + \sin(2y) + \sin(4z)\big)(1 - x^2)
$$

The factor $(1-x^2)$ is zero at $x = \pm 1$, so the solution satisfies the Dirichlet conditions on the $x$-faces. The terms $\sin(2y)$ and $\sin(4z)$ have periods $\pi$ and $\pi/2$, which both divide $2\pi$, so the solution and its derivatives take the same values on opposite $y$-faces and on opposite $z$-faces. Substituting the exact solution into $-\nabla^2 u$ gives the forcing term $f$ above.

Periodic boundary conditions connect opposite sides of teh domain in the $y$ and $z$ directions, so the solution repeats like a tile. They're used to model a small piece of something very large without simulating its edges.

The boundary conditions use MOLE's general form

$$
a\,u + b\,\frac{\partial u}{\partial n} = g,
$$

where $a = 1$, $b = 0$ gives a Dirichlet condition and $a = b = 0$ marks the face as periodic.

#### Implementation Details

The grid has $m = 49$ cells in $x$, $n = m+2 = 51$ cells in $y$, and $o = m+4 = 53$ cells in $z$. $\Delta x = 2/m$, $\Delta y = 2\pi/n$, $\Delta z = 2\pi/o$. The operators use order of accuracy $k = 2$.

Because the $y$ and $z$ directions wrap around, their grids have no boundary points only cell centers. The solution array therefore has size $(m + 2) \times n \times o$ instead of $(m+2) \times (n+2) \times (o+2)$.

The boundary condition arguments of `addScalarBC3D` are ordered as (left, right, bottom, top, front, back), meaning the faces $x=-1$, $x=1$, $y=0$, $y=2\pi$, $z=0$, $z=2\pi$:

| Argument | Value | Meaning |
|---|---|---|
| `dc` | `[1;1;0;0;0;0]` | $a = 1$ on the $x$-faces, $a = 0$ on the $y$- and $z$-faces |
| `nc` | `[0;0;0;0;0;0]` | $b = 0$ on every face |
| `v` | `{bcl; bcr; 0; 0; 0; 0}` | `bcl`, `bcr` are zero vectors of length $n \cdot o$; the periodic faces need no data, so their entries are placeholders |

With these values, the $x$-faces get $u = 0$ and the $y$- and $z$-faces (where $a = b = 0$) are treated as periodic.

The linear system is built in three steps:

1. **Operator.** `A = -lap3D(k, m, dx, n, dy, o, dz, dc, nc)` is the (negated) 3D mimetic Laplacian. Passing `dc` and `nc` lets `lap3D` build the periodic directions without boundary nodes.
2. **Right-hand side.** `b` is the forcing term $f$ evaluated on the grid and reshaped to a vector.
3. **Boundary conditions.** `[A0, b0] = addScalarBC3D(A, b, k, m, dx, n, dy, o, dz, dc, nc, v)` replaces the boundary rows of the system with the Dirichlet conditions on the $x$-faces.

The system `A0 * u = b0` is then solved with Octave's backslash operator.

#### Two Versions of This Example

MOLE has two scripts for this problem, `elliptic3DXDirichletYPeriodicZPeriodic.m` and `elliptic3DXDirichletYPerZPer.m`. They solve the same equation with the same boundary conditions and exact solution. The differences are the grid size ($m = 49$ in the first, $m = 29$ in the second) and the index used to pick the middle slice for plotting.

#### Results

The scripts plot the numerical and exact solutions on the middle YZ, XZ, and XY slices, and print the maximum and relative error. With $m = 49$, the maximum absolute error is about $2.1 \times 10^{-2}$ and the relative error (maximum error divided by the range of the exact solution) is about $0.44\%$. With $m = 29$, the maximum error is about $5.7 \times 10^{-2}$ ($1.2\%$).

```{figure} figures/elliptic3D_dirichlet_periodic.png
:width: 100%

Left: numerical solution on the middle XY slice ($z = \pi$), with $m = 49$. Right: absolute error $|u_e - u_a|$ on the same slice. The error is zero on the Dirichlet faces $x = \pm 1$ and largest in the interior.
```

Refining the grid shows the error decreasing by roughly a factor of 4 each time the cell size is halved, as expected for a second-order method:

| $m$ | Maximum error |
|---|---|
| 19 | $1.2 \times 10^{-1}$ |
| 29 | $5.7 \times 10^{-2}$ |
| 39 | $3.3 \times 10^{-2}$ |
| 49 | $2.1 \times 10^{-2}$ |

---

This example is implemented in:
- [Octave](https://github.com/csrc-sdsu/mole/blob/main/examples/octave/elliptic3DXDirichletYPeriodicZPeriodic.m) ($m = 49$)
- [Octave, alternative version](https://github.com/csrc-sdsu/mole/blob/main/examples/octave/elliptic3DXDirichletYPerZPer.m) ($m = 29$)

#### Variants

Related 3D examples:
- {doc}`Elliptic3D Neumann in X, Periodic in Y and Z <Elliptic3D-Neumann-Periodic-Periodic>`: the same exact solution with Neumann conditions on the $x$-faces
- {doc}`Elliptic3D Dirichlet in All Directions <Elliptic3D-Dirichlet-Dirichlet-Dirichlet>`: Dirichlet conditions on all six faces

The 1D version of a periodic problem is {doc}`Elliptic1D Periodic Boundary Conditions <../1D/Elliptic1D-Periodic-BC>`.
