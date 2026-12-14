### Elliptic3D Neumann in X, Periodic in Y and Z

Solves the 3D Poisson equation with Neumann boundary conditions on the $x$-faces and periodic boundary conditions in $y$ and $z$. Since no face fixes the value of $u$, the solution is only determined up to a constant, and the example shows how to handle that.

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
-u_x(-1,y,z) &= -2\big(\cos 4 + \sin(2y) + \sin(4z)\big), & u_x(1,y,z) &= -2\big(\cos 4 + \sin(2y) + \sin(4z)\big), \\
u(x,0,z) &= u(x,2\pi,z), & u_y(x,0,z) &= u_y(x,2\pi,z), \\
u(x,y,0) &= u(x,y,2\pi), & u_z(x,y,0) &= u_z(x,y,2\pi).
\end{aligned}
$$

#### Mathematical Background

The exact solution is the same as in the {doc}`Dirichlet–periodic example <Elliptic3D-Dirichlet-Periodic-Periodic>`:

$$
u(x,y,z) = \big(\cos(4x) + \sin(2y) + \sin(4z)\big)(1 - x^2)
$$

Here the $x$-faces use its derivative instead of its value. Differentiating,

$$
u_x = -4\sin(4x)(1-x^2) - 2x\big(\cos(4x) + \sin(2y) + \sin(4z)\big).
$$

At $x = \pm 1$ the first term vanishes, so $u_x(1,y,z) = -2(\cos 4 + \sin 2y + \sin 4z)$ and $u_x(-1,y,z) = 2(\cos 4 + \sin 2y + \sin 4z)$. MOLE uses the outward normal derivative $\partial u / \partial n$, which is $-u_x$ on the face $x = -1$ and $u_x$ on $x = 1$. Both equal $-2(\cos 4 + \sin 2y + \sin 4z)$, as in the boundary conditions above.

**Uniqueness up to a constant.** With only slop and matching conditions, the equation fixes the shape of teh solution but not its hieght. Adding ant constant to $u$ gives another valid solution, so the discrete matrix is singular. To compare with the exact solution, the script shifts the answer to match the exact solution at one point.

The boundary conditions use MOLE's general form

$$
a\,u + b\,\frac{\partial u}{\partial n} = g,
$$

with $a = 0, b = 1$ (Neumann) on the $x$-faces and $a = b = 0$ (periodic) on the $y$- and $z$-faces.

#### Implementation Details

The grid has $m = 39$ cells in $x$, $n = m+2 = 41$ cells in $y$, and $o = m+4 = 43$ cells in $z$, so $\Delta x = 2/m$, $\Delta y = 2\pi/n$, $\Delta z = 2\pi/o$. The operators use order of accuracy $k = 2$. As in the Dirichlet–periodic example, the periodic $y$ and $z$ grids contain only cell centers, so the solution array has size $(m+2) \times n \times o$.

The boundary condition arguments of `addScalarBC3D` are ordered as (left, right, bottom, top, front, back), meaning the faces $x=-1$, $x=1$, $y=0$, $y=2\pi$, $z=0$, $z=2\pi$:

| Argument | Value | Meaning |
|---|---|---|
| `dc` | `[0;0;0;0;0;0]` | $a = 0$ on every face |
| `nc` | `[1;1;0;0;0;0]` | $b = 1$ on the $x$-faces, $b = 0$ elsewhere |
| `v` | `{bcl; bcr; 0; 0; 0; 0}` | `bcl`, `bcr` hold $-2(\cos 4 + \sin 2y + \sin 4z)$ on the $x$-faces; the periodic faces need no data |

In the script, `bcl` and `bcr` are computed on the full grid and then restricted to the first and last $x$-planes with `squeeze(bcl(1,:,:))` and `squeeze(bcr(end,:,:))`, giving vectors of length $n \cdot o$.

The linear system is built and solved as follows:

1. **Operator.** `A = -lap3D(k, m, dx, n, dy, o, dz, dc, nc)` is the (negated) 3D mimetic Laplacian.
2. **Right-hand side.** `b` is the forcing term $f$ evaluated on the grid and reshaped to a vector.
3. **Boundary conditions.** `[A0, b0] = addScalarBC3D(A, b, k, m, dx, n, dy, o, dz, dc, nc, v)` replaces the boundary rows with the Neumann conditions.
4. **Solve.** `ua = A0\b0`. Because the matrix is singular, Octave returns one particular solution, which can be shifted by a very large constant.
5. **Fix the constant.** `ua = ua - ua(1) + ue(1)` shifts the numerical solution so that it matches the exact solution at the first grid point. Any other single point, or matching the average values, would work as well.

#### Results

The script plots the numerical and exact solutions on the middle YZ, XZ, and XY slices, and prints the maximum and relative error. After the constant is fixed, the maximum absolute error is about $3.6 \times 10^{-2}$ and the relative error (maximum error divided by the range of the exact solution) is about $0.74\%$.

```{figure} figures/elliptic3D_neumann_periodic.png
:width: 100%

Left: numerical solution on the middle XY slice ($z = \pi$). Right: absolute error $|u_e - u_a|$ on the same slice. Unlike the Dirichlet–periodic example, the error is not forced to zero on the $x$-faces, since only the derivative is prescribed there.
```

Refining the grid shows the error decreasing by roughly a factor of 4 each time the cell size is halved, as expected for a second-order method:

| $m$ | Maximum error |
|---|---|
| 19 | $1.5 \times 10^{-1}$ |
| 29 | $6.0 \times 10^{-2}$ |
| 39 | $3.6 \times 10^{-2}$ |
| 49 | $2.5 \times 10^{-2}$ |

---

This example is implemented in:
- [Octave](https://github.com/csrc-sdsu/mole/blob/main/examples/octave/elliptic3DXNeumannYPeriodicZPeriodic.m)

#### Variants

Related 3D examples:
- {doc}`Elliptic3D Dirichlet in X, Periodic in Y and Z <Elliptic3D-Dirichlet-Periodic-Periodic>`: the same exact solution with Dirichlet conditions on the $x$-faces

The 1D version with Neumann conditions on both ends is {doc}`Elliptic1D Left Neumann, Right Neumann <../1D/Elliptic1D-Left-Neumann-Right-Neumann>`.
