# Curl2D

Uses the 2D mimetic curl operator `curl(k, m, dx, n, dy)` on the Taylor-Green vortex

```math
u(x,y) = \sin x \cos y, \qquad v(x,y) = -\cos x \sin y
```

with $x \in [0, 2\pi]$ and $y \in [0, 2\pi]$.

For a vector field $U = (u, v, w)$ that varies only in the $xy$-plane, the curl operator computes

```math
\nabla \times U = \frac{\partial w}{\partial y} \hat{\mathbf{i}} - \frac{\partial w}{\partial x} \hat{\mathbf{j}} + \left( \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} \right) \hat{\mathbf{k}}
```

Its input stacks $u$ at the points with $x$ at cell centers and $y$ at nodes, $v$ at the points with $x$ at nodes and $y$ at cell centers, and $w$ at the nodes. Its output stacks the three components of the curl, with the scalar curl $\partial v / \partial x - \partial u / \partial y$ last, at the cell centers.

## Vorticity

The vorticity of the Taylor-Green vortex is the scalar curl of its velocity,

```math
\omega(x,y) = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} = 2 \sin x \sin y
```

The example computes it with `w = 0` and takes the last block of the output. The maximum error against the exact vorticity decreases with the order of accuracy $k$ as expected:

| $k$ | $m = n$ | Maximum error | Rate |
|---|---|---|---|
| 2 | 20 | $8.01 \times 10^{-3}$ | |
| 2 | 40 | $2.04 \times 10^{-3}$ | 1.97 |
| 2 | 80 | $5.13 \times 10^{-4}$ | 1.99 |
| 4 | 20 | $1.64 \times 10^{-4}$ | |
| 4 | 40 | $5.66 \times 10^{-6}$ | 4.86 |
| 4 | 80 | $3.56 \times 10^{-7}$ | 3.99 |
| 6 | 20 | $1.93 \times 10^{-5}$ | |
| 6 | 40 | $1.69 \times 10^{-7}$ | 6.84 |
| 6 | 80 | $1.36 \times 10^{-9}$ | 6.96 |

The script also plots the computed vorticity for $k = 4$, $m = n = 40$, with the velocity field on top.

## Stream function

The same velocity is the curl of $(0, 0, \psi)$ with the stream function

```math
\psi(x,y) = \sin x \sin y, \qquad u = \frac{\partial \psi}{\partial y}, \qquad v = -\frac{\partial \psi}{\partial x}
```

The first two blocks of the output of `curl` applied to $(0, 0, \psi)$ are $u$ on the $x$-faces and $v$ on the $y$-faces, which is the input layout of the 2D divergence `div(k, m, dx, n, dy)`. The mimetic operators satisfy $\nabla \cdot (\nabla \times U) = 0$ exactly, so the computed velocity is divergence free to machine precision: the script prints a maximum divergence of about $10^{-14}$.

---
This example is implemented in [`curl2D.jl`](https://github.com/csrc-sdsu/mole/blob/main/julia/MOLE.jl/examples/operators/curl2D.jl)
