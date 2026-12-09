# Transport 1D

This example solves a one-dimensional advection-reaction-dispersion problem using MOLE.jl. It is based on the existing C++ [`transport1D.cpp`](https://github.com/csrc-sdsu/mole/blob/main/examples/cpp/transport1D.cpp) example.

The problem is based on the [original formulation](https://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/html/final-22.html).

The problem models the transport of a concentration field through advection and hydrodynamic dispersion.

## Problem Setup

The computational domain is

```math
x \in [0,130] \; \mathrm{m}
```

with $m = 26$ cells. The spatial step is therefore

```math
\Delta x = \frac{130 - 0}{26} = 5 \; \mathrm{m}.
```

The simulation is run for $4$ years using $208$ iterations. The operator order of accuracy is

```math
k = 2.
```

The physical parameters used in the example are:

- dispersivity: $5 \; \mathrm{m}$,
- pore-water velocity: $15 \; \mathrm{m/year}$,
- retardation factor: $R = 2.5$, and
- initial concentration: $C_0 = 1 \; \mathrm{mmol/kgw}$.

The hydrodynamic dispersion coefficient is obtained by multiplying the dispersivity by the pore-water velocity,

```math
D_h = 5 \times 15 = 75 \; \mathrm{m^2/year}.
```

The initial time step is

```math
\Delta t = \frac{4}{208} \; \mathrm{years};
```

and the time step used in the concentration update is adjusted by the retardation factor,

```math
\Delta t_R = \frac{\Delta t}{R}.
```

## Mimetic Operators

The example uses three one-dimensional MOLE operators:

- the gradient operator $\mathbf{G}$ to compute the concentration gradient,
- the divergence operator $\mathbf{D}$ to compute the divergence of the dispersive and advective fluxes, and
- the interpolation operator $\mathbf{I}$ to interpolate the concentration from cell centers to faces.

These operators are constructed in MOLE.jl as

```julia
G = Operators.grad(k, m, dx)
D = Operators.div(k, m, dx)
I = Operators.interpol(m, 0.5)
```

The concentration vector has $m+2$ entries. The gradient and interpolated concentration contain $m+1$ face values, which is also the size of the velocity vector.

## Initial Condition

The concentration field is initially zero except at the left boundary, where

```math
C(0) = C_0 = 1.
```

The velocity is constant throughout the domain,

```math
V = 15 \; \mathrm{m/year}.
```

## Boundary Condition

A reflection condition is imposed at the right boundary. The concentration at the right boundary is set equal to the adjacent concentration value.

In the Julia implementation, which uses one-based indexing, this condition is

```julia
C[m + 2] = C[m + 1]
```

and is applied after every concentration update.

## Time Integration

The concentration is advanced using a first-order forward-time scheme.

At each time step, the concentration is updated according to

```math
C^{n+1}
=
C^n
+
\Delta t_R
\left[
\mathbf{D}
\left(
D_h \mathbf{G} C^n
\right)
-
\mathbf{D}
\left(
V \odot \mathbf{I} C^n
\right)
\right],
```

where $\odot$ denotes element-wise multiplication.

The corresponding Julia update is

```julia
C .+= dt .* (D * (dis .* (G * C)) - D * (V .* (I * C)))
```

The first term represents the dispersive contribution, while the second term represents the advective contribution.

The time integration follows the behavior of the existing C++ example and uses the iteration range

```julia
for i in 0:iter
```

After every update, the right reflection boundary condition is applied.

## Output

At the end of the simulation, the example prints the final concentration vector.

It also generates a plot of the final concentration profile as a function of position. The plot is saved as

```text
examples/parabolic/output/transport1D.png
```

The Julia implementation was compared with the existing C++ `transport1D.cpp` example using the same numerical parameters. The resulting concentration values agree with the C++ results up to the precision reported by the C++ implementation.

---

This example is implemented in [`transport1D.jl`](https://github.com/csrc-sdsu/mole/blob/main/julia/MOLE.jl/examples/parabolic/transport1D.jl).