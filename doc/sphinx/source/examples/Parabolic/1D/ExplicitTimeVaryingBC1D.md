# Explicit time-varying scalar boundary conditions (heat and wave)

The `addScalarBC1D` function replaces boundary rows of a linear system with
algebraic boundary equations. For an explicit time integrator, do **not** treat
those rows as time derivatives. Update the cell centers explicitly, then solve
the two boundary equations with the updated interior state and the boundary
data at the **new** time.

This headless manufactured-solution example demonstrates nonzero, time-varying
Neumann–Neumann and Neumann–Robin conditions for the heat and wave equations on
the nonperiodic interval $0\le x\le 1$. It is not an implicit PDE solver; only
the two boundary values are recovered by a small linear solve at each step.

## Manufactured problem

Choose the exact solution

$$
u(x,t)=e^{-t}\phi(x),\qquad \phi(x)=1+x+\sin(\pi x).
$$

For the heat equation $u_t=\alpha u_{xx}+f$ with $\alpha=0.3$, the source is
$f=e^{-t}(-\phi-\alpha\phi_{xx})$. For the wave equation
$u_{tt}=c^2u_{xx}+f$ with $c=1$, use $f=e^{-t}(\phi-c^2\phi_{xx})$
and initial velocity $u_t(x,0)=-\phi(x)$. Both begin with $u(x,0)=\phi(x)$.
The exact source is evaluated at cell centers. The exact boundary function
is

$$
a u+b\partial_n u=g(t),\qquad
g(t)=e^{-t}\begin{bmatrix}
a_L-b_L(1+\pi)\\
2a_R+b_R(1-\pi)
\end{bmatrix}.
$$

Here subscripts $L,R$ denote the two boundary faces.
The left outward derivative is $-u_x(0,t)$; the right is $+u_x(1,t)$.
The example uses `dc=[0;0]` or `dc=[0;1]`, and `nc=[1;1]`.
Each boundary supplies **one** constraint.

## Separating the interior and boundary equations

Let $I$ denote the $m$ cell centers, $B$ the two boundary points, and
$L=\mathrm{lap}(2,m,\Delta x)$. Extract the two boundary rows $C$ from
`addScalarBC1D`, and partition their columns as $C_I$ and $C_B$.
Since the boundary coefficients are constant, $C$ can be built once.

For forward Euler (heat), advance only the cell centers:

$$
U_I^{n+1}=U_I^n+\Delta t(\alpha (LU^n)_I+f_I(t_n)).
$$

For centered differences (wave), use

$$
U_I^{n+1}=2U_I^n-U_I^{n-1}+\Delta t^2(c^2(LU^n)_I+f_I(t_n)).
$$

The wave example initializes the second time level by a Taylor step with the
known initial velocity and PDE acceleration. Initial boundary values also
need to satisfy the discrete constraint; pointwise exact boundary samples
need not satisfy a finite-difference derivative exactly.

After **every** interior update, including the first wave step, recover
the boundary values from

$$
C_B U_B^{n+1}=g(t_{n+1})-C_I U_I^{n+1}.
$$

In Octave/MATLAB:

```matlab
[Abc, ~] = addScalarBC1D(speye(m+2), zeros(m+2,1), k, m, dx, dc, nc, g(0));
B = [1, m+2];
I = 2:m+1;
C = Abc(B,:);
next(B) = C(:,B) \ (g(t_new)-C(:,I)*next(I));
```

The solve is $2\times2$ even though the interior has $m$ unknowns. Use a
coupled block solve rather than separate endpoint divisions in the general
case. For time-varying **coefficients** $a,b$, rebuild the boundary rows at
the new time rather than caching them. The explicit method still needs a
stable step size; the example selects conservative steps for its order-two
operators, $\Delta t\le0.2\Delta x^2/\alpha$ (heat) or
$\Delta t\le0.2\Delta x/c$ (wave). These are example-specific choices, not
universal stability bounds for all boundary types or orders.

## Run and verify

From the repository root:

```matlab
addpath('examples/octave');
for eq = {'heat','wave'}
    for bc = {'neumann-neumann','neumann-robin'}
        for m = [20,40,80]
            r = explicitTimeVaryingBC1D(m,eq{1},bc{1});
            fprintf('%s %s m=%d error=%.6g boundary=%.3g\n', ...
                    eq{1},bc{1},m,r.max_error,r.max_boundary_residual);
        end
    end
end
```

The final time is $T=0.2$. Observed maximum absolute errors in GNU Octave
11.3.0, including boundary points:

| Equation | Boundary | $m=20$ | $m=40$ | $m=80$ | Finest refinement rate |
| --- | --- | ---: | ---: | ---: | ---: |
| Heat | Neumann–Neumann | 5.46050e-4 | 1.44722e-4 | 3.72100e-5 | 1.96 |
| Heat | Neumann–Robin | 4.75665e-4 | 1.21122e-4 | 3.13049e-5 | 1.95 |
| Wave | Neumann–Neumann | 4.29702e-4 | 1.16833e-4 | 3.03057e-5 | 1.95 |
| Wave | Neumann–Robin | 4.29702e-4 | 1.16833e-4 | 3.03057e-5 | 1.95 |

The error decreases at approximately second order under these coupled
refinements (since forward Euler uses $\Delta t=O(\Delta x^2)$ and centered
differences uses $\Delta t=O(\Delta x)$). The maximum direct outward-flux
boundary residual across all 12 runs is below $10^{-12}$. A negative control
evaluates each updated state against the *old* boundary data, which gives
a nonzero residual in every run. This checks the timing of the constraints,
not only the final solution values. The regression checks are included in
`tests/octave/testAddScalarBC.m`.

[Octave/MATLAB example source](https://github.com/csrc-sdsu/mole/blob/main/examples/octave/explicitTimeVaryingBC1D.m).
