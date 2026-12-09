### Elliptic2D Curvilinear Periodic

Solves the 2D Laplace equation on a curved annular domain. An annular domain is
the ring-shaped region between two concentric circles.

$$
\nabla^2 u(x,y)=0
$$

The domain is

$$
1 < r < 2,\qquad 0 < \theta < 2\pi,
$$

with

$$
x=r\cos(\theta),\qquad y=r\sin(\theta).
$$

The angular direction is periodic:

$$
u(r,0)=u(r,2\pi).
$$

Dirichlet boundary conditions are imposed on the inner and outer circular
boundaries, $r=1$ and $r=2$.

This corresponds to the call to
`addScalarBC2D(L,B,k,m,dx,n,dy,dc,nc,v)`, with

$$
dc=[0,0,1,1], \qquad nc=[0,0,0,0],
$$

specifying periodic conditions in the angular direction and Dirichlet
conditions on the inner and outer circular boundaries.

The exact solution is

$$
u(x,y)=x^2-y^2.
$$

The grid is created using radial and angular coordinates and then mapped to
Cartesian coordinates. The example uses `grad2DCurv` and `div2DCurv` to
construct the Laplacian on this curved grid.

Using the parameters in the example, the computed solution has:

- Maximum absolute error: $2.95961\times10^{-6}$
- Maximum relative error: $3.69951\times10^{-5}$

The example produces plots of the approximate solution and the exact
solution.

This example is implemented in:

- [Octave](https://github.com/csrc-sdsu/mole/blob/main/examples/octave/elliptic2DCurvPeriodic.m)