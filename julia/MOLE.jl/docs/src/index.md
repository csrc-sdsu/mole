# MOLE: Mimetic Operators Library Enhanced

MOLE is a library that implements high-order mimetic operators to solve partial differential equations.
This site provides documentation for the Julia implementation of MOLE.
More information can be found on the [main documentation site](https://mole-docs.readthedocs.io/en/main/) and the [GitHub repository](https://github.com/csrc-sdsu/mole).

## Getting Started

MOLE.jl is registered in the [General](https://github.com/JuliaRegistries/General) Julia registry under the package name `MOLE`. To install it, start Julia, enter the `pkg` mode by pressing `]`, and type

```julia
pkg> add MOLE
```

or, equivalently, from the command line:

```sh
julia -e 'using Pkg; Pkg.add("MOLE")'
```

Once installed, load the library in your scripts or in the REPL with

```julia
using MOLE
```

## Using MOLE.jl from source

To run the examples and the test suite, build the documentation, or contribute to MOLE.jl, clone the [MOLE repository](https://github.com/csrc-sdsu/mole) locally. Then navigate to the location where the repository has been cloned to and go to the `mole/julia/MOLE.jl` sub-directory. From here, you can access the library via the REPL or the command line.

### From the REPL

In `mole/julia/MOLE.jl`, start Julia using the command `julia --project=.`. Next, the package library needs to be instantiated and pre-compiled. Enter the `pkg` mode by pressing `]`, then type the commands `instantiate` and `precompile` (one at a time). This should activate the MOLE.jl package and install the necessary dependencies.

Then, to run a script such as myScript.jl, you can use the following command in the REPL:

```julia
include("path/to/myScript.jl")
```

### From the command line

In `mole/julia/MOLE.jl`, use the following commands to instatiate and precompile the MOLE package:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

```sh
julia --project=. -e 'using Pkg; Pkg.precompile()'
```

Then, to run a script such as `myScript.jl`, use the command

```sh
julia --project=. path/to/myScript.jl
```

## Running the test suite

To run the unit tests, first enter the Julia REPL as in the above section (that is, by running the command `julia --project=.` from the directory `mole/julia/MOLE.jl`). Next, enter the `pkg` mode by pressing `]`, then type the command `test`. The results of the unit tests should be displayed to your console.

## Building the documentation

MOLE.jl uses [Documenter.jl](https://documenter.juliadocs.org/stable/) to build its Julia implementation documentation. From the `mole/julia/MOLE.jl` directory, navigate to the `docs/` directory, with 

```sh
cd docs/
```

### From the REPL

To build the documentation from the `docs/` directory, start Julia with the command `julia --project=.`. You should see the Julia REPL starting with the `(docs)` environment. Next, enter the `pkg` mode by pressing `]`, and then type the commands `instantiate` and `precompile` (one at a time). This should activate the `docs` environment (specific to build the documentation) and install the necessary dependencies.

Then, to build the documentation you can use the following command in the REPL:

```julia
include("make.jl")
```

### From the command line

To build the documentation from the `docs/` directory, use the following commands to instatiate and precompile the documentation environment:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

```sh
julia --project=. -e 'using Pkg; Pkg.precompile()'
```

Then build the documentation with the command

```sh
julia --project=. make.jl
```

### Preview the documentation

Once you have built the documentation (either from the REPL or the command line), you can inspect the documentation in `docs/build` with the `index.html` file as the homepage.

## Functions

### Grids

The `Grids` module provides the grid data structures. A grid stores dimensionality, topology, spacing, coordinates, and boundary metadata in one object.

Example of usage:

```julia
using MOLE.Grids

grid = makeGrid(m=64, n=64, dx=1/64, dy=1/64)

grid.dim
grid.topology
grid.nodes
grid.faces
grid.centers
```

```@docs
MOLE.Grids.makeGrid
MOLE.Grids.validateGrid
MOLE.Grids.Grid
MOLE.Grids.BoundaryMetadata
```

### Operators

```@docs
MOLE.Operators.div(k::Int, m::Int, dx; dc::NTuple{2,T}, nc::NTuple{2,T})
MOLE.Operators.div(k::Int, ticks::AbstractVector)
MOLE.Operators.div(k::Int, m::Int, dx, n::Int, dy; dc::NTuple{4,T}, nc::NTuple{4,T})
MOLE.Operators.div(k::Int, xticks::AbstractVector, yticks::AbstractVector)
MOLE.Operators.div(k::Int, m::Int, dx, n::Int, dy, o::Int, dz; dc::NTuple{6,T}, nc::NTuple{6,T})
MOLE.Operators.div(k::Int, xticks::AbstractVector, yticks::AbstractVector, zticks::AbstractVector)
MOLE.Operators.grad(k::Int, m::Int, dx; dc::NTuple{2,T}, nc::NTuple{2,T})
MOLE.Operators.grad(k::Int, ticks::AbstractVector)
MOLE.Operators.grad(k::Int, m::Int, dx, n::Int, dy; dc::NTuple{4,T}, nc::NTuple{4,T})
MOLE.Operators.grad(k::Int, xticks::AbstractVector, yticks::AbstractVector)
MOLE.Operators.grad(k::Int, m::Int, dx, n::Int, dy, o::Int, dz; dc::NTuple{6,T}, nc::NTuple{6,T})
MOLE.Operators.grad(k::Int, xticks::AbstractVector, yticks::AbstractVector, zticks::AbstractVector)
MOLE.Operators.lap(k::Int, m::Int, dx; dc::NTuple{2,T}, nc::NTuple{2,T})
MOLE.Operators.lap(k::Int, m::Int, dx, n::Int, dy; dc::NTuple{4,T}, nc::NTuple{4,T})
MOLE.Operators.lap(k::Int, m::Int, dx, n::Int, dy, o::Int, dz; dc::NTuple{6,T}, nc::NTuple{6,T})
MOLE.Operators.interpol(m::Int, c::Real)
MOLE.Operators.interpol(::Val{:centers_to_faces}, k::Int, m::Int)
MOLE.Operators.interpol(::Val{:faces_to_centers}, k::Int, m::Int)
MOLE.Operators.interpol(::Val{:centers_to_faces}, k::Int, m::Int, n::Int)
MOLE.Operators.interpol(::Val{:faces_to_centers}, k::Int, m::Int, n::Int)
```

### Utilities

```@docs
MOLE.BCs.robinBC(k::Int, m::Int, dx, a, b)
MOLE.BCs.robinBC(k::Int, m::Int, dx, n::Int, dy, a, b)
MOLE.BCs.ScalarBC1D{T}
MOLE.BCs.ScalarBC2D{T}
MOLE.BCs.addScalarBC!(A::SparseMatrixCSC, b::AbstractVector, bc::MOLE.BCs.ScalarBC1D, k::Integer, m::Integer, dx)
MOLE.BCs.addScalarBC!(A::SparseMatrixCSC, b::AbstractVector, bc::MOLE.BCs.ScalarBC2D, k::Integer, m::Integer, dx, n::Integer, dy)
```

## Examples

The MOLE library contains examples demonstrating how to use the operators, in a broad range of partial differential equations (PDEs). More information on the mathematical content can be found in the [main MOLE documentation](https://mole-docs.readthedocs.io/en/main/examples/index.html).

```@contents
:maxdepth: 2
:caption: Examples
:name: examples-nav

src/examples/
```

Currently, the following examples are available in the MOLE Julia package.

- Elliptic Problems
  - 1D Examples
    - ```elliptic1D```: A script that solves the 1D Poisson's equation with Robin boundary conditions using mimetic operators.
  - 2D Examples
    - ```elliptic2DXDirichletYDirichlet```: A script that solves the 2D Laplace equation, $\nabla^2 u = 0$, with Dirichlet boundary conditions in $x$ and $y$ using mimetic operators.
    - ```elliptic2DXPerYDirichlet```: A script that solves the 2D Laplace equation, $\nabla^2 u = 0$, with periodic bonudary conditions in $x$ and Dirichlet boundary conditions in $y$ using mimetic operators.
- Hyperbolic Problems
  - 1D Examples
    - ```burgers1D```: A script that solves the 1D conservative form of inviscid Burgers equation using mimetic operators.
    - ```hyperbolic1D```: A script that solves the 1D Hyperbolic Equation with Periodic boundary conditions using mimetic operators.
- Parabolic Problems
  - 2D Examples
    - ```parabolic2D```: A script that solves the 2D heat equation, $u_t = \nu \nabla^2 u$, with Dirichlet boundary conditions in $x$ and $y$ using mimetic operators.
- Navier-Stokes Problems
  - 2D Navier-Stokes Examples
    - ```cylinder_flow_2D.jl```: A script that solves the 2D incompressible Navier-Stokes equations in a channel with a solid cylindrical obstacle.
