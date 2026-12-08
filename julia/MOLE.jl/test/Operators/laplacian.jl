tol = 1e-10

@testset "Testing non periodic 1-D laplacian for order k=$k" for k in 2:2:8
    m = 2*k+1
    L = Operators.lap(k, m, 1/m)
    @test issparse(L)
    field = ones(m+2, 1)
    sol = L*field
    @test norm(sol) < tol
end

@testset "Testing periodic 1-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    dx = 1.0 / m
    dc = (0.0, 0.0)
    nc = (0.0, 0.0)
    L = Operators.lap(k, m, dx, dc = dc, nc = nc)
    @test issparse(L)
    field = ones(m, 1)
    sol = L * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 2-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    L = Operators.lap(k, m, dx, n, dy)
    @test issparse(L)
    field = ones((m + 2) * (n + 2), 1)
    sol = L * field
    @test norm(sol) < tol
end

@testset "Testing periodic 2-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    dc = (0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0)
    L = Operators.lap(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(L)
    field = ones(m * n, 1)
    sol = L * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 2-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    dc = (0.0, 0.0, 1.0, 1.0)
    nc = (0.0, 0.0, 0.0, 0.0)
    L = Operators.lap(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(L)
    field = ones(m * (n + 2), 1)
    sol = L * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 3-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 2.0 / n
    dz = 3.0 / o
    L = Operators.lap(k, m, dx, n, dy, o, dz)
    @test issparse(L)
    @test size(L) == ((m + 2) * (n + 2) * (o + 2), (m + 2) * (n + 2) * (o + 2))
    @test L ≈ Operators.div(k, m, dx, n, dy, o, dz) * Operators.grad(k, m, dx, n, dy, o, dz)
    field = ones((m + 2) * (n + 2) * (o + 2), 1)
    @test norm(L * field) < tol
    # The laplacian of x^2 + 2y^2 + 3z^2 is exactly 12 in every cell
    centers(q, d) = [0.0; ((1:q) .- 0.5) .* d; q * d]
    u = [
        x^2 + 2y^2 + 3z^2 for x in centers(m, dx), y in centers(n, dy),
        z in centers(o, dz)
    ]
    sol = reshape(L * vec(u), m + 2, n + 2, o + 2)
    @test all(isapprox.(sol[2:(end - 1), 2:(end - 1), 2:(end - 1)], 12; atol = 1e-8))
end

@testset "Testing periodic 3-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    L = Operators.lap(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(L)
    @test size(L) == (m * n * o, m * n * o)
    field = ones(m * n * o, 1)
    sol = L * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 3-D laplacian for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 1.0, 1.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    L = Operators.lap(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(L)
    @test size(L) == (m * (n + 2) * o, m * (n + 2) * o)
    field = ones(m * (n + 2) * o, 1)
    sol = L * field
    @test norm(sol) < tol
end
