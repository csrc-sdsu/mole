tol = 1e-9

@testset "Testing non periodic 1-D gradient for order k=$k" for k in 2:2:8
    m = 2*k+1
    G = Operators.grad(k, m, 1/m)
    @test issparse(G)
    field = ones(m+2, 1)
    sol = G*field
    @test norm(sol) < tol
end

@testset "Testing periodic 1-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    dx = 1.0 / (m - 1)
    dc = (0.0, 0.0)
    nc = (0.0, 0.0)
    G = Operators.grad(k, m, dx, dc = dc, nc = nc)
    @test issparse(G)
    field = ones(m, 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 1-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    ticks = sort(rand(m + 2))
    G = Operators.grad(k, ticks)
    @test issparse(G)
    field = ones(m + 2, 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 2-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    G = Operators.grad(k, m, dx, n, dy)
    @test issparse(G)
    field = ones((m + 2) * (n + 2), 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing periodic 2-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    dc = (0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0)
    G = Operators.grad(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(G)
    field = ones(m * n, 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 2-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    dc = (0.0, 0.0, 1.0, 1.0)
    nc = (0.0, 0.0, 1.0, 1.0)
    G = Operators.grad(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(G)
    field = ones(m * (n + 2), 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 2-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    xticks = sort(rand(m + 2))
    yticks = sort(rand(n + 2))
    G = Operators.grad(k, xticks, yticks)
    @test issparse(G)
    field = ones((m + 2) * (n + 2), 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 3-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 2.0 / n
    dz = 3.0 / o
    G = Operators.grad(k, m, dx, n, dy, o, dz)
    @test issparse(G)
    nfx, nfy, nfz = (m + 1) * n * o, m * (n + 1) * o, m * n * (o + 1)
    @test size(G) == (nfx + nfy + nfz, (m + 2) * (n + 2) * (o + 2))
    @test G == Operators.gradNonPeriodic(k, m, dx, n, dy, o, dz)
    field = ones((m + 2) * (n + 2) * (o + 2), 1)
    @test norm(G * field) < tol
    # The gradient of x + 2y + 3z is exactly (1, 2, 3) on every face
    centers(q, d) = [0.0; ((1:q) .- 0.5) .* d; q * d]
    u = [x + 2y + 3z for x in centers(m, dx), y in centers(n, dy), z in centers(o, dz)]
    sol = G * vec(u)
    @test sol ≈ [fill(1.0, nfx); fill(2.0, nfy); fill(3.0, nfz)]
end

@testset "Testing periodic 3-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    G = Operators.grad(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(G)
    @test size(G) == (3 * m * n * o, m * n * o)
    @test G == Operators.gradPeriodic(k, m, dx, n, dy, o, dz)
    field = ones(m * n * o, 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 3-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 1.0, 1.0, 0.0, 0.0)
    nc = (0.0, 0.0, 1.0, 1.0, 0.0, 0.0)
    G = Operators.grad(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(G)
    @test size(G) == (m * n * o + m * (n + 1) * o + m * n * o, m * (n + 2) * o)
    field = ones(m * (n + 2) * o, 1)
    sol = G * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 3-D gradient for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    # Stretched grids: faces at (i/m)^p, ticks at the cell centers and boundaries
    function ticks(q, p)
        f = (collect(0:q) ./ q) .^ p
        return [f[1]; (f[1:(end - 1)] .+ f[2:end]) ./ 2; f[end]]
    end
    xticks, yticks, zticks = ticks(m, 1.5), ticks(n, 2.0), ticks(o, 1.2)
    G = Operators.grad(k, xticks, yticks, zticks)
    @test issparse(G)
    nfx, nfy, nfz = (m + 1) * n * o, m * (n + 1) * o, m * n * (o + 1)
    @test size(G) == (nfx + nfy + nfz, (m + 2) * (n + 2) * (o + 2))
    field = ones((m + 2) * (n + 2) * (o + 2), 1)
    @test norm(G * field) < tol
    u = [x + 2y + 3z for x in xticks, y in yticks, z in zticks]
    sol = G * vec(u)
    @test sol ≈ [fill(1.0, nfx); fill(2.0, nfy); fill(3.0, nfz)]
end
