tol = 1e-9

@testset "Testing non periodic 1-D divergence for order k=$k" for k in 2:2:8
    m = 2*k+1
    D = Operators.div(k, m, 1/m)
    @test issparse(D)
    field = ones(m+1, 1)
    sol = D*field
    @test norm(sol) < tol
end

@testset "Testing periodic 1-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    dx = 1.0 / (m - 1)
    dc = (0.0, 0.0)
    nc = (0.0, 0.0)
    D = Operators.div(k, m, dx, dc = dc, nc = nc)
    @test issparse(D)
    field = ones(m, 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 1-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    ticks = sort(rand(m + 1))
    D = Operators.div(k, ticks)
    @test issparse(D)
    field = ones(m + 1, 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 2-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / m
    dy = 1.0 / n
    D = Operators.div(k, m, dx, n, dy)
    @test issparse(D)
    field = ones((m + 1) * n + m * (n + 1), 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing periodic 2-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / (m - 1)
    dy = 1.0 / (n - 1)
    dc = (0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0)
    D = Operators.div(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(D)
    field = ones(2*m*n, 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 2-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    dx = 1.0 / (m - 1)
    dy = 1.0 / n
    dc = (0.0, 0.0, 1.0, 1.0)
    nc = (0.0, 0.0, 0.0, 0.0)
    D = Operators.div(k, m, dx, n, dy, dc = dc, nc = nc)
    @test issparse(D)
    field = ones(m*n + m*(n+1), 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 2-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    xticks = sort(rand(m + 1))
    yticks = sort(rand(n + 1))
    D = Operators.div(k, xticks, yticks)
    @test issparse(D)
    field = ones((m + 1) * n + m * (n + 1), 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing non periodic 3-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 2.0 / n
    dz = 3.0 / o
    D = Operators.div(k, m, dx, n, dy, o, dz)
    @test issparse(D)
    nfaces = (m + 1) * n * o + m * (n + 1) * o + m * n * (o + 1)
    @test size(D) == ((m + 2) * (n + 2) * (o + 2), nfaces)
    field = ones(nfaces, 1)
    @test norm(D * field) < tol
    # The divergence of (x, 2y, 3z) is exactly 6 in every cell, and the
    # boundary rows are zero
    centers(q, d) = ((1:q) .- 0.5) .* d
    faces(q, d) = collect(0:q) .* d
    xc, yc, zc = centers(m, dx), centers(n, dy), centers(o, dz)
    flux = [
        vec([x for x in faces(m, dx), y in yc, z in zc]);
        vec([2y for x in xc, y in faces(n, dy), z in zc]);
        vec([3z for x in xc, y in yc, z in faces(o, dz)])
    ]
    sol = reshape(D * flux, m + 2, n + 2, o + 2)
    expected = zeros(m + 2, n + 2, o + 2)
    expected[2:(end - 1), 2:(end - 1), 2:(end - 1)] .= 6
    @test sol ≈ expected
end

@testset "Testing periodic 3-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    D = Operators.div(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(D)
    @test size(D) == (m * n * o, 3 * m * n * o)
    # With periodic boundaries the divergence is the negative adjoint of the gradient
    G = Operators.grad(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test D ≈ -G'
    field = ones(3 * m * n * o, 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing mixed periodicity 3-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    dx = 1.0 / m
    dy = 1.0 / n
    dz = 1.0 / o
    dc = (0.0, 0.0, 1.0, 1.0, 0.0, 0.0)
    nc = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    D = Operators.div(k, m, dx, n, dy, o, dz, dc = dc, nc = nc)
    @test issparse(D)
    nfaces = m * n * o + m * (n + 1) * o + m * n * o
    @test size(D) == (m * (n + 2) * o, nfaces)
    field = ones(nfaces, 1)
    sol = D * field
    @test norm(sol) < tol
end

@testset "Testing non uniform 3-D divergence for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 1
    o = m + 2
    # Stretched grids: faces at (i/m)^p
    xticks = (collect(0:m) ./ m) .^ 1.5
    yticks = (collect(0:n) ./ n) .^ 2.0
    zticks = (collect(0:o) ./ o) .^ 1.2
    D = Operators.div(k, xticks, yticks, zticks)
    @test issparse(D)
    nfaces = (m + 1) * n * o + m * (n + 1) * o + m * n * (o + 1)
    @test size(D) == ((m + 2) * (n + 2) * (o + 2), nfaces)
    field = ones(nfaces, 1)
    @test norm(D * field) < tol
    mid(f) = (f[1:(end - 1)] .+ f[2:end]) ./ 2
    flux = [
        vec([x for x in xticks, y in mid(yticks), z in mid(zticks)]);
        vec([2y for x in mid(xticks), y in yticks, z in mid(zticks)]);
        vec([3z for x in mid(xticks), y in mid(yticks), z in zticks])
    ]
    sol = reshape(D * flux, m + 2, n + 2, o + 2)
    @test all(sol[2:(end - 1), 2:(end - 1), 2:(end - 1)] .≈ 6)
end
