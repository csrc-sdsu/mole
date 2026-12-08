tol = 1e-9

@testset "Testing 2-D curl for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 2
    dx = 1.0 / m
    dy = 2.0 / n
    C = Operators.curl(k, m, dx, n, dy)
    @test issparse(C)

    nu, nv, nw = m * (n + 1), (m + 1) * n, (m + 1) * (n + 1)
    @test size(C) == (nv + nu + m * n, nu + nv + nw)

    @test norm(C * ones(nu + nv + nw)) < tol

    centers(q, d) = ((1:q) .- 0.5) .* d
    nodes(q, d) = collect(0:q) .* d
    xc, yc, xn, yn = centers(m, dx), centers(n, dy), nodes(m, dx), nodes(n, dy)

    # The curl of (0, 0, x + 2y) is exactly (2, -1, 0)
    w = vec([x + 2y for x in xn, y in yn])
    sol = C * [zeros(nu + nv); w]
    @test sol ≈ [fill(2.0, nv); fill(-1.0, nu); zeros(m * n)] atol = tol

    # The scalar curl of the rotation field (-y, x) is exactly 2
    u = vec([-y for x in xc, y in yn])
    v = vec([x for x in xn, y in yc])
    sol = C * [u; v; zeros(nw)]
    @test sol ≈ [zeros(nv + nu); fill(2.0, m * n)] atol = tol
end

@testset "Testing divergence of 2-D curl is zero for order k=$k" for k in 2:2:8
    m = 2 * k + 1
    n = m + 2
    dx = 1.0 / m
    dy = 2.0 / n
    C = Operators.curl(k, m, dx, n, dy)
    D = Operators.div(k, m, dx, n, dy)

    # The first two components of the curl of (0, 0, w) are a field on the x- and
    # y-faces, in the layout `div` expects
    nu, nv, nw = m * (n + 1), (m + 1) * n, (m + 1) * (n + 1)
    Cw = C[1:(nv + nu), (nu + nv + 1):end]
    @test norm(D * Cw, Inf) < tol
end

@testset "Testing 2-D curl entries for order k=2" begin
    k = 2
    m = 5
    n = 7
    dx = 1.0 / m
    dy = 1.0 / n
    C = Operators.curl(k, m, dx, n, dy)

    # Second-order curl assembled directly from its finite-difference formulas
    nu, nv = m * (n + 1), (m + 1) * n
    iu(i, j) = i + (j - 1) * m
    iv(i, j) = nu + i + (j - 1) * (m + 1)
    iw(i, j) = nu + nv + i + (j - 1) * (m + 1)
    rows, cols, vals = Int[], Int[], Float64[]
    entry!(r, c, val) = (push!(rows, r); push!(cols, c); push!(vals, val))
    for j in 1:n, i in 1:(m + 1)  # ∂w/∂y
        r = i + (j - 1) * (m + 1)
        entry!(r, iw(i, j + 1), 1 / dy)
        entry!(r, iw(i, j), -1 / dy)
    end
    for j in 1:(n + 1), i in 1:m  # -∂w/∂x
        r = nv + i + (j - 1) * m
        entry!(r, iw(i + 1, j), -1 / dx)
        entry!(r, iw(i, j), 1 / dx)
    end
    for j in 1:n, i in 1:m  # ∂v/∂x - ∂u/∂y
        r = nv + nu + i + (j - 1) * m
        entry!(r, iv(i + 1, j), 1 / dx)
        entry!(r, iv(i, j), -1 / dx)
        entry!(r, iu(i, j + 1), -1 / dy)
        entry!(r, iu(i, j), 1 / dy)
    end
    Cref = sparse(rows, cols, vals, size(C)...)

    @test C ≈ Cref
end
