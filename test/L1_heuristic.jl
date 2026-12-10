import MultivariatePolynomials
using SumOfSquares
using Test, LinearAlgebra
using DynamicPolynomials
using SetProg
using Polyhedra

@testset "L1 heuristic" begin
    @polyvar x y
    p = 2x^2*y + 3x + 4y^2 - 5x^4*y^2 + 6x^2
    @test SetProg.rectangle_integrate(p, [2, 3]) ≈ -672

    Q = [6 5 4
         5 3 2
         4 2 1]
    q = SumOfSquares.GramMatrix(Q, MultivariatePolynomials.monomials([x, y], 2))
    @test SetProg.rectangle_integrate(polynomial(q), [2, 3]) ≈ 3465.6

    @test SetProg.rectangle_integrate(polynomial(q), [1, 1]) ≈ 472/45

    subset = SetProg.Sets.PolySet(4, q)
    v_rep(a, b) = polyhedron(convexhull([a, b], [-a, -b], [-a, b], [a, -b]))
    h_rep(a, b) = polyhedron(HalfSpace([1, 0], a) ∩ HalfSpace([-1,  0], a) ∩
                             HalfSpace([0, 1], b) ∩ HalfSpace([ 0, -1], b))
    v_square = v_rep(1.0, 1.0)
    h_square = h_rep(1.0, 1.0)
    for square in [v_square, h_square]
        set = SetProg.Sets.Piecewise([subset, subset, subset, subset], square)
        @test SetProg.l1_integral(set, nothing) ≈ 472/45
    end

    Q = [1 2
         2 3]
    @test SetProg.rectangle_integrate(polynomial(Q, [x, y]), [2, 3]) ≈ 248

    @test SetProg.rectangle_integrate(polynomial(Q, [x, y]), [1, 1]) ≈ 16/3

    ell = SetProg.Sets.Ellipsoid(Symmetric(Q))
    for square in [v_square, h_square]
        set = SetProg.Sets.Piecewise([ell, ell, ell, ell], square)
        @test SetProg.l1_integral(set, nothing) ≈ 16/3
    end

    Δ = polyhedron(convexhull([0.0, 0.0], [1.0, 0.0], [1.0, 0.5]))
    Q = [0.0 0.5
         0.5 0.0]
    ell = SetProg.Sets.Ellipsoid(Symmetric(Q))
    @test SetProg.l1_integral(ell, Δ) ≈ 1/32
    Q = [1.0 0.0
         0.0 0.0]
    ell = SetProg.Sets.Ellipsoid(Symmetric(Q))
    @test SetProg.l1_integral(ell, Δ) ≈ 1/8
    Q = [0.0 0.0
         0.0 1.0]
    ell = SetProg.Sets.Ellipsoid(Symmetric(Q))
    @test SetProg.l1_integral(ell, Δ) ≈ 1/96
end

@testset "Gauss-Jacobi rule" begin
    for α in 0:3, n in 1:15
        t, w = SetProg._gauss_jacobi(n, α)
        for k in 0:(2n-1)
            exact = factorial(big(k)) * factorial(big(α)) / factorial(big(k + α + 1))
            @test sum(w .* t .^ k) ≈ exact rtol = 1e-10
        end
    end
end

@testset "Perspective-dual ellipsoid rectangle integral" begin
    @polyvar z x[1:2]
    ell = SetProg.Sets.Ellipsoid(Symmetric([2.0 0.0; 0.0 3.0]))
    householder = SetProg.Sets.Householder(ell, dot(x, ell.Q * x) - z^2, zeros(2), z, x)
    set = SetProg.Sets.perspective_dual(householder)
    vertex = [1.0, 2.0]
    @test SetProg.l1_integral(set, vertex) ≈ SetProg.l1_integral(polar(ell), vertex)
end
