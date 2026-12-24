using Test, QuiverTools

@testset "Small quantum connections" begin
  N = QuiverTools.Singular.Nemo

  @testset "Projective space and scalar elimination" begin
    X = quantum_connection(QuiverModuliSpace(kronecker_quiver(5), [1, 1]))
    period = quantum_period(X)
    @test period == [
      m%5 == 0 ? factorial(big(m)) ÷ factorial(big(m÷5))^5 : 0 for m in 0:100
    ]
    @test quantum_period(X, 0) == [1]
    @test_throws ArgumentError quantum_period(X, -1)
    operator = quantum_differential_operator(X)
    @test sort!(collect(keys(operator))) == [0, 5]
    @test operator[0] == [0, 0, 0, 0, 0, 1]
    @test operator[5] == [-3125]
    spectrum = quantum_spectrum(X)
    @test spectrum.characteristic == spectrum.minimal
    @test spectrum.minimal == N.gen(parent(spectrum.minimal))^5 - 3125
  end

  @testset "Keep the two rulings separate" begin
    X = quantum_connection(Quiver([0 2 2; 0 0 0; 0 0 0]), ones(Int, 3))
    degrees = [b for b in keys(X.multiplication) if !iszero(b)]
    @test length(degrees) == 2
    @test all(sum(b .* X.anticanonical) == 2 for b in degrees)
    @test abs(N.det(N.matrix(N.QQ, stack(degrees)))) == 1
    @test quantum_period(X, 4) == [1, 0, 4, 0, 36]
    @test verify_flatness(X)
    spectrum = quantum_spectrum(X)
    @test any(f.jordan_blocks_per_root == [1, 1] for f in spectrum.factors)
    record = quantum_data(X; compact=true)
    @test !haskey(record, "divisor_matrices")
    @test divisor_matrices(record) == divisor_matrices(X)
    @test quantum_connection(record).monomials == X.monomials
    @test_throws ArgumentError quantum_connection(
      merge(record, Dict("anticanonical"=>[1, 1]))
    )
    # A spurious degree term must fail even when the period prefix is unchanged.
    X.multiplication[first(degrees)][1, 1] += 1
    @test_throws ErrorException verify_flatness(X)
  end

  @testset "Chambers and intersection methods" begin
    Q = Quiver([0 2 1; 0 0 2; 0 0 0])
    d = [1, 1, 2]
    X = quantum_connection(Q, d; integration=:localization)
    Y = quantum_connection(Q, d, [5, 1, -3] .// 2; integration=:relations)
    @test X.pairing == Y.pairing
    @test X.multiplication == Y.multiplication
    @test quantum_period(Y, 6) == [1, 0, 0, 6, 24, 0, 90]
    @test verify_flatness(Y)
    @test_throws ArgumentError quantum_connection(Q, d, [1, 5, -3])
    @test_throws ArgumentError quantum_connection(kronecker_quiver(3), [2, 2])
    @test_throws ArgumentError quantum_connection(
      Quiver([0 1 1; 0 0 1; 0 0 0]), ones(Int, 3)
    )
    @test_throws ArgumentError quantum_connection(
      Quiver([0 1 2; 0 0 0; 0 0 0]), ones(Int, 3)
    )
    # No vertex of dimension one. Compare both exact integration paths.
    K = kronecker_quiver(3)
    A = quantum_connection(K, [2, 3]; integration=:localization)
    B = quantum_connection(K, [2, 3]; integration=:relations)
    @test A.pairing == B.pairing
    @test A.multiplication == B.multiplication
    @test length(A.monomials) == 13
    @test quantum_connection(quantum_data(A)).multiplication == A.multiplication
  end

  @testset "Independent quantum Pieri matrices for Gr(2,7)" begin
    X = quantum_connection(kronecker_quiver(7), [1, 2])
    shapes = [(a, b) for a in 0:5 for b in 0:a]
    n = length(shapes)
    index = Dict(shape=>j for (j, shape) in enumerate(shapes))
    H, C, R = (N.zero_matrix(N.QQ, n, n) for _ in 1:3)
    for (j, (a, b)) in enumerate(shapes)
      if a < 5
        H[index[(a+1, b)], j] = 1
        C[index[(a+1, b+1)], j] = 1
      end
      b < a && (H[index[(a, b+1)], j] = 1)
      a == 5 && b > 0 && (R[index[(b-1, 0)], j] = 1)
    end
    # Express Chern monomials in the Schubert basis at degree zero.
    @test X.generators == [(2, 1), (2, 2)]
    change = N.zero_matrix(N.QQ, n, n)
    for (j, m) in enumerate(X.monomials)
      v = N.identity_matrix(N.QQ, n)[:, 1:1]
      for i in m
        v = (H, C)[i]*v
      end
      change[:, j:j] = v
    end
    @test N.rank(change) == n
    @test length(X.multiplication) == 2
    @test change * X.multiplication[[0]] == 7H * change
    @test change * X.multiplication[[1]] == 7R * change
    f = quantum_spectrum(X).characteristic
    @test f == N.charpoly(parent(f), 7*(H+R))
    # Use ordinary, unregularized Schubert coordinates for the reference.
    v = N.identity_matrix(N.QQ, n)[:, n:n]
    reference = [N.QQ(1)]
    for m in 1:100
      v = 7*(H+R)*v
      for (i, (a, b)) in enumerate(shapes)
        v[i, 1] = N.divexact(v[i, 1], N.QQ(m+10-a-b))
      end
      push!(reference, factorial(big(m))*v[n, 1])
    end
    @test quantum_period(X) == reference
  end
end
