# Factor T = S P by anticanonical degree. A matrix entry has z-exponent
# pⱼ - pᵢ - g. Only pᵢ ≤ D+1-g can contribute to the residue, directly or
# through a later product. Keep rectangular blocks throughout this step.
function factorize(X, H, classes, build)
  n = length(H.degrees)
  negative = Operator[]
  positive = Operator[]
  multiplication = Operator()
  mirror = Dict{Degree,Scalar}()
  by_degree = [Degree[] for _ in 1:(X.dimension + 1)]
  for beta in keys(classes)
    push!(by_degree[-sum(X.theta .* beta)], beta)
  end
  for g in eachindex(by_degree)
    limit = X.dimension+1-g
    height = last(H.rows[limit + 1])
    residual = Operator()
    for beta in by_degree[g]
      residual[beta] = build(beta, classes[beta], limit)
    end
    for h in 1:(g - 1)
      for (a, A) in negative[h], (b, B) in positive[g - h]
        key = a+b
        product = A[1:height, 1:size(B, 1)]*B
        iszero(product) && continue
        residual[key] = haskey(residual, key) ? residual[key]-product : -product
      end
    end
    push!(negative, Operator())
    push!(positive, Operator())
    for (beta, block) in residual
      # Reuse the residual as the negative part, extracting the nonnegative
      # powers and a copy of the z⁻¹ coefficient in the same pass.
      regular = Nemo.zero_matrix(QQ, height, n)
      residue = Nemo.zero_matrix(QQ, n, n)
      for j in 1:n
        degree = H.degrees[j]-g
        if degree >= 0
          for i in 1:last(H.rows[degree + 1])
            regular[i, j] = block[i, j]
            block[i, j] = 0
          end
        end
        if degree >= -1
          for i in H.rows[degree + 2]
            residue[i, j] = g*block[i, j]
          end
        end
      end
      iszero(regular) || (positive[g][beta] = regular)
      iszero(block) || (negative[g][beta] = block)
      if g == 1 && !iszero(residue[1, 1])
        correction = residue[1, 1]
        mirror[beta] = correction
        for i in 1:n
          residue[i, i] -= correction
        end
      end
      iszero(residue) && continue
      iszero(residue[:, 1:1]) || error("positive degree acts nontrivially on the unit")
      pairing = H.metric*residue
      pairing == transpose(pairing) || error("Poincaré adjointness failed at $beta")
      multiplication[beta] = residue
    end
  end
  return multiplication, mirror
end

function component(d, edges, integration)
  X = Geometry(d, edges)
  classes = lift_classes(X)
  # Thin quivers never require polynomial interpolation for insertions.
  thin = isempty(X.roots)
  limit = maximum((X.dimension+1+sum(X.theta .* b) for b in keys(classes)); init=0)
  large = binomial(big(sum(last, X.arrows)), sum(d)-1) > 50000
  relations = integration == :relations || (integration == :auto && large)
  samples = relations ? directions(X, X.dimension) : nothing
  top = relations ? relation_top(X, samples) : localized_top(X)
  H = cohomology(X, top)
  tables = cup_tables(X, H)
  if thin
    build_thin = (beta, lifts, k) -> thin_insertions(X, H, tables, beta, only(lifts), k)
    multiplication, mirror = factorize(X, H, classes, build_thin)
  else
    points = isnothing(samples) ? directions(X, limit) : samples
    interpolation = Interpolation(X, H, points, limit)
    build = (_, lifts, k) -> insertions(X, H, interpolation, lifts, k)
    multiplication, mirror = factorize(X, H, classes, build)
  end
  return (; X, H, tables, multiplication, mirror)
end

# Removing an articulation of dimension one trivializes a common line
# bundle. Each factor is normalized at that vertex. Tensor products use
# the last factor as fastest index, matching the catalogue convention.
function factor_vertices(d, edges)
  adjacency = [Int[] for _ in d]
  for (i, j, _) in edges
    push!(adjacency[i], j)
    push!(adjacency[j], i)
  end
  best = typemax(Int)
  factors = [collect(eachindex(d))]
  for h in findall(isone, d)
    seen = falses(length(d))
    seen[h] = true
    parts = Vector{Int}[]
    for start in eachindex(d)
      seen[start] && continue
      vertices = [start]
      seen[start] = true
      for i in vertices, j in adjacency[i]
        seen[j] && continue
        seen[j] = true
        push!(vertices, j)
      end
      push!(parts, push!(sort!(vertices), h))
    end
    length(parts) > 1 || continue
    size = maximum(sum(d[part]) for part in parts)
    if size < best
      factors, best = parts, size
    end
  end
  return factors
end

function tensor(A, B)
  m, n = size(A, 1), size(B, 1)
  result = Nemo.zero_matrix(QQ, m*n, m*n)
  for i in 1:m, j in 1:m
    a = A[i, j]
    iszero(a) && continue
    result[((i - 1) * n + 1):(i * n), ((j - 1) * n + 1):(j * n)] = a*B
  end
  return result
end

function embed(matrix, left, right)
  left > 1 && (matrix = tensor(Nemo.identity_matrix(QQ, left), matrix))
  right > 1 && (matrix = tensor(matrix, Nemo.identity_matrix(QQ, right)))
  return matrix
end

function assemble(d, edges, theta, parts, integration)
  factors = map(parts) do vertices
    positions = Dict(i=>j for (j, i) in enumerate(vertices))
    arrows = [
      (positions[i], positions[j], m) for (i, j, m) in edges
      if haskey(positions, i) && haskey(positions, j)
    ]
    component(d[vertices], arrows, integration)
  end
  lattice = character_basis(d)
  picard = lattice[2:end, :]
  inverse = inv(Nemo.matrix(QQ, lattice))
  anticanonical = [
    Int(Nemo.ZZ(-sum(theta[i]*inverse[i, j] for i in eachindex(d))))
    for j in 2:length(d)
  ]
  @assert transpose(picard)*anticanonical == -theta
  sizes = [length(f.H.basis) for f in factors]
  rank = prod(sizes)
  zero = zeros(Int, length(d)-1)
  multiplication = Operator(zero=>Nemo.zero_matrix(QQ, rank, rank))
  mirror = Dict{Degree,Scalar}()
  classical = [Nemo.zero_matrix(QQ, rank, rank) for _ in anticanonical]
  basis = [Int[]]
  degrees = [0]
  metric = Nemo.identity_matrix(QQ, 1)
  generators = Tuple{Int,Int}[]
  twist = copy(first(factors).X.twist)
  if length(parts)>1
    twist = zeros(Int, length(d))
    twist[last(first(parts))] = 1
  end

  for (i, f) in enumerate(factors)
    vertices = parts[i]
    X, H = f.X, f.H
    offset = length(generators)
    append!(generators, [(vertices[j], k) for (j, k) in X.generators])
    basis = [vcat(a, b .+ offset) for a in basis for b in H.basis]
    degrees = [a+b for a in degrees for b in H.degrees]
    metric = i==1 ? H.metric : tensor(metric, H.metric)
    left, right = prod(sizes[1:(i - 1)]), prod(sizes[(i + 1):end])
    for j in eachindex(anticanonical)
      weight = picard[j, vertices]
      if length(parts)>1
        weight[end] -= sum(weight .* X.d)
      end
      iszero(weight) && continue
      divisor = classical_divisor(X, f.tables, weight)
      classical[j] += embed(divisor, left, right)
    end
    coordinates = picard[:, vertices]
    for (beta, A) in f.multiplication
      key = coordinates*beta
      @assert sum(key .* anticanonical) == -sum(X.theta .* beta)
      multiplication[key] = embed(A, left, right)
    end
    for (beta, c) in f.mirror
      mirror[coordinates * beta] = c
    end
  end
  for j in eachindex(anticanonical)
    multiplication[zero] += anticanonical[j]*classical[j]
  end
  return QuantumConnection(d, edges, twist, generators, basis, degrees, metric, picard,
    anticanonical, classical, multiplication, mirror)
end

"""
    quantum_connection(M::QuiverModuliSpace; integration=:auto, check=true)
    quantum_connection(Q::Quiver, d, theta=canonical_stability(Q,d); ...)

Compute the small anticanonical connection with all Picard degrees. Require
a sincere primitive vector, acyclic quiver, positive dimension, no strictly
semistable objects and unstable locus of codimension at least two at canonical
stability. Rational slope weights in the same chamber are allowed.

Use `integration=:localization` or `:relations` to select the classical
intersection method. `check=false` skips the chamber test for prevalidated
catalogue inputs. It never relaxes the exact arithmetic checks.
"""
function quantum_connection(Q::QT.Quiver, d::AbstractVector{<:Integer},
  theta=QT.canonical_stability(Q, Int.(d)); integration=:auto, check=true)
  integration in (:auto, :localization, :relations) ||
    throw(ArgumentError("choose :auto, :localization or :relations"))
  length(d) == size(Q.adjacency, 1) || throw(ArgumentError("invalid dimension vector"))
  !isempty(d) && all(>(0), d) || throw(ArgumentError("expected a sincere dimension vector"))
  gcd(d)==1 || throw(ArgumentError("the dimension vector must be primitive"))
  all(>=(0), Q.adjacency) && QT.is_acyclic(Q) ||
    throw(ArgumentError("expected an acyclic quiver"))
  vector = Vector{Int}(d)
  QT.euler_form(Q, vector, vector) < 1 ||
    throw(ArgumentError("expected positive dimension"))
  canonical = Vector{Int}(QT.canonical_stability(Q, vector))
  check && check_chamber(Q, vector, canonical, king_weight(vector, theta))
  edges = [
    (i, j, Q.adjacency[i, j]) for i in eachindex(vector) for j in eachindex(vector)
    if Q.adjacency[i, j]>0
  ]
  return assemble(vector, edges, canonical, factor_vertices(vector, edges), integration)
end

function quantum_connection(M::QT.QuiverModuliSpace; options...)
  M.denom === sum || throw(ArgumentError("standard slope denominator required"))
  return quantum_connection(M.Q, M.d, M.theta; options...)
end
