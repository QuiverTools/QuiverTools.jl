# As in GromovWittenFlags, the pivot columns of a FLINT row reduction
# give the first independent classes, in the original deterministic order.
function pivots(A)
  B = deepcopy(A)
  rank = Nemo.rref!(B)
  columns = Int[]
  j = 1
  for i in 1:rank
    while iszero(B[i, j])
      j += 1
    end
    push!(columns, j)
    j += 1
  end
  return columns
end

rational_matrix(f, m, n) = Nemo.matrix(QQ, [QQ(f(i, j)) for i in 1:m, j in 1:n])
function pairing(top, rows, columns)
  return rational_matrix(length(rows), length(columns)) do i, j
    top[sort([rows[i]; columns[j]])]
  end
end

# Deterministic directions with distinct roots. Interpolation is done in
# each codimension separately. The check point is never used for fitting.
struct Directions
  points::Vector{Vector{Int}}
  indices::Vector{Vector{Int}}
  inverses::Vector{RationalMatrix}
  check::Vector{Int}
end

function directions(X, limit)
  state = Ref(UInt64(471))
  r = sum(X.d)
  function draw()
    local values = collect((-11 * r):(11 * r))
    for j in 1:r
      k = j - 1 + draw!(state, length(values)-j+1)
      values[j], values[k] = values[k], values[j]
    end
    return values[1:r]
  end

  points = Vector{Int}[]
  values = Vector{BigInt}[]
  indices = Vector{Int}[]
  inverses = RationalMatrix[]
  for classes in X.monomials[1:(limit + 1)]
    n = length(classes)
    target = max(length(points), n)
    while true
      while length(points) < target
        push!(points, draw())
        push!(values, chern_values(X, BigInt.(last(points))))
      end
      A = rational_matrix(n, target) do i, j
        evaluate(values[j], classes[i])
      end
      columns = pivots(A)
      if length(columns) == n
        push!(indices, columns)
        push!(inverses, inv(transpose(A[:, columns])))
        break
      end
      target <= 2*n+32 ||
        error("insufficient interpolation rank in degree $(length(indices))")
      target += 2
    end
  end
  return Directions(points, indices, inverses, draw())
end

# Compute all top intersections together at each stable spanning tree.
# Each character is a different power of two, so no non-tree tangent
# weight vanishes. A binary carry tree balances large rational additions.
function localized_top(X)
  edges = [(i, j) for (i, j, m) in X.arrows for _ in 1:m]
  r = sum(X.d)
  theta = repeat_weights(X, X.scale .* X.theta + X.perturbation)
  order = prod(factorial(big(d)) for d in X.d)
  weights = [big(1) << (j-1) for j in eachindex(edges)]
  adjacency = [NTuple{3,Int}[] for _ in 1:r]
  levels = Vector{Scalar}[]
  count = 0
  for tree in combinations(eachindex(edges), r-1)
    foreach(empty!, adjacency)
    for j in tree
      a, b = edges[j]
      push!(adjacency[a], (b, j, 1))
      push!(adjacency[b], (a, j, -1))
    end
    seen = falses(r)
    seen[1] = true
    x = zeros(BigInt, r)
    vertices = [1]
    parents = NTuple{3,Int}[]
    for a in vertices
      for (b, j, sign) in adjacency[a]
        seen[b] && continue
        seen[b] = true
        push!(vertices, b)
        push!(parents, (a, b, sign))
        x[b] = x[a] - sign*weights[j]
      end
    end
    length(vertices) == r || continue
    flow = copy(theta)
    stable = true
    for (a, b, sign) in Iterators.reverse(parents)
      if sign*flow[b] >= 0
        stable = false
        break
      end
      flow[a] += flow[b]
    end
    stable || continue
    tangent = prod(
      (weights[j]+x[b]-x[a] for (j, (a, b)) in enumerate(edges)
                                if !(j in tree)); init=big(1))
    discriminant = prod((-(x[a]-x[b])^2 for (a, b) in X.roots); init=big(1))
    scale = QQ(discriminant, order*tangent)
    values = chern_values(X, x)
    terms = [scale * evaluate(values, m) for m in last(X.monomials)]
    level = 1
    while isodd(count >> (level-1))
      terms .+= levels[level]
      level += 1
    end
    level > length(levels) ? push!(levels, terms) : (levels[level] = terms)
    count += 1
  end
  total = [QQ(0) for _ in last(X.monomials)]
  for i in eachindex(levels)
    isodd(count >> (i-1)) && (total .+= levels[i])
  end
  all(isone ∘ denominator, total) && any(!iszero, total) ||
    error("invalid top intersections")
  return Dict(zip(last(X.monomials), total))
end

repeat_weights(X, w) = [w[i] for i in eachindex(w) for _ in X.blocks[i]]

# For large expanded graphs the number of trees is prohibitive. Instead,
# evaluate the pushforwards of the forbidden incidence loci. The columns
# are homogeneous relations at the sampled roots, not floating-point fits.
struct Incidence
  parts::Vector{Tuple{Int,Int}}
  products::Vector{Tuple{Monomial,Monomial}}
  subsets::Vector{Vector{Vector{Int}}}
end

function incidence_relations(X)
  result = Incidence[]
  for (x, g) in X.cuts
    g > 0 || continue
    c = sum(m*x[i]*(X.d[j]-x[j]) for (i, j, m) in X.edges) - sum(x .* (X.d - x))
    0 < c <= X.dimension || continue
    remaining = X.dimension-c
    parts = [(i, k) for k in 1:remaining for i in eachindex(x) if k <= x[i] < X.d[i]]
    products = [
      (m, u) for j in 0:remaining for m in monomials(last.(parts), j)
      for u in X.monomials[remaining - j + 1]
    ]
    choices = [collect(combinations(X.blocks[i], x[i])) for i in eachindex(x)]
    subsets = [collect(group) for group in Iterators.product(choices...)]
    push!(result, Incidence(parts, products, vec(subsets)))
  end
  return result
end

function evaluate_relations(X, relations, point)
  z = BigInt.(point)
  values = chern_values(X, z)
  y = normalize(X, z)
  result = Scalar[]
  for relation in relations
    sums = Dict(m=>QQ(0) for (m, _) in relation.products)
    for subsets in relation.subsets
      selected = falses(length(z))
      for subset in subsets
        selected[subset] .= true
      end
      numerator = prod(
        ((z[b]-z[a])^m for (a, b, m) in X.arrows
                           if selected[a] && !selected[b]); init=big(1))
      denominator = prod(
        (
          (selected[a] ? z[b]-z[a] : z[a]-z[b]) for (a, b) in X.roots
          if selected[a] != selected[b]
        ); init=big(1))
      weight = QQ(numerator, denominator)
      powers = [sum(y[j]^k for j in subsets[i]) for (i, k) in relation.parts]
      for m in keys(sums)
        sums[m] += weight * prod((powers[j] for j in m); init=big(1))
      end
    end
    for (m, u) in relation.products
      push!(result, sums[m]*evaluate(values, u))
    end
  end
  # The integral of the top Chern class is the sum of the Betti numbers.
  euler = zeros(BigInt, X.dimension+1)
  euler[1] = 1
  for (a, b, m) in X.arrows, _ in 1:m, k in X.dimension:-1:1
    euler[k + 1] += euler[k]*(z[b]-z[a])
  end
  for (a, b) in X.roots, k in 2:X.dimension
    euler[k + 1] += euler[k - 1]*(z[a]-z[b])^2
  end
  push!(result, QQ(last(euler)))
  return result
end

function relation_top(X, samples)
  relations = incidence_relations(X)
  points = samples.points[last(samples.indices)]
  values = [evaluate_relations(X, relations, x) for x in points]
  n = length(points)
  A = rational_matrix((i, j)->values[j][i], length(first(values)), n)
  dimension, kernel = Nemo.nullspace(A[1:(end - 1), :])
  dimension == 1 || error("top relation corank $dimension")
  functional = transpose(kernel[:, 1:1])
  normalization = (functional * transpose(A[end:end, :]))[1, 1]
  generators = [chern_values(X, BigInt.(x)) for x in points]
  classes = last(X.monomials)
  row = functional * rational_matrix((i, j)->evaluate(generators[i], classes[j]), n, n)
  top = Dict(m=>row[1, j] for (j, m) in enumerate(classes))
  total = sum(
    Nemo.rank(pairing(top, a, b)) for (a, b) in zip(X.monomials, reverse(X.monomials))
  )
  return Dict(m=>Nemo.divexact(value*total, normalization) for (m, value) in top)
end

struct Cohomology
  basis::Vector{Monomial}
  degrees::Vector{Int}
  projections::Vector{RationalMatrix}
  rows::Vector{UnitRange{Int}}
  metric::RationalMatrix
end

function cohomology(X, top)
  # Cache the complementary Gram blocks. One inverse per dual pair also
  # projects every monomial of that degree, including later insertions.
  classes = X.monomials
  grams = [pairing(top, b, a) for (a, b) in zip(classes, reverse(classes))]
  selected = pivots.(grams)
  sizes = length.(selected)
  sizes == reverse(sizes) && first(sizes) == 1 || error("pairing is not perfect")
  offsets = cumsum([0; sizes])
  rows = [(offsets[i] + 1):offsets[i + 1] for i in eachindex(sizes)]
  metric = Nemo.zero_matrix(QQ, last(offsets), last(offsets))
  projections = Vector{RationalMatrix}(undef, length(classes))
  for i in 1:cld(length(classes), 2)
    j = length(classes)+1-i
    block = grams[i][selected[j], selected[i]]
    inverse = inv(block)
    metric[rows[j], rows[i]] = block
    projections[i] = inverse * grams[i][selected[j], :]
    if i != j
      metric[rows[i], rows[j]] = transpose(block)
      projections[j] = transpose(inverse) * grams[j][selected[i], :]
    end
  end
  basis = [classes[i][k] for i in eachindex(classes) for k in selected[i]]
  degrees = [i-1 for i in eachindex(classes) for _ in selected[i]]
  return Cohomology(basis, degrees, projections, rows, metric)
end
