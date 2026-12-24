# Preserve the order of the input vertices. For a primitive d, a unimodular
# change of basis sends d to e₁. Its first row trivializes the scalar action,
# and the remaining rows are an integral basis of the Picard characters.
function character_basis(d)
  n = length(d)
  basis = [BigInt(i == j) for i in 1:n, j in 1:n]
  a = BigInt(first(d))
  for i in 2:n
    b = BigInt(d[i])
    # Use the Euclidean algorithm with the same tie convention as the
    # catalogue. In particular, the last dimension-one vertex is preferred.
    u, v, s, t = big(1), big(0), big(0), big(1)
    x, y = a, b
    while !iszero(y)
      q, r = divrem(x, y)
      x, y = y, r
      u, s = s, u - q * s
      v, t = t, v - q * t
    end
    first_row = basis[1, :]
    basis[1, :] = u .* first_row + v .* basis[i, :]
    basis[i, :] = (-b ÷ x) .* first_row + (a ÷ x) .* basis[i, :]
    a = x
  end
  isone(a) || throw(ArgumentError("the dimension vector must be primitive"))
  return Int.(basis)
end

# Explicit slope weights need not be integral or perpendicular to d.
function king_weight(d, weight)
  length(d) == length(weight) || throw(ArgumentError("wrong number of weights"))
  w = Vector{Rational{BigInt}}(weight)
  w .-= sum(w .* d) / sum(d)
  return BigInt.(w .* lcm(denominator.(w)))
end

function check_chamber(Q, d, theta, requested)
  function semistable(x, weight)
    return !any(QT.all_subdimension_vectors(x; nonzero=true, strict=true)) do u
      sum(u .* weight) > 0 && QT.is_general_subdimension_vector(Q, u, x)
    end
  end

  for x in QT.all_subdimension_vectors(d; nonzero=true, strict=true)
    y = d - x
    a = sum(theta .* x)
    # Schofield's ext bound is decisive unless the Euler bound is weak.
    if a > 0 && QT.euler_form(Q, x, y) >= -1 && QT.general_ext(Q, x, y) < 2
      QT.is_general_subdimension_vector(Q, x, d) &&
        throw(ArgumentError("empty canonical semistable locus at $x"))
      throw(ArgumentError("unstable divisor for $x"))
    end

    # A numerical wall is genuine only if both complementary dimensions
    # have a semistable representation there. Include the two endpoints.
    x > y && continue
    b = sum(requested .* x)
    !iszero(a) && sign(a) == sign(b) && continue
    wall = iszero(a) ? theta : abs(b) .* theta + abs(a) .* requested
    if semistable(x, wall) && semistable(y, wall)
      iszero(a) && throw(ArgumentError("canonical strictly semistable split $x + $y"))
      throw(ArgumentError("stability reaches a wall for $x + $y"))
    end
  end
end

function monomials(weights, degree, start=1)
  result = Monomial[]
  iszero(degree) && push!(result, Int[])
  for i in start:length(weights)
    weights[i] > degree && break
    for tail in monomials(weights, degree - weights[i], i)
      push!(result, [i; tail])
    end
  end
  return result
end

struct Geometry
  d::Vector{Int}
  edges::Vector{NTuple{3,Int}}
  dimension::Int
  blocks::Vector{UnitRange{Int}}
  roots::Vector{Tuple{Int,Int}}
  arrows::Vector{NTuple{3,Int}}
  theta::Vector{Int}
  twist::Vector{Int}
  drop::Int
  generators::Vector{Tuple{Int,Int}}
  monomials::Vector{Vector{Monomial}}
  cuts::Vector{Tuple{Vector{Int},Int}}
  perturbation::Vector{Int}
  scale::Int
  bound::Int
end

# A tiny deterministic generator local to this computation. All interpolation
# ranks, nonvanishing denominators and extra directions are checked exactly.
function draw!(state, n)
  state[] = state[] * 0x5851f42d4c957f2d + 0x14057b7ef767814f
  return 1 + Int((state[] >> 32) % n)
end

function perturbation(d, twist, cuts)
  walls = [x for (x, g) in cuts if iszero(g)]
  isempty(walls) && return zeros(Int, length(d))
  if 1 in d
    w = fill(-1, length(d))
    w[findfirst(isone, d)] += sum(d)
    return w
  end
  state = Ref(UInt64(311))
  best = nothing
  cost = typemax(Int)
  for attempt in 1:500
    z = if attempt == 500
      [big(2 * sum(d)^2 + 1)^i for i in 0:(length(d) - 1)]
    else
      [BigInt(draw!(state, 7) - 4) for _ in d]
    end
    w = z - sum(z .* d) .* twist
    any(x -> iszero(sum(x .* w)), walls) && continue
    w = div.(w, gcd(w))
    size = maximum(cld(abs(sum(w .* x)), g) for (x, g) in cuts if g > 0)
    if size < cost
      cost = size
      best = Int.(w)
    end
  end
  isnothing(best) && throw(ArgumentError("no representable generic perturbation"))
  return best
end

function Geometry(d, edges)
  dimension = 1 - sum(abs2, d) + sum(m*d[i]*d[j] for (i, j, m) in edges)
  dimension > 0 || throw(ArgumentError("expected positive dimension"))
  offsets = cumsum([0; d])
  blocks = [(offsets[i] + 1):offsets[i + 1] for i in eachindex(d)]
  roots = [(a, b) for block in blocks for a in block for b in block if a<b]
  arrows = [(a, b, m) for (i, j, m) in edges for a in blocks[i] for b in blocks[j]]
  theta = zeros(Int, length(d))
  for (i, j, m) in edges
    theta[i] += m*d[j]
    theta[j] -= m*d[i]
  end
  twist = character_basis(d)[1, :]
  drop = findfirst(!iszero, twist)
  generators = [
    (i, k) for k in 1:maximum(d) for i in eachindex(d)
    if k <= d[i] && !(k == 1 && i == drop)
  ]
  powers = last.(generators)
  classes = [monomials(powers, t) for t in 0:dimension]
  cuts = [
    (Vector{Int}(x), sum(theta .* x)) for x in
    QT.all_subdimension_vectors(d; nonzero=true, strict=true)
  ]
  w = perturbation(d, twist, cuts)
  bound = max(0, maximum(cld(sum(w .* x), g) for (x, g) in cuts if g>0))
  scale = max(1, maximum(1+fld(-sum(w .* x), g) for (x, g) in cuts if g>0))
  return Geometry(d, edges, dimension, blocks, roots, arrows, theta, twist, drop,
    generators,
    classes, cuts, w, scale, bound)
end

function normalize(X, x)
  shift = sum(s * sum(@view x[block]) for (s, block) in zip(X.twist, X.blocks))
  return x .- shift
end

# Elementary symmetric functions in one pass per block. The same recurrence
# works for integers at an interpolation point and polynomial insertions.
function chern_values(X, x)
  y = normalize(X, x)
  values = Vector{eltype(y)}[]
  for block in X.blocks
    coefficients = [zero(first(y)) for _ in 0:length(block)]
    coefficients[1] = one(first(y))
    for (count, i) in enumerate(block), k in count:-1:1
      coefficients[k + 1] += y[i] * coefficients[k]
    end
    push!(values, coefficients)
  end
  return [values[i][k + 1] for (i, k) in X.generators]
end

evaluate(values, monomial) = prod((values[i] for i in monomial); init=one(first(values)))
