# Classical multiplication tables are needed only for divisors and the
# thin specialization. Store just the nonzero entries of each column.
const Columns = Vector{Vector{Tuple{Int,Scalar}}}

function cup_tables(X, H)
  indices = [Dict(m=>j for (j, m) in enumerate(classes)) for classes in X.monomials]
  tables = [[Tuple{Int,Scalar}[] for _ in H.basis] for _ in X.d]
  for (i, (vertex, degree)) in enumerate(X.generators)
    degree == 1 || break
    for (j, m) in enumerate(H.basis)
      t = H.degrees[j]+2
      t > length(indices) && continue
      column = indices[t][sort([m; i])]
      for (k, row) in enumerate(H.rows[t])
        c = H.projections[t][k, column]
        iszero(c) || push!(tables[vertex][j], (row, c))
      end
    end
  end
  return tables
end

function classical_divisor(X, tables, weight)
  n = length(first(tables))
  matrix = Nemo.zero_matrix(QQ, n, n)
  scale = QQ(weight[X.drop], X.twist[X.drop])
  for (i, columns) in enumerate(tables)
    coefficient = weight[i] - scale*X.twist[i]
    iszero(coefficient) && continue
    for (j, column) in enumerate(columns), (row, value) in column
      matrix[row, j] += coefficient*value
    end
  end
  return matrix
end

# Apply one multiplication column, respecting the truncation in row degree.
function accumulate!(v, table::Columns, j, coefficient)
  iszero(coefficient) && return nothing
  for (i, c) in table[j]
    i <= length(v) && (v[i] += c*coefficient)
  end
end

function thin_insertions(X, H, tables, beta, k, limit)
  n = last(H.rows[limit + 1])
  v = [QQ(0) for _ in 1:n]
  v[1] = QQ(1)
  for (i, j, m) in X.edges
    difference = k[j]-k[i]
    for h in (difference + 1):0, _ in 1:m
      result = [h*c for c in v]
      for a in 1:n
        accumulate!(result, tables[j], a, v[a])
        accumulate!(result, tables[i], a, -v[a])
      end
      v = result
    end
    # (h + Uⱼ - Uᵢ) is triangular in the homogeneous basis.
    for h in 1:difference, _ in 1:m, a in 1:n
      iszero(v[a]) && continue
      v[a] = Nemo.divexact(v[a], QQ(h))
      accumulate!(v, tables[i], a, v[a])
      accumulate!(v, tables[j], a, -v[a])
    end
  end
  cache = Dict(Int[]=>v)
  function shifted(m)
    haskey(cache, m) && return cache[m]
    column = shifted(m[2:end])
    i = first(X.generators[first(m)])
    values = [beta[i]*c for c in column]
    for a in 1:n
      accumulate!(values, tables[i], a, column[a])
    end
    cache[m] = values
    return values
  end
  result = Nemo.zero_matrix(QQ, n, length(H.basis))
  for (j, m) in enumerate(H.basis)
    for (row, c) in enumerate(shifted(m))
      iszero(c) || (result[row, j] = c)
    end
  end
  return result
end

# At x ↦ u*x, z=1, split off the Laurent monomial u^(-pole).
# FLINT stores a common denominator for each polynomial. A single series
# division replaces rational division at every coefficient of every arrow.
function lift_series(X, k, x, precision, variable)
  numerator = denominator = one(variable)
  for (a, b) in X.roots
    h = k[a]-k[b]
    iszero(h) && continue
    numerator = Nemo.mullow(numerator, variable+QQ(h, x[a]-x[b]), precision)
    isodd(h) && (numerator = -numerator)
  end
  for (a, b, m) in X.arrows
    h = k[b]-k[a]
    iszero(h) && continue
    difference = x[b]-x[a]
    if h < 0
      numerator *= Nemo.ZZ(difference)^m
      for j in (h + 1):-1
        numerator = Nemo.mullow(numerator, (j+difference*variable)^m, precision)
      end
    else
      for j in 1:h
        denominator = Nemo.mullow(denominator, (j+difference*variable)^m, precision)
      end
    end
  end
  # Reversal turns truncated power series division into Euclidean division.
  n = Nemo.degree(denominator)
  return reverse(div(reverse(numerator, precision+n), reverse(denominator, n+1)), precision)
end

# Share the restriction of each submonomial across all insertions. The
# schedule lives outside the loops over lifts and interpolation points.
struct InsertionPlan
  products::Vector{Tuple{Int,Int}}
  columns::Vector{Int}
end

function InsertionPlan(basis)
  indices = Dict(Int[]=>1)
  products = Tuple{Int,Int}[]
  function add(m)
    haskey(indices, m) && return indices[m]
    tail = add(m[2:end])
    push!(products, (first(m), tail))
    return indices[m] = length(products)+1
  end
  return InsertionPlan(products, add.(basis))
end

function evaluate_direction(X, plan, x, lifts, limit)
  polynomial_ring, variable = coordinates()
  orders = [pole_order(X, k) for k in lifts]
  offset = max(0, maximum(orders))
  sums = [zero(polynomial_ring) for _ in plan.columns]
  terms = Vector{Polynomial}(undef, length(plan.products)+1)
  for (k, pole) in zip(lifts, orders)
    precision = limit+pole+1
    precision > 0 || continue
    terms[1] = lift_series(X, k, x, precision, variable)
    roots = [x[j]*variable+k[j] for j in eachindex(x)]
    values = chern_values(X, roots)
    for (i, (factor, tail)) in enumerate(plan.products)
      terms[i + 1] = Nemo.mullow(terms[tail], values[factor], precision)
    end
    for (i, j) in enumerate(plan.columns)
      sums[i] += Nemo.shift_left(terms[j], offset-pole)
    end
  end
  for value in sums
    iszero(truncate(value, offset)) || error("uncancelled Weyl pole")
  end
  return [Nemo.shift_right(value, offset) for value in sums]
end

# Cache both composed projection maps and the independent check row.
# No inverse or interpolation solve occurs in the loop over curve classes.
struct Interpolation
  samples::Directions
  plan::InsertionPlan
  projections::Vector{RationalMatrix}
  checks::Vector{RationalMatrix}
end

function Interpolation(X::Geometry, H::Cohomology, samples::Directions, limit::Int)
  values = chern_values(X, BigInt.(samples.check))
  projections = RationalMatrix[]
  checks = RationalMatrix[]
  for t in 1:(limit + 1)
    classes = X.monomials[t]
    evaluation = rational_matrix((_, j)->evaluate(values, classes[j]), 1, length(classes))
    push!(projections, H.projections[t]*samples.inverses[t])
    push!(checks, evaluation*samples.inverses[t])
  end
  return Interpolation(samples, InsertionPlan(H.basis), projections, checks)
end

function insertions(X, H, interpolation, lifts, limit)
  samples = interpolation.samples
  plan = interpolation.plan
  needed = unique(reduce(vcat, samples.indices[1:(limit + 1)]))
  values = Dict(
    i=>evaluate_direction(X, plan, samples.points[i], lifts, limit) for i in needed
  )
  check = evaluate_direction(X, plan, samples.check, lifts, limit)
  n = length(H.basis)
  result = Nemo.zero_matrix(QQ, last(H.rows[limit + 1]), n)
  for t in 1:(limit + 1)
    indices = samples.indices[t]
    A = rational_matrix(length(indices), n) do i, j
      Nemo.coeff(values[indices[i]][j], t-1)
    end
    predicted = interpolation.checks[t]*A
    all(predicted[1, j] == Nemo.coeff(check[j], t-1) for j in 1:n) ||
      error("interpolation failed in codimension $(t-1)")
    result[H.rows[t], 1:n] = interpolation.projections[t]*A
  end
  return result
end
