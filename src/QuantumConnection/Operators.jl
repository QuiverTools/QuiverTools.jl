"""
    divisor_matrices(connection)

Return the small divisor matrices in Picard order. Each dictionary is
indexed by its full vector of Novikov exponents. The divisor equation
determines the positive terms from the anticanonical residue.
"""
function divisor_matrices(connection::QuantumConnection)
  weights = connection.anticanonical
  zero = zeros(Int, length(weights))
  operators = [Operator(zero=>A) for A in connection.classical_divisors]
  for (beta, A) in connection.multiplication
    iszero(beta) && continue
    degree = sum(weights .* beta)
    degree > 0 || error("nonpositive anticanonical degree")
    for (i, b) in enumerate(beta)
      iszero(b) || (operators[i][beta] = QQ(b, degree)*A)
    end
  end
  return operators
end

"""
    verify_flatness(connection)

Check the commutators as Laurent polynomials before specializing any
Novikov parameter. The divisor equation gives the derivative identities.
"""
function verify_flatness(connection::QuantumConnection)
  # All positive-degree divisor coefficients are scalar multiples of one
  # matrix per degree. Compute a commutator only once, then distribute it
  # using the two-by-two minors of the coefficient vectors.
  weights = connection.anticanonical
  directions = length(weights)
  directions == 1 && return true
  zero = zeros(Int, directions)
  terms = Tuple{Degree,RationalMatrix,Vector{Scalar}}[]
  for (i, A) in enumerate(connection.classical_divisors)
    push!(terms, (zero, A, [QQ(Int(i==j)) for j in eachindex(weights)]))
  end
  for (beta, A) in connection.multiplication
    iszero(beta) && continue
    g = sum(weights .* beta)
    push!(terms, (beta, A, [QQ(b, g) for b in beta]))
  end
  coefficients = Dict{Tuple{Int,Int,Degree},RationalMatrix}()
  for i in eachindex(terms), j in 1:(i - 1)
    a, A, x = terms[i]
    b, B, y = terms[j]
    bracket = A*B-B*A
    iszero(bracket) && continue
    key = a+b
    for u in 1:directions, v in 1:(u - 1)
      scalar = x[u]*y[v]-x[v]*y[u]
      iszero(scalar) && continue
      index = (u, v, key)
      value = scalar*bracket
      if haskey(coefficients, index)
        value += coefficients[index]
      end
      if iszero(value)
        delete!(coefficients, index)
      else
        coefficients[index] = value
      end
    end
  end
  isempty(coefficients) || error("nonzero commutator at $(first(keys(coefficients)))")
  return true
end

"""
    quantum_period(connection, order=100)

Compute the regularized anticanonical period through the requested degree,
including its constant term. Recursion uses a sparse specialization at all
ones and two reusable buffers. The point row is the last basis vector.
"""
function quantum_period(connection::QuantumConnection, order::Integer=100)
  order >= 0 || throw(ArgumentError("negative period order"))
  degrees = connection.codimensions
  dimension = last(degrees)
  A = sum(values(connection.multiplication))
  columns = [
    [(i, A[i, j]) for i in eachindex(degrees) if !iszero(A[i, j])]
    for j in eachindex(degrees)
  ]
  current = [QQ(0) for _ in degrees]
  next = [QQ(0) for _ in degrees]
  current[end] = QQ(1)
  result = Scalar[QQ(1)]
  sizehint!(result, order+1)
  for m in 1:order
    for i in eachindex(next)
      Nemo.zero!(next[i])
    end
    for j in eachindex(current)
      iszero(current[j]) && continue
      for (i, c) in columns[j]
        Nemo.addmul!(next[i], current[j], c)
      end
    end
    scales = [QQ(m, m+dimension-p) for p in 0:dimension]
    for i in eachindex(next)
      iszero(next[i]) || Nemo.mul!(next[i], next[i], scales[degrees[i] + 1])
    end
    push!(result, deepcopy(last(next)))
    current, next = next, current
  end
  return result
end

# Successive point rows of D = t ∂ₜ satisfy a polynomial dependence.
# Eliminate over QQ[t] and remove the content. No period fitting is needed.
"""
    quantum_differential_operator(connection; order=100)

Return a scalar differential operator on the unregularized period as
`k => coefficients` for the terms `t^k Pₖ(D)`, in ascending powers of
`D = t ∂ₜ`. Verify the polynomial identity and its action on the first
`order+1` coefficients. Minimality on this particular solution is not assumed.
"""
function quantum_differential_operator(connection::QuantumConnection; order=100)
  polynomial_ring, variable = coordinates()
  A = sum(values(connection.multiplication))
  degrees = connection.codimensions
  n = length(degrees)
  rows = Nemo.zero_matrix(polynomial_ring, n, n+1)
  rows[n, 1] = 1
  for j in 1:n
    for i in 1:n
      value = rows[i, j]
      iszero(value) && continue
      rows[i, j + 1] += variable*Nemo.derivative(value)+(degrees[i]-last(degrees))*value
      for k in 1:n
        iszero(A[i, k]) && continue
        rows[k, j + 1] += variable*A[i, k]*value
      end
    end
    system = rows[:, 1:(j + 1)]
    dimension, kernel = Nemo.nullspace(system)
    iszero(dimension) && continue
    iszero(system*kernel) || error("invalid differential dependence")
    column = [kernel[i, 1] for i in 1:(j + 1)]
    common = reduce(gcd, column)
    coefficients = [Nemo.divexact(p, common) for p in column]
    normalization = Nemo.leading_coefficient(last(coefficients))
    coefficients = [Nemo.divexact(p, normalization) for p in coefficients]
    result = Dict{Int,Vector{Scalar}}()
    for k in 0:maximum(Nemo.degree, coefficients)
      row = [Nemo.coeff(p, k) for p in coefficients]
      stop = findlast(!iszero, row)
      isnothing(stop) || (result[k] = row[1:stop])
    end
    period = quantum_period(connection, order)
    for m in 0:order
      value = QQ(0)
      for (k, terms) in result
        k <= m || continue
        falling = prod(big(m - k + 1):big(m); init=big(1))
        value += falling * period[m - k + 1] * evalpoly(QQ(m-k), terms)
      end
      iszero(value) || error("operator fails at degree $m")
    end
    return result
  end
  error("missing differential dependence")
end
