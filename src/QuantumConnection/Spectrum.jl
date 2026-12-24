# Multiplication by c₁ raises degree by one modulo the Fano index.
# Rotate to a smallest graded block and compute a single cycle product.
# Check the grading before using the block determinant identity.
function characteristic_polynomial(A, degrees, index)
  polynomial_ring, variable = coordinates()
  n = length(degrees)
  if index == 1 || n <= 16
    return Nemo.charpoly(polynomial_ring, A)
  end
  for j in 1:n, i in 1:n
    if !iszero(A[i, j]) && !iszero(mod(degrees[i]-degrees[j]-1, index))
      return Nemo.charpoly(polynomial_ring, A)
    end
  end
  index > n && return variable^n
  blocks = [findall(p -> mod(p, index)==i, degrees) for i in 0:(index - 1)]
  start = argmin(length.(blocks))
  size = length(blocks[start])
  iszero(size) && return variable^n
  cycle = Nemo.identity_matrix(QQ, size)
  for step in 0:(index - 1)
    columns = blocks[mod1(start+step, index)]
    rows = blocks[mod1(start+step+1, index)]
    cycle = A[rows, columns]*cycle
  end
  polynomial = Nemo.charpoly(polynomial_ring, cycle)
  return variable^(n-index*size)*Nemo.evaluate(polynomial, variable^index)
end

function jordan_blocks(A, f, multiplicity)
  multiplicity == 1 && return [1]
  size = Nemo.nrows(A)
  degree = Nemo.degree(f)
  identity = Nemo.identity_matrix(QQ, size)
  value = identity
  for i in (degree - 1):-1:0
    value = A*value+Nemo.coeff(f, i)*identity
  end
  # The increments of nullity count blocks of size at least k for
  # each root of f. Avoid Jordan decomposition over a splitting field.
  power = value
  counts = Int[]
  previous = 0
  while previous < degree*multiplicity
    nullity = size-Nemo.rank(power)
    nullity > previous && iszero((nullity-previous)%degree) ||
      error("invalid primary nullities")
    push!(counts, (nullity-previous)÷degree)
    previous = nullity
    previous == degree*multiplicity || (power *= value)
  end
  push!(counts, 0)
  return [i for i in (length(counts) - 1):-1:1 for _ in 1:(counts[i] - counts[i + 1])]
end

"""
    quantum_spectrum(connection; precision=160)

Compute characteristic and minimal polynomials over the rationals, rational
factors, multiplicities and Jordan block sizes for each root, at all Novikov
variables equal to one. The roots are complex balls at the requested bit
precision. Only root isolation uses approximate arithmetic.
"""
function quantum_spectrum(connection::QuantumConnection; precision::Int=160)
  precision >= 64 || throw(ArgumentError("use at least 64 bits for root isolation"))
  A = sum(values(connection.multiplication))
  index = gcd(connection.anticanonical)
  characteristic = characteristic_polynomial(A, connection.codimensions, index)
  minimal = one(characteristic)
  ring, _ = Nemo.polynomial_ring(Nemo.AcbField(precision), "t")
  factors = NamedTuple[]
  for (factor, multiplicity) in Nemo.factor(characteristic)
    blocks = jordan_blocks(A, factor, multiplicity)
    @assert sum(blocks)==multiplicity
    minimal *= factor^maximum(blocks)
    roots = Nemo.roots(ring(factor); target=precision-16, isolate_real=true)
    length(roots) == Nemo.degree(factor) || error("incomplete root isolation")
    push!(factors, (; factor, multiplicity, jordan_blocks_per_root=blocks, roots))
  end
  sort!(factors; by=f->(Nemo.degree(f.factor), string(f.factor)))
  @assert prod(f.factor^f.multiplicity for f in factors) == characteristic
  return (; characteristic, minimal, factors)
end
