# Accept the in-memory representation and its JSON round trip. Restrict exact
# values to integers and fractions, rejecting lossy floating-point parses.
read_scalar(x::Integer) = QQ(x)
function read_scalar(x::AbstractString)
  a, b = split(x, '/')
  return QQ(parse(BigInt, a), parse(BigInt, b))
end

function read_matrix(entries, n)
  A = Nemo.zero_matrix(QQ, n, n)
  for (i, j, x) in entries
    0 <= i < n && 0 <= j < n || throw(ArgumentError("index outside matrix"))
    iszero(A[i + 1, j + 1]) || throw(ArgumentError("duplicate matrix entry"))
    A[i + 1, j + 1] = read_scalar(x)
  end
  return A
end

field(row::NamedTuple, name) = row[name]
field(row::AbstractDict, name) = row[String(name)]

function read_generator(name)
  parsed = match(r"^c([0-9]+)\(U([0-9]+)\)$", name)
  isnothing(parsed) && throw(ArgumentError("invalid Chern class $name"))
  k, i = parse.(Int, parsed.captures)
  return (i, k)
end

"""
    quantum_connection(record::AbstractDict)

Recover the connection from a compact or full `quantum_data` record,
including a parsed JSON catalogue record. Use a parser that preserves
large integers. Check degree and classical divisor consistency. Derived
fields such as the period, divisor matrices and spectrum are ignored.
"""
function quantum_connection(record::AbstractDict)
  d = Vector{Int}(record["dimension_vector"])
  edges = [(i+1, j+1, m) for (i, j, m) in record["arrows"]]
  degrees = Vector{Int}(record["codimensions"])
  n = length(degrees)
  weights = Vector{Int}(record["anticanonical"])
  r = length(weights)
  picard = stack(Vector{Int}.(record["picard_basis"]); dims=1)
  size(picard) == (r, length(d)) && iszero(picard*d) ||
    throw(ArgumentError("invalid Picard coordinates"))
  pairing = read_matrix(record["pairing"], n)
  classical = [read_matrix(A, n) for A in record["classical_picard_multiplication"]]
  length(classical) == r || throw(ArgumentError("missing classical divisor"))
  multiplication = Operator()
  for row in record["matrix"]
    beta = Vector{Int}(field(row, :beta))
    length(beta) == r && (iszero(beta) || sum(beta .* weights) > 0) ||
      throw(ArgumentError("invalid curve degree"))
    haskey(multiplication, beta) && throw(ArgumentError("duplicate curve degree"))
    multiplication[beta] = read_matrix(field(row, :terms), n)
  end
  sum(a*A for (a, A) in zip(weights, classical)) ==
  get(multiplication, zeros(Int, r), nothing) ||
    throw(ArgumentError("classical anticanonical product disagrees with divisors"))
  mirror = Dict{Degree,Scalar}(
    field(row, :beta) => read_scalar(field(row, :coefficient))
    for row in record["mirror"]
  )
  generators = read_generator.(record["chern_generators"])
  basis = [Vector{Int}(m) .+ 1 for m in record["monomial_basis"]]
  length(basis) == n || throw(ArgumentError("wrong number of basis monomials"))
  return QuantumConnection(d, edges, record["twist"], generators, basis, degrees,
    pairing, picard, weights, classical, multiplication, mirror)
end

divisor_matrices(record::AbstractDict) = divisor_matrices(quantum_connection(record))
