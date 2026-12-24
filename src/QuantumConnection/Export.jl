# The wire format uses zero-based generator/row/column indices. Integers
# remain numbers and nonintegral rationals use lossless "numerator/denominator".
function exact_value(x)
  isone(denominator(x)) && return BigInt(numerator(x))
  return string(numerator(x), "/", denominator(x))
end

function sparse_entries(A)
  return [
    (i-1, j-1, exact_value(A[i, j])) for i in 1:size(A, 1)
    for j in 1:size(A, 2) if !iszero(A[i, j])
  ]
end

function encode_operator(operator)
  return [
    (; beta, terms=sparse_entries(operator[beta])) for
    beta in sort!(collect(keys(operator)))
    if !iszero(operator[beta])
  ]
end

function coefficients(f)
  return [exact_value(Nemo.coeff(f, i)) for i in Nemo.degree(f):-1:0]
end

function encode_spectrum(spectrum)
  factors = [
    (; factor=coefficients(f.factor), f.multiplicity, f.jordan_blocks_per_root,
      roots=[(string(BigFloat(real(x))), string(BigFloat(imag(x)))) for x in f.roots])
    for f in spectrum.factors
  ]
  return (; characteristic=coefficients(spectrum.characteristic),
    minimal=coefficients(spectrum.minimal), factors)
end

"""
    quantum_data(connection; order=100, scalar=false, compact=false, id="")

Build a JSON-compatible record containing the multivariable matrix, pairing,
classical divisor products, spectrum and regularized period. Set `compact=true`
to omit redundant divisor records. This does not specialize the matrix or
omit flatness verification. `scalar=true` includes a scalar annihilator.
"""
function quantum_data(connection::QuantumConnection; order::Integer=100, scalar=false,
  compact=false, id="")
  order >= 1 || throw(ArgumentError("positive period order required"))
  verify_flatness(connection)
  period = quantum_period(connection, order)
  iszero(period[2]) || error("nonzero degree-one period coefficient")
  spectrum = quantum_spectrum(connection)
  record = Dict{String,Any}(
    "id"=>id,
    "dimension"=>last(connection.codimensions),
    "dimension_vector"=>connection.d,
    "arrows"=>[(i-1, j-1, m) for (i, j, m) in connection.edges],
    "twist"=>connection.twist,
    "chern_generators"=>["c$k(U$i)" for (i, k) in connection.generators],
    "monomial_basis"=>[m .- 1 for m in connection.monomials],
    "codimensions"=>connection.codimensions,
    "pairing"=>sparse_entries(connection.pairing),
    "picard_basis"=>[collect(row) for row in eachrow(connection.picard_basis)],
    "anticanonical"=>connection.anticanonical,
    "classical_picard_multiplication"=>sparse_entries.(connection.classical_divisors),
    "matrix"=>encode_operator(connection.multiplication),
    "mirror"=>[
      (; beta, coefficient=exact_value(connection.mirror[beta]))
      for beta in sort!(collect(keys(connection.mirror)))
    ],
    "regularized_period"=>exact_value.(period),
    "spectrum"=>encode_spectrum(spectrum))
  if !compact
    record["divisor_matrices"] = encode_operator.(divisor_matrices(connection))
  end
  if scalar
    operator = quantum_differential_operator(connection; order)
    record["operator_on_unregularized_series"] = Dict(
      string(k)=>exact_value.(v) for (k, v) in operator
    )
  end
  return record
end
