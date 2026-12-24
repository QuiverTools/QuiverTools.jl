"""
Exact small quantum connections of smooth Fano quiver quotients.

All computation is over the rationals. A curve class remains a vector until
the caller explicitly asks for the anticanonical period or spectrum.
"""
module QuantumConnections

import ..QuiverTools as QT
using Combinatorics: combinations, multiset_permutations

const Nemo = QT.Singular.Nemo
const QQ = Nemo.QQ
const Scalar = Nemo.QQFieldElem
const RationalMatrix = Nemo.QQMatrix
const Polynomial = Nemo.QQPolyRingElem
const Monomial = Vector{Int}
const Degree = Vector{Int}
const Operator = Dict{Degree,RationalMatrix}
# FLINT polynomial elements own native memory. Create them after precompilation.
coordinates() = Nemo.polynomial_ring(QQ, "t")

# The fields use concrete, dimension-independent types. In particular a new
# quiver, rank or number of Novikov parameters requires no new Julia kernels.
"""
    QuantumConnection

Small quantum multiplication in a homogeneous Chern monomial basis.
The columns of each matrix are inputs. Keys of `multiplication` are integral
Picard degree vectors, possibly with negative coordinates. The zero key
is classical multiplication by the anticanonical class. Rows of
`picard_basis` are vertex characters, and `anticanonical` gives the coordinates
of the anticanonical class in this basis. Generator indices are one-based.
"""
struct QuantumConnection
  d::Vector{Int}
  edges::Vector{NTuple{3,Int}}
  twist::Vector{Int}
  generators::Vector{Tuple{Int,Int}}
  monomials::Vector{Monomial}
  codimensions::Vector{Int}
  pairing::RationalMatrix
  picard_basis::Matrix{Int}
  anticanonical::Vector{Int}
  classical_divisors::Vector{RationalMatrix}
  multiplication::Operator
  mirror::Dict{Degree,Scalar}
end

function Base.show(io::IO, connection::QuantumConnection)
  print(io, "Quantum connection of rank ", length(connection.monomials),
    " on a ", last(connection.codimensions), "-fold with ",
    length(connection.anticanonical), " Picard directions")
end

include("Geometry.jl")
include("Pairing.jl")
include("Lifts.jl")
include("Insertions.jl")
include("Factorization.jl")
include("Operators.jl")
include("Spectrum.jl")
include("Export.jl")
include("Import.jl")

end

using .QuantumConnections: QuantumConnection, quantum_connection, quantum_period,
  quantum_spectrum, quantum_differential_operator, divisor_matrices,
  verify_flatness, quantum_data

export QuantumConnection, quantum_connection, quantum_period, quantum_spectrum,
  quantum_differential_operator, divisor_matrices, verify_flatness, quantum_data
