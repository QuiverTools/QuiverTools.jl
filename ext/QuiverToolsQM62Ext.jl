module QuiverToolsQM62Ext

using QuiverTools
using QuiverModuli62: Presentation, decode62, encode62

function QuiverTools.quantum_connection(p::Presentation; options...)
  isnothing(p.d) && throw(ArgumentError("a dimension vector is required"))
  return quantum_connection(Quiver(Int.(p.A)), Int.(p.d), p.theta; options...)
end

QuiverTools.quantum_connection(label::AbstractString; options...) =
  quantum_connection(decode62(label); options...)

function QuiverTools.quantum_data(p::Presentation; order=100, scalar=false,
  compact=false, integration=:auto)
  connection = quantum_connection(p; integration)
  label = encode62(p)
  result = quantum_data(connection; id=label, order, scalar, compact)
  result["qm62"] = label
  result["long"] = encode62(p; form=:long)
  result["stability"] = QuiverTools.QuantumConnections.exact_value.(p.theta)
  theta = canonical_stability(Quiver(Int.(p.A)), Int.(p.d))
  result["canonical_stability"] = collect(theta)
  result["index"] = gcd(collect(theta))
  return result
end

QuiverTools.quantum_data(label::AbstractString; options...) =
  quantum_data(decode62(label); options...)

end
