# A torus lift is a potential on the expanded vertices. Translate its
# minimum to zero, sort inside each Weyl block and enumerate nested low
# cuts. Only the surviving orbits need their permutations expanded.
function feasible!(outgoing, forbidden, arrows, potential)
  fill!(outgoing, zero(eltype(outgoing)))
  bit = one(eltype(outgoing))
  for (a, b, _) in arrows
    potential[b] >= potential[a] && (outgoing[a] |= bit << (b-1))
  end
  for subset in forbidden
    remaining = subset
    while !iszero(remaining)
      i = trailing_zeros(remaining)+1
      !iszero(outgoing[i] & ~subset) && break
      remaining &= remaining-1
    end
    iszero(remaining) && return false
  end
  return true
end

function pole_order(X, k)
  poles = count(pair -> k[first(pair)] != k[last(pair)], X.roots)
  zeros = sum((m for (a, b, m) in X.arrows if k[b]<k[a]); init=0)
  return poles-zeros
end

struct Cut{T}
  mask::T
  degree::Int
  weight::Int
  step::Vector{Int}
end

function lift_classes(X, ::Type{T}) where {T}
  r = sum(X.d)
  limit = X.dimension+1
  forbidden = T[]
  cuts = Cut{T}[]
  outgoing = zeros(T, r)
  for (x, g) in X.cuts
    w = sum(X.perturbation .* x)
    X.scale*g + w > 0 || continue
    low = high = zero(T)
    for (block, count) in zip(X.blocks, x)
      for j in 1:count
        low |= one(T) << (first(block)+j-2)
        high |= one(T) << (last(block)-j)
      end
    end
    # The top xᵢ entries give the strongest possible closure test.
    push!(forbidden, high)
    g > limit && continue
    step = [Int(iszero(low & (one(T) << (i-1)))) for i in 1:r]
    push!(cuts, Cut(low, g, w, step))
  end
  filter!(c -> feasible!(outgoing, forbidden, X.arrows, c.step), cuts)
  successors = [
    [j for j in eachindex(cuts) if iszero(c.mask & ~cuts[j].mask)] for c in cuts
  ]
  classes = Dict{Degree,Vector{Vector{Int}}}()
  stack = [(0, zeros(Int, r), 0, 0)]
  while !isempty(stack)
    previous, x, degree, weight = pop!(stack)
    available = previous == 0 ? eachindex(cuts) : successors[previous]
    for j in available
      cut = cuts[j]
      g = degree+cut.degree
      w = weight+cut.weight
      g <= limit && X.scale*g+w <= (X.scale+X.bound)*limit || continue
      y = x+cut.step
      feasible!(outgoing, forbidden, X.arrows, y) || continue
      # Even a lift with vanishing residue may be a prefix of a useful one.
      push!(stack, (j, y, g, w))
      g > 0 && w <= X.bound*g && pole_order(X, y) >= g-limit || continue
      sums = [sum(@view y[block]) for block in X.blocks]
      any(
        sums[a]*X.d[b]-sums[b]*X.d[a] > g*X.d[a]*X.d[b]
        for a in eachindex(sums), b in eachindex(sums)
      ) && continue
      beta = sums - X.d .* sum(sums .* X.twist)
      @assert -sum(X.theta .* beta) == g
      lifts = get!(Vector{Vector{Int}}, classes, beta)
      if isempty(X.roots)
        push!(lifts, y)
      else
        permutations = [
          collect(multiset_permutations(y[block], length(block))) for block in X.blocks
        ]
        for blocks in Iterators.product(permutations...)
          push!(lifts, vcat(blocks...))
        end
      end
    end
  end
  return classes
end

lift_classes(X) = lift_classes(X, sum(X.d)<=8*sizeof(UInt) ? UInt : BigInt)
