
#This program provides two main function: motivequiver and KacPolyfordimvec calculating the motive of the nullcone and the nilpontent Kac polynomial for a quiver Q and a dimension vector d, respectively.
#The motivenullconequiver uses the recursive formula: [N_0]=1 and [N_d] = -[G_d]*sum_{0<=e<d} L^(-<e,d-e>)/(L)_{d-e}*[N_e]/[G_e]
#The nilpKacPolyfordimvec uses the formula: sum_d A_d^{nil}(L)/(L-1) = sum_{j>=0} mu(j)/j psi_j (sum_{i>=0} (-1)^{i-1} 1/i B^i)
#for B = sum_{d>0} (sum_{tuples of partitions v of d} L^{sigma(v)}*prod_s [N_{v_s}]/[GL_{v_s}]) z^d
#Since in the end only the contributions to z^d count, we can stop the sum running over i at sum(d), since B has no constant term and every term of B^i has therefore total degree>=i. Powers with i > sum(d) cannot contribute to z^d.
#Moreover, we can stop the sum running over j at max(d), since psi_j only contributes to z^d if j divides every d_c, so j<= gcd(d) <=max(d).
#Additioanlly, a term whose exponent already exceeds e in some coordinate can never become exactly e again
#such terms are therefore dropped right away instead of being carried through many power of B^i, which keeps the polynomial small.


"""
    __lefschetz()

Return the function field `Q(L)` and its generator `L`.

For internal use only.
"""
function __lefschetz()
    return Singular.FunctionField(Singular.QQ, ["L"])
end     

"""
    __Lpow(k)

Return 'L^k', also for negative 'k'.

For internal use only.
"""
function __Lpow(k::Int) 
    K, (L,) = __lefschetz()
    return k >= 0 ? L^k : one(K) // L^(-k)
end    

@memoize Dict __cached_nullcone_motive(Q::Quiver, d::AbstractVector{Int}) = nullcone_motive(Q, d)

"""
    __LefschetzPochhammernat(n)

Return the `L`-Pochhammer symbol ``(L; L)_n = \\prod_{i=1}^{n} (1 - L^i)``, as an element of
the function field `Q(L)`. For `n = 0` this is `1`. Results are cached.

For internal use only.
"""
@memoize Dict function __LefschetzPochhammernat(n::Int)
        K, (L,) = __lefschetz()
        prod(1 - L^i for i in 1:n; init=one(parent(L)))
end

"""
    __motive_gl_nat(n)

Return the motive of the general linear group ``\\mathrm{GL}_n``,
``[\\mathrm{GL}_n] = (-1)^n L^{n(n-1)/2} (L; L)_n = \\prod_{i=0}^{n-1} (L^n - L^i)``,
as an element of the function field `Q(L)`. Results are cached.

For internal use only.
"""
@memoize Dict function __motive_gl_nat(n::Int)
    K, (L,) = __lefschetz() 
    (-1)^n * L^(div(n * (n - 1), 2)) * __LefschetzPochhammernat(n)
end

"""
    __motive_gl_dimvec(d)

Return the motive of ``\\mathrm{GL}_d = \\prod_i \\mathrm{GL}_{d_i}`` for a dimension
vector `d`, i.e., the product of the motives of the ``\\mathrm{GL}_{d_i}``. For `d = 0`
this is `1`. Results are cached.

For internal use only.
"""
@memoize Dict function __motive_gl_dimvec(d::AbstractVector{Int})
    K, (L,) = __lefschetz()
    if all(==(0), d)
        return one(parent(L))
    else
        return prod(__motive_gl_nat(d[i]) for i in 1:length(d))
    end
end

"""
    __LefschetzPochhammerdimvec(d)

Return the vertexwise `L`-Pochhammer symbol ``\\prod_i (L; L)_{d_i}`` for a dimension
vector `d`.

For internal use only.
"""
function __LefschetzPochhammerdimvec(d::AbstractVector{Int})
    K, (L,) = __lefschetz() 
    n = length(d)
    x = prod(__LefschetzPochhammernat(d[i]) for i in 1:n; init=one(parent(L)))
end

"""
    __propersubvectorwith0(d)

Return all dimension vectors `e` with ``0 \\leq e \\leq d`` entrywise and `e ≠ d`,
including the zero vector.

For internal use only.
"""
function __propersubvectorwith0(d::AbstractVector{Int})
    all(>=(0), d) || throw(ArgumentError("dimension vector must be nonnegative"))
    subs = vec([collect(t) for t in Iterators.product((0:di for di in d)...)])
    filter!(e -> e != d, subs)
    return subs
end

"""
    __propersubvectorwithditself(d)

Return all nonzero dimension vectors `e` with ``e \\leq d`` entrywise, including `d`
itself.

For internal use only.
"""
function __propersubvectorwithditself(d::AbstractVector{Int})
    all(>=(0), d) || throw(ArgumentError("dimension vector must be nonnegative"))
    subs = filter(x -> any(!iszero, x),__propersubvectorwith0(d))
    push!(subs, d)
    return subs
end

"""
    __sigma(Q, v)

Return the exponent of `L` in the formula for the nilpotent Kac polynomial. For a tuple `v = (v_1, …, v_r)` of dimension vectors of `Q`it is given by:
```math
\\sigma(v) = -\\sum_i (i - 1) \\langle v_i, v_i \\rangle - \\sum_{i < j} i \\, (v_i, v_j),
```
where ``\\langle -, - \\rangle`` is the Euler form of `Q` and
``(v_i, v_j) = \\langle v_i, v_j \\rangle + \\langle v_j, v_i \\rangle`` its symmetrization.

For internal use only.
"""
function __sigma(Q::Quiver, v::AbstractVector{<:AbstractVector{Int}})
    all(x -> length(x) == n_vertices(Q), v) || throw(ArgumentError("each dimension vector must be corresponding to the quiver Q"))
    return -sum( (i - 1) * euler_form(Q, v[i], v[i]) for i in 1:length(v); init=0)- sum(i * (euler_form(Q, v[i], v[j]) + euler_form(Q, v[j], v[i])) for i in 1:length(v) for j in (i+1):length(v);init=0)
end

"""
    __ztothepowerofdimvector(zs, d)

Return the monomial ``z^d = z_1^{d_1} \\cdots z_n^{d_n}``, where `zs` is the list of
variables ``z_1, …, z_n`` of the polynomial ring ``\\mathbb{Q}(L)[z_1, …, z_n]``.

For internal use only.
"""
function __ztothepowerofdimvector(zs,d::AbstractVector{Int})
    return prod(zs[i]^d[i] for i in 1:length(d);init = one(parent(zs[1])))
end

"""
    __weighted_partitions(d)

Return all tuples ``v = (v_1, …, v_r)`` of dimension vectors with
```math
\\sum_{i=1}^{r} i \\, v_i = d,
```
i.e., a partition of ``d_c`` for every vertex ``c``, where the ``c``-th entry of ``v_i``
is the number of parts of size ``i`` in the partition of ``d_c``. Trailing zero vectors
are removed, so ``v_r \\neq 0``. For `d = 0` the only such tuple is the empty one.

For internal use only.
"""
function __weighted_partitions(d::AbstractVector{Int})
    k = length(d)
    N = isempty(d) ? 0 : Int(maximum(d))
    function multiplicities(D::Int) #returns all partitions for an integer
        out = Vector{Vector{Int}}()
        m = zeros(Int, N) #m[i]=multiplicity of part size i (work buffer)
        function rec(i, remaining) #recursive helper
            if i == 0
                remaining == 0 && push!(out, copy(m)) #valid partition found
                return
            end
            for c in 0:div(remaining, i) #use part size i exactly c times
                m[i] = c
                rec(i - 1, remaining - i * c)
            end
            m[i] = 0 #reset before backtracking
        end
        rec(N, D)
        return out
    end

    per_comp = [multiplicities(Int(d[c])) for c in 1:k] #calls multiplicities once per vertex and collects the result in a list
    result = Vector{Vector{Vector{Int}}}()
    for combo in Iterators.product(per_comp...)
        v = [[combo[c][i] for c in 1:k] for i in 1:N] #regroups data, v[i] collects over all vertices the number of parts size i, v[i]=[combo[1][i], combo[2][i], ...]
        last = findlast(vi -> any(!iszero, vi), v) #cuts off zero vectors at the end
        push!(result, last === nothing ? Vector{Int}[] : v[1:last])
    end
    return result
end


"""
    __psi(j, f)

Apply the Adams operation: replace `L` by `L^j` and every `z_i` by `z_i^j` in `f`.

For internal use only.
"""
function __psi(j::Int, f)
    R = parent(f)
    F = base_ring(R)
    Lj = Singular.transcendence_basis(F)[1]^j #gives the first variable of F to the power of j = L^j
    adams(c) = Singular.evaluate(Singular.n_transExt_to_spoly(numerator(c)), [Lj]) // Singular.evaluate(Singular.n_transExt_to_spoly(denominator(c)), [Lj])
    ctx = MPolyBuildCtx(R)
    for (c, e) in zip(Singular.coefficients(f), Singular.exponent_vectors(f))
        Singular.push_term!(ctx, adams(c), j .* e)
    end
    return Singular.finish(ctx)
end


"""
    __trunc_pow(f, n, e)

Compute the `n`-th power of the polynomial `f`, discarding all terms of total degree
higher than `sum(e)`.

For internal use only.
"""
function __trunc_pow(f, n::Int, e::AbstractVector{Int})
    N=sum(e)
    r = one(parent(f))
    for _ in 1:n
        r = QuiverTools.__truncated_product(r, f, N)
    end
    r
end

"""
    KacPoly(Q::Quiver, e::AbstractVector{Int})

Compute the plethystic logarithm of the generating series of nilpotent motives of `Q`,
truncated at ``z^e``; its coefficient of ``z^a`` is correct for every ``a \\leq e``
(entrywise), while all other terms are affected by the truncation and should be ignored.

Write
```math
B = \\sum_{0 \\neq d \\leq e} \\; \\sum_{v} L^{\\sigma(v)}
    \\prod_{s} \\frac{[N(Q, v_s)]}{[\\mathrm{GL}_{v_s}]} \\, z^d,
```
where ``v = (v_1, …, v_r)`` runs over the tuples of dimension vectors with
``\\sum_s s \\, v_s = d``, ``[N(Q, v_s)]`` is the motive of the nullcone and
``[\\mathrm{GL}_{v_s}]`` the motive of the general linear group. This function returns
```math
\\sum_{j \\geq 1} \\frac{\\mu(j)}{j} \\, \\psi_j\\Big( \\sum_{i \\geq 1}
    \\frac{(-1)^{i-1}}{i} B^i \\Big),
```
where ``\\mu`` is the Möbius function and ``\\psi_j`` the Adams operation
``L \\mapsto L^j``, ``z_c \\mapsto z_c^j``. All products are truncated, so the result is
only correct up to ``z^e``; its coefficient of ``z^e`` is what
[`nilpotentKacPolyfordimvec`](@ref) uses.

# Input

- `Q::Quiver`: a quiver.
- `e::AbstractVector{Int}`: a dimension vector of `Q`.

# Output

- a polynomial in ``\\mathbb{Q}(L)[z_1, …, z_n]``, with one variable ``z_c`` per vertex
  of `Q`.

# Examples

```jldoctest
julia> KacPoly(loop_quiver(1), [2])
(-2*L^2 - 3)//(4*L^4 - 4)*z_1^4 + 1//(L - 1)*z_1^2 + 1//(L - 1)*z_1
```
```jldoctest
julia> KacPoly(loop_quiver(2), [2])
(-2*L^4 - 4*L^2 - 3)//(4*L^4 - 4)*z_1^4 + (L + 1)//(L - 1)*z_1^2 + 1//(L - 1)*z_1
```
```jldoctest
julia> KacPoly(kronecker_quiver(2), [1, 1])
-1//(2*L^2 - 4*L + 2)*z_1^2 + (L + 1)//(L - 1)*z_1*z_2 - 1//(2*L^2 - 4*L + 2)*z_2^2 + 1//(L - 1)*z_1 + 1//(L - 1)*z_2
```
"""
function KacPoly(Q::Quiver, e::AbstractVector{Int}) 
    K, (L,) = __lefschetz()
    S, zs = Singular.polynomial_ring(K, ["z_$i" for i in 1:n_vertices(Q)])
    m = maximum(e)
    vterm(v) = __Lpow(__sigma(Q, v)) *
               prod(s -> __cached_nullcone_motive(Q, v[s]) // __motive_gl_dimvec(v[s]), 1:length(v); init=one(K)) # contribution of one partition in B

    dims = __propersubvectorwithditself(e) #all exponents d of B 
    parts_per_d = [__weighted_partitions(d) for d in dims] #and for each one, all tuples of partitions of d

    for parts in parts_per_d, v in parts, s in 1:length(v) #runs through all motives that are needed later and calculates it once
        __cached_nullcone_motive(Q, v[s])
    end

    partials = Vector{elem_type(S)}(undef, length(dims)) #all summands of B
    for idx in eachindex(dims)
        d = dims[idx]
        partials[idx] = sum(v -> vterm(v), parts_per_d[idx]; init=zero(K)) * __ztothepowerofdimvector(zs,d)
    end
    B = sum(partials; init=zero(K))

    N = sum(e)
    powers = Vector{elem_type(S)}(undef, N) # all summand in the inner sum (sum running over i)
    for i in 1:N
        powers[i] = ((-1)^(i - 1) * (K(1) // K(i))) * __trunc_pow(B, i, e)
    end
    inner = sum(powers; init=zero(S))

    x = zero(S)
    for j in 1:m
        x += (K(QuiverTools.__mobius(j)) // K(j)) * __psi(j, inner) #adding all summand in the outer sum (sum running over j)
    end

    return x
end

"""
    __coeff_at(P, d)

Return the coefficient of the monomial ``z^d = z_1^{d_1} \\cdots z_n^{d_n}`` in the
polynomial `P` of ``\\mathbb{Q}(L)[z_1, …, z_n]``, as an element of ``\\mathbb{Q}(L)``.
If `P` has no such term, the result is zero.

For internal use only.
"""
function __coeff_at(P, d::AbstractVector{<:Integer})
    return coeff(P, __ztothepowerofdimvector(gens(parent(P)), d))
end

"""
    nilpotentKacPolyfordimvec(Q::Quiver, e::AbstractVector{Int})

Compute the nilpotent Kac polynomial of `Q` for the dimension vector `e`.

It is obtained from the truncated plethystic logarithm computed by [`KacPoly`](@ref)
as
```math
A^{\\mathrm{nil}}_{Q, e}(L) = (L - 1) \\, [\\, \\mathrm{KacPoly}(Q, e) \\,]_{z^e},
```
where ``[\\,-\\,]_{z^e}`` denotes the coefficient of ``z^e``. Only this coefficient is
used, so the truncation in [`KacPoly`](@ref) does not affect the result.

# Input

- `Q::Quiver`: a quiver.
- `e::AbstractVector{Int}`: a dimension vector of `Q`.

# Output

- the nilpotent Kac polynomial ``A^{\\mathrm{nil}}_{Q, e}``, as an element of the
  function field ``\\mathbb{Q}(L)``.

# Examples

For the loop quiver with one loop:

```jldoctest
julia> nilpotentKacPolyfordimvec(loop_quiver(1), [2])
1
```

With two loops:

```jldoctest
julia> nilpotentKacPolyfordimvec(loop_quiver(2), [2])
L+1
```

For an acyclic quiver every representation is nilpotent, so this is the ordinary Kac
polynomial. For the Kronecker quiver and `e = (1, 1)` it is ``L + 1``:

```jldoctest
julia> nilpotentKacPolyfordimvec(kronecker_quiver(2), [1, 1])
L+1
```
"""
function nilpotentKacPolyfordimvec(Q::Quiver, e::AbstractVector{Int})
    K, (L,) = __lefschetz()
    result = __coeff_at(KacPoly(Q, e), e) * (L - 1)
    return result
end
function nilpotentKacPolyfordimvec(Q::Quiver, e::AbstractVector{Int})
    K, (L,) = __lefschetz()
    result = __coeff_at(KacPoly(Q, e), e) * (L - 1)
    return result
end
