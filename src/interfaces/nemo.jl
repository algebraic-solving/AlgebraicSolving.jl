
@doc Markdown.doc"""
    @_no_finalizers ccall(...)

Evaluate a call into msolve without running finalizers on the current task.

msolve shares FLINT with Nemo, which routes FLINT's and GMP's memory
functions to Julia's allocator: an allocation inside msolve may trigger a
garbage collection, and the finalizers of Nemo's integers and rationals then
re-enter FLINT. FLINT's pool of integers is not reentrant: when
`_fmpz_new_mpz` grows its array, the array is reallocated before the new
pointer is stored, so a finalizer calling `_fmpz_clear_mpz` there writes to
and reallocates the freed array. This corrupts the heap, e.g. in the
extraction of real roots of msolve >= 0.12, which reads the coefficients of
the parametrization as FLINT integers.

The garbage collector still runs; the finalizers it finds are run once the
call returns. FLINT's pool is local to each thread, so finalizers running on
other threads do no harm.

**Note**: This is an internal macro.
"""
macro _no_finalizers(ex)
    quote
        GC.enable_finalizers(false)
        try
            $(esc(ex))
        finally
            GC.enable_finalizers(true)
        end
    end
end

# msolve's modulus of GF(q), q = 16 or 256 (src/neogb/gf2_ext.c in msolve),
# evaluated at x
function _msolve_modulus(q, x)
    return q == 16 ? x^4 + x + 1 : x^8 + x^4 + x^3 + x + 1
end

@doc Markdown.doc"""
    _msolve_modulus_root(K::Ring)

Return a root of msolve's modulus in `K` if `K` is GF(16) or GF(256),
zero otherwise.

msolve represents an element of GF(16) or GF(256) by a byte: bit `i` is the
coefficient of `t^i` modulo `t^4+t+1`, resp. `t^8+t^4+t^3+t+1`. In Nemo `K`
may be defined by another polynomial, so the conversions of coefficients map
`t` to a root `r` of msolve's modulus in `K`. Any root gives an isomorphism,
but the input and the output of one computation must be converted with the
same root.

**Note**: This is an internal function.
"""
function _msolve_modulus_root(K::Ring)
    if characteristic(K) != 2 || !(order(K) in (16, 256))
        return zero(K)
    end
    _, t = polynomial_ring(K, "t")
    return first(roots(_msolve_modulus(order(K), t)))
end

@doc Markdown.doc"""
    _msolve_byte_table(r::FieldElem, K::Field)

Return the vector of the elements of `K` = GF(16) or GF(256) ordered by
msolve's bytes: entry `b+1` is the element with byte `b`, i.e. the sum of the
`r^i` for the bits `i` set in `b`.

Raise an error if `r` is not a root of msolve's modulus in `K`.

**Note**: This is an internal function.
"""
function _msolve_byte_table(r::FieldElem, K::Field)
    if parent(r) != K || characteristic(K) != 2 || !(order(K) in (16, 256))
        error("A root of msolve's modulus must lie in the coefficient field GF(16) or GF(256).")
    end
    q = Int(order(K))
    if !iszero(_msolve_modulus(q, r))
        error("$(r) is not a root of msolve's modulus of GF($(q)).")
    end
    k = q == 16 ? 4 : 8
    powers = [r^i for i in 0:k-1]
    # isodd(b >> i): bit i of b is set
    return [sum((powers[i+1] for i in 0:k-1 if isodd(b >> i)); init = zero(K)) for b in 0:q-1]
end

@doc Markdown.doc"""
    _convert_to_msolve(
            F::Vector{T},
            r::RingElem = zero(base_ring(parent(first(F))))) where T <: MPolyRingElem

Convert a vector of polynomials to input data for msolve.

Over GF(16) and GF(256), `r` must be a root of msolve's modulus in the
coefficient field (see `_msolve_modulus_root`), and the coefficients are
converted to msolve's bytes. Over all other rings `r` must be zero.

Over the rationals each coefficient gives two entries, its numerator and its
denominator; over the integers too, with denominator `1`.

**Note**: This is an internal function.
"""
function _convert_to_msolve(
        F::Vector{T},
        r::RingElem = zero(base_ring(parent(first(F))))) where T <: MPolyRingElem

    R = parent(first(F))
    
    nr_vars    = nvars(R)
    nr_gens    = length(F)
    lens       = Int32[length(F[i]) for i in 1:nr_gens]
    nr_terms   = sum(lens)
    field_char = characteristic(R)

    # GF(16) and GF(256) only with a root r of msolve's modulus; degree is
    # not defined for ZZ
    if iszero(r) && !(base_ring(R) isa ZZRing) &&
            (field_char >= 2^52 || degree(base_ring(R)) != 1)
        error("At the moment we only support the rationals, the integers, prime fields of characteristic < 2^52, GF(16) and GF(256).")
    end

    lens = Int32[]
    # get coefficients
    if field_char == 0
        cfs = BigInt[]
    else
        cfs = Int64[]
    end
    if !iszero(r)
        # GF(16) or GF(256): byte[c] is msolve's byte of c
        table = _msolve_byte_table(r, base_ring(R))
        byte  = Dict(table[b+1] => b for b in 0:length(table)-1)
        for i in 1:nr_gens
            if F[i] != R(0)
                for cf in coefficients(F[i])
                    push!(cfs, byte[cf])
                end
                push!(lens, length(F[i]))
            end
        end
    elseif field_char == 0
        # QQ or ZZ (denominator 1)
        for i in 1:nr_gens
            if F[i] != R(0)
                for cf in coefficients(F[i])
                    push!(cfs, BigInt(numerator(cf)))
                    push!(cfs, BigInt(denominator(cf)))
                end
                push!(lens, length(F[i]))
            end
        end
    else
        for i in 1:nr_gens
            if F[i] != R(0)
                for cf in coefficients(F[i])
                    push!(cfs, Int64(lift(Nemo.ZZ, cf)))
                end
                push!(lens, length(F[i]))
            end
        end
    end

    # get exponent vectors
    exps  = Int32[]
    for i in 1:nr_gens
        for ev in exponent_vectors(F[i])
            append!(exps, convert(Vector{Int32}, ev))
        end
    end

    return lens, cfs, exps, length(lens)
end

@doc Markdown.doc"""
    _convert_finite_field_gb_to_abstract_algebra(
        bld::Int32,
        blen::Vector{Int32},
        bcf::Vector{Int64},
        bexp::Vector{Int32},
        R::MPolyRing,
        eliminate::Int=0,
        r::FieldElem=zero(coefficient_ring(R))
        )

Converts a finite Gröbner basis computed internally via msolve
to a vector of polynomials.

Over GF(16) and GF(256), `r` must be the root of msolve's modulus with which
the input was converted (see `_convert_to_msolve`). Over prime fields `r` must
be zero.

**Note**: This is an internal function.
"""
function _convert_finite_field_array_to_abstract_algebra(
        bld::Int32,
        blen::Vector{Int32},
        bcf::Vector{Int64},
        bexp::Vector{Int32},
        R::MPolyRing,
        eliminate::Int=0,
        r::FieldElem=zero(coefficient_ring(R))
        )

    if characteristic(R) == 0
        error("At the moment we only support finite fields.")
    end

    nr_gens = bld
    nr_vars = nvars(R)
    CR      = coefficient_ring(R)

    if iszero(r) && degree(CR) != 1
        error("Over GF(16) and GF(256) a root of msolve's modulus is needed, other fields which are not prime are not supported.")
    end
    # GF(16) or GF(256): table[b+1] is the element with msolve's byte b
    if !iszero(r)
        table = _msolve_byte_table(r, CR)
    end

    basis = (typeof(R(0)))[]
    #= basis = Vector{MPolyRingElem}(undef, bld) =#

    len   = 0

    if eliminate > 0
        z = zeros(Int, eliminate)
    end
    for i in 1:nr_gens
        #= check if element is part of the eliminated basis =#
        if eliminate > 0
            cmp = convert(Vector{Int}, bexp[(len)*nr_vars+1:(len+1)*nr_vars])
            if cmp[1:eliminate] > z
                continue
            end
        end
        if bcf[len+1] == 0
            push!(basis, R(0))
        else
            g  = MPolyBuildCtx(R)
            for j in 1:blen[i]
                c = iszero(r) ? CR(bcf[len+j]) : table[bcf[len+j]+1]
                push_term!(g, c,
                           convert(Vector{Int}, bexp[(len+j-1)*nr_vars+1:(len+j)*nr_vars]))
            end
            push!(basis, finish(g))
        end
        len +=  blen[i]
    end

    return basis
end

function _convert_rational_array_to_abstract_algebra(
        bld::Int32,
        blen::Vector{Int32},
        bcf::Union{Vector{QQFieldElem},Vector{ZZRingElem}},
        bexp::Vector{Int32},
        R::MPolyRing,
        normalize::Bool=false,
        eliminate::Int=0
        )

    #  Note: Over QQ msolve already returns the eliminated basis
    #  only in order to save memory due to possible huge
    #  coefficient sizes. Over ZZ it returns the full basis w.r.t.
    #  the elimination order, the elements involving the first
    #  eliminate variables are removed below.
    #  normalize is only possible over QQ.
    if characteristic(R) != 0
        error("We assume QQ or ZZ as base ring here.")
    end

    nr_gens = bld
    nr_vars = nvars(R)
    CR      = coefficient_ring(R)

    basis = (typeof(R(0)))[]

    len   = 0

    for i in 1:nr_gens
        #= skip the element if its leading monomial, hence (block order)
           the whole element, involves eliminated variables =#
        if eliminate > 0 && any(!iszero, bexp[len*nr_vars+1:len*nr_vars+eliminate])
            len += blen[i]
            continue
        end
        if bcf[len+1] == 0
            push!(basis, R(0))
        else
            g  = MPolyBuildCtx(R)
            lc = bcf[len+1]

            if normalize && lc != 1
                for j in 1:blen[i]
                    push_term!(g, bcf[len+j]/lc,
                               convert(Vector{Int}, bexp[(len+j-1)*nr_vars+1:(len+j)*nr_vars]))
                end
            else
                for j in 1:blen[i]
                    push_term!(g, bcf[len+j],
                               convert(Vector{Int}, bexp[(len+j-1)*nr_vars+1:(len+j)*nr_vars]))
                end
            end
            push!(basis, finish(g))
        end
        len +=  blen[i]
    end

    return basis
end
