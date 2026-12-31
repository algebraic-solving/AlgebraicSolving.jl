import msolve_jll: libneogb, libmsolve

export groebner_basis, leading_monomials, eliminate

@doc Markdown.doc"""
    eliminate(I::Ideal{T} where T <: MPolyRingElem, eliminate::Int,  <keyword arguments>)

Compute a Groebner basis of the ideal `I` w.r.t. to the product monomial ordering defined by two blocks
w.r.t. the degree reverse lexicographical monomial ordering using Faugère's F4 algorithm. Hereby the first block includes
the first `eliminate` variables.
Over the integers a reduced strong Gröbner basis is computed.

At the moment the underlying algorithm is based on variants of Faugère's F4 Algorithm.

**Note**: At the moment only ground fields of characteristic `p`, `p` prime, `p < 2^{52}`, the fields `GF(16)` and `GF(256)`, the rationals and the integers are supported.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `eliminate::Int=0`: size of first block of variables to be eliminated.
- `intersect::Bool=true`: compute the `eliminate`-th elimination ideal; if `false`, return the full Gröbner basis w.r.t. the elimination order.
- `elim_drl::Int=2`: when eliminating, compute a Gröbner basis w.r.t. the degree reverse lexicographical monomial ordering first: never (`0`), always (`1`), heuristic choice (`2`, default), only applicable when working over the rationals.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `complete_reduction::Bool=true`: compute a reduced Gröbner basis for `I`.
- `normalize::Bool=false`: normalize generators of Gröbner basis for `I`, only applicable when working over the rationals.
- `truncate_lifting::Int=0`: truncates the lifting process to given number of elements, only applicable when working over the rationals.
- `worker_pool::Union{Nothing,AbstractWorkerPool}=nothing`: run the Gröbner basis computation on a worker from the given pool, if not `nothing`.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R, (x,y,z) = polynomial_ring(GF(101),["x","y","z"], internal_ordering=:degrevlex)
(Multivariate polynomial ring in 3 variables over GF(101), FqMPolyRingElem[x, y, z])

julia> I = Ideal([x+2*y+2*z-1, x^2+2*y^2+2*z^2-x, 2*x*y+2*y*z-y])
FqMPolyRingElem[x + 2*y + 2*z + 100, x^2 + 2*y^2 + 2*z^2 + 100*x, 2*x*y + 2*y*z + 100*y]

julia> eliminate(I, 2)
1-element Vector{FqMPolyRingElem}:
 z^4 + 38*z^3 + 95*z^2 + 95*z
```
"""
function eliminate(
        I::Ideal{T} where T <: MPolyRingElem,
        eliminate::Int;
        intersect::Bool=true,
        elim_drl::Int=2,
        initial_hts::Int=17,
        nr_thrds::Int=1,
        max_nr_pairs::Int=0,
        la_option::Int=2,
        complete_reduction::Bool=true,
        normalize::Bool=false,
        truncate_lifting::Int=0,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing,
        info_level::Int=0
        )
    if eliminate <= 0
        error("Number of variables to be eliminated is <= 0.")
    else
        return groebner_basis(I, initial_hts=initial_hts,nr_thrds=nr_thrds,
                              max_nr_pairs=max_nr_pairs, la_option=la_option,
                              eliminate=eliminate, intersect=intersect,
                              elim_drl=elim_drl,
                              complete_reduction=complete_reduction,
                              normalize = normalize,
                              truncate_lifting = truncate_lifting,
                              worker_pool = worker_pool,
                              info_level=info_level)
    end
end

@doc Markdown.doc"""
    groebner_basis(I::Ideal{T} where T <: MPolyRingElem, <keyword arguments>)

Compute a Groebner basis of the ideal `I` w.r.t. to the degree reverse lexicographical monomial ordering using Faugère's F4 algorithm.
Over the integers a reduced strong Gröbner basis is computed.
At the moment the underlying algorithm is based on variants of Faugère's F4 Algorithm.

With `lex = true`, the reduced Gröbner basis w.r.t. the
lexicographical monomial ordering is computed instead, sorted by
increasing leading monomials. This functionality is available only if
`I` is zero-dimensional. The polynomials are printed in the monomial
ordering of their ring: use `internal_ordering=:lex` to see the
leading terms first.

**Note**: At the moment only ground fields of characteristic `p`, `p` prime, `p < 2^{52}`, the fields `GF(16)` and `GF(256)`, the rationals and the integers are supported.
Lexicographical Gröbner bases are only computed for zero-dimensional ideals over the rationals and prime fields of characteristic `p < 2^{31}`.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `eliminate::Int=0`: size of first block of variables to be eliminated.
- `intersect::Bool=true`: compute the `eliminate`-th elimination ideal; if `false`, return the full Gröbner basis w.r.t. the elimination order.
- `elim_drl::Int=2`: when eliminating, compute a Gröbner basis w.r.t. the degree reverse lexicographical monomial ordering first: never (`0`), always (`1`), heuristic choice (`2`, default), only applicable when working over the rationals.
- `complete_reduction::Bool=true`: compute a reduced Gröbner basis for `I`.
- `normalize::Bool=false`: normalize generators of Gröbner basis for `I`, only applicable when working over the rationals.
- `truncate_lifting::Int=0`: truncates the lifting process to given number of elements, only applicable when working over the rationals.
- `lex::Bool=false`: compute the reduced Gröbner basis w.r.t. the lexicographical monomial ordering.
- `worker_pool::Union{Nothing,AbstractWorkerPool}=nothing`: if not `nothing`, run the core Gröbner-basis array computation on a worker from this pool.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R, (x,y,z) = polynomial_ring(GF(101),["x","y","z"], internal_ordering=:degrevlex)
(Multivariate polynomial ring in 3 variables over GF(101), FqMPolyRingElem[x, y, z])

julia> I = Ideal([x+2*y+2*z-1, x^2+2*y^2+2*z^2-x, 2*x*y+2*y*z-y])
FqMPolyRingElem[x + 2*y + 2*z + 100, x^2 + 2*y^2 + 2*z^2 + 100*x, 2*x*y + 2*y*z + 100*y]

julia> groebner_basis(I)
4-element Vector{FqMPolyRingElem}:
 x + 2*y + 2*z + 100
 y*z + 82*z^2 + 10*y + 40*z
 y^2 + 60*z^2 + 20*y + 81*z
 z^3 + 28*z^2 + 64*y + 13*z

julia> groebner_basis(I, eliminate=2)
1-element Vector{FqMPolyRingElem}:
 z^4 + 38*z^3 + 95*z^2 + 95*z

julia> groebner_basis(I, lex=true)
3-element Vector{FqMPolyRingElem}:
 z^4 + 38*z^3 + 95*z^2 + 95*z
 30*z^3 + 32*z^2 + y + 87*z
 41*z^3 + 37*z^2 + x + 30*z + 100
```
"""
function groebner_basis(
        I::Ideal{T} where T <: MPolyRingElem;
        initial_hts::Int=17,
        nr_thrds::Int=1,
        max_nr_pairs::Int=0,
        la_option::Int=2,
        eliminate::Int=0,
        intersect::Bool=true,
        elim_drl::Int=2,
        complete_reduction::Bool=true,
        normalize::Bool=false,
        truncate_lifting::Int=0,
        lex::Bool=false,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing,
        info_level::Int=0
        )
    # msolve's lex basis is always the full reduced one
    if lex && (eliminate != 0 || !intersect || !complete_reduction || truncate_lifting != 0)
        error("Lexicographical Gröbner bases cannot be combined with eliminate, intersect, complete_reduction or truncate_lifting.")
    end
    # I.gb[eliminate] holds the DRL bases, a lex basis goes under a hashed key
    key = if lex
        reinterpret(Int64, hash((:lex, normalize)) | 0x8000000000000000)
    elseif intersect && complete_reduction && !normalize && truncate_lifting == 0
        eliminate
    else
        reinterpret(Int64, hash((eliminate, intersect, complete_reduction, normalize, truncate_lifting)) | 0x8000000000000000)
    end
    return get!(I.gb, key) do
        _core_groebner_basis(I, initial_hts = initial_hts, nr_thrds = nr_thrds,
                             max_nr_pairs = max_nr_pairs, la_option = la_option,
                             eliminate = eliminate, intersect = intersect,
                             elim_drl = elim_drl,
                             complete_reduction = complete_reduction,
                             normalize = normalize,
                             truncate_lifting = truncate_lifting,
                             lex = lex,
                             worker_pool = worker_pool,
                             info_level = info_level)
    end
end

@doc Markdown.doc"""
    leading_monomials(I::Ideal{T}, <keyword arguments>) where {T <: MPolyRingElem}

Compute the minimal generators of the leading term ideal of `I`
w.r.t. to the degree reverse lexicographical monomial ordering using
Faugère's F4 algorithm. Over the integers, these are the leading terms of
the reduced strong Gröbner basis, with their coefficients.

**Note**: At the moment only ground fields of characteristic `p`, `p` prime, `p < 2^{52}`, the fields `GF(16)` and `GF(256)`, the rationals and the integers are supported.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `worker_pool::Union{Nothing,AbstractWorkerPool}=nothing`: if not `nothing`, run the core Gröbner-basis array computation on a worker from this pool.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R, (x,y,z) = polynomial_ring(GF(101),["x","y","z"], internal_ordering=:degrevlex)
(Multivariate polynomial ring in 3 variables over GF(101), FqMPolyRingElem[x, y, z])

julia> I = Ideal([x+2*y+2*z-1, x^2+2*y^2+2*z^2-x, 2*x*y+2*y*z-y])
FqMPolyRingElem[x + 2*y + 2*z + 100, x^2 + 2*y^2 + 2*z^2 + 100*x, 2*x*y + 2*y*z + 100*y]

julia> leading_monomials(I)
4-element Vector{FqMPolyRingElem}:
 x
 y*z
 y^2
 z^3
```
"""
function leading_monomials(
        I::Ideal{T};
        initial_hts::Int=17,
        nr_thrds::Int=1,
        max_nr_pairs::Int=0,
        la_option::Int=2,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing,
        info_level::Int=0
        )  where {T <: MPolyRingElem}

    if all(iszero, I.gens)
        return T[]
    end

    if haskey(I.gb, 0)
        return _leading_monomials_of_gb(I.gb[0])
    end

    return _core_leading_monomials(I, initial_hts = initial_hts, nr_thrds = nr_thrds,
                                   max_nr_pairs = max_nr_pairs, la_option = la_option,
                                   worker_pool = worker_pool,
                                   info_level = info_level)
end

@doc Markdown.doc"""
    _core_groebner_basis_array(lens::Vector{Int32}, cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}}, exps::Vector{Int32}, field_char::Int, <keyword arguments>)

Compute a Gröbner basis (or the minimal generators of the leading monomial ideal, see the keyword arguments below) of the ideal defined by the input data w.r.t. to the degree reverse lexicographical monomial ordering using Faugère's F4 algorithm.

**Note**: Both the input and output of this function are given as flattened arrays of integers instead of polynomials.

# Arguments
- `lens::Vector{Int32}`: vector of number of terms per generator.
- `cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}}`: vector of coefficients of all generators, concatenated. When working over the rationals, the coefficients are given as pairs of numerators and denominators, i.e. `cfs[2*i-1]` is the numerator and `cfs[2*i]` the denominator of the `i`-th coefficient. Over prime fields, the input coefficients may be of type `Int32` or `Int64`, the coefficients of the returned basis are of type `Int64`.
- `exps::Vector{Int32}`: vector of exponent vectors of all generators, concatenated.
- `field_char::Int`: characteristic of the ground field, `0` for the rationals and the integers, `16` or `256` for `GF(16)` or `GF(256)`, whose coefficients are given as msolve's bytes (see `_convert_to_msolve`).
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `eliminate::Int=0`: size of first block of variables to be eliminated.
- `elim_full_basis::Bool=false`: return the full Gröbner basis w.r.t. the elimination order instead of only the basis of the elimination ideal, only applicable when working over the rationals (over prime fields the full basis is always returned).
- `elim_drl::Int=2`: when eliminating, compute a Gröbner basis w.r.t. the degree reverse lexicographical monomial ordering first: never (`0`), always (`1`), heuristic choice (`2`, default), only applicable when working over the rationals.
- `complete_reduction::Bool=true`: compute a reduced Gröbner basis for `I`.
- `truncate_lifting::Int=0`: truncates the lifting process to given number of elements, only applicable when working over the rationals.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `only_leading_monomials::Bool=false`: If `true` return only the minimal generators of the leading monomial ideal of the input ideal. This option is ignored `field_char` is positive.
- `over_zz::Bool=false`: compute the reduced strong Gröbner basis over the integers, only with `field_char = 0`; the input coefficients are given as over the rationals, with all denominators `1`. msolve always returns the full reduced basis w.r.t. the elimination order, so `elim_full_basis`, `elim_drl`, `complete_reduction`, `truncate_lifting` and `only_leading_monomials` have no effect.
- `lex::Bool=false`: compute the reduced Gröbner basis w.r.t. the lexicographical monomial ordering of a zero-dimensional ideal, only with `field_char = 0` (the rationals) or a prime `field_char < 2^31`. The basis is sorted by increasing leading monomials; `eliminate`, `elim_full_basis`, `elim_drl`, `complete_reduction`, `truncate_lifting` and `only_leading_monomials` have no effect.
```

**Note**: This is an internal function.
"""
function _core_groebner_basis_array(
    lens::Vector{Int32},
    cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}},
    exps::Vector{Int32},
    field_char::Int;
    initial_hts::Int=17,
    nr_thrds::Int=1,
    max_nr_pairs::Int=0,
    la_option::Int=2,
    eliminate::Int=0,
    elim_full_basis::Bool=false, # only affects char. 0
    elim_drl::Int=2, # only affects char. 0
    complete_reduction::Bool=true,
    truncate_lifting::Int=0,
    info_level::Int=0,
    only_leading_monomials::Bool=false, # option is ignored if `field_char != 0`
    over_zz::Bool=false, # only with field_char == 0
    lex::Bool=false, # only with field_char == 0 or a prime < 2^31
    )::Tuple{Vector{Int32},Union{Vector{Int64},Vector{BigInt}},Vector{Int32}}

    if over_zz && field_char != 0
        error("Gröbner bases over the integers need field_char = 0.")
    end
    if lex && (over_zz || field_char >= 2^31)
        error("Lexicographical Gröbner bases need the rationals or a prime field of characteristic < 2^31.")
    end

    nr_gens = length(lens)
    nr_vars = length(exps) ÷ sum(lens)

    mon_order = 0
    elim_block_size = eliminate
    reduce_gb = Int(complete_reduction)

    gb_ld = Ref(Cint(0))
    gb_len = Ref(Ptr{Cint}(0))
    gb_exp = Ref(Ptr{Cint}(0))
    gb_cf = Ref(Ptr{Cvoid}(0))

    if lex
        # over prime fields msolve reads 32 bit coefficients
        if field_char > 0
            cfs = convert(Vector{Int32}, cfs)
        end
        # print_gb = 2: the full basis, lift_matrix = 0 (msolve's default)
        nr_terms = @_no_finalizers ccall((:export_lex_groebner, libmsolve), Int,
            (Ptr{Nothing}, Ptr{Cint}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cvoid}},
                Ptr{Cint}, Ptr{Cint}, Ptr{Cvoid},
                Cuint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint),
            cglobal(:jl_malloc), gb_ld, gb_len, gb_exp, gb_cf, lens, exps, cfs,
            field_char, nr_vars, nr_gens, initial_hts, nr_thrds,
            max_nr_pairs, 0, la_option, 2, 0, info_level)
        # in both cases msolve has allocated nothing
        if nr_terms == -1
            error("msolve could not compute the lexicographical Gröbner basis.")
        end
        if gb_ld[] == -1
            error("Lexicographical Gröbner bases are only computed for zero-dimensional ideals.")
        end
    elseif over_zz
        # reduced strong Gröbner basis, print_gb = 2: the full basis
        nr_terms = @_no_finalizers ccall((:export_groebner_zz, libmsolve), Int,
            (Ptr{Nothing}, Ptr{Cint}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cvoid}},
                Ptr{Cint}, Ptr{Cint}, Ptr{Cvoid},
                Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint),
            cglobal(:jl_malloc), gb_ld, gb_len, gb_exp, gb_cf, lens, exps, cfs,
            elim_block_size, nr_vars, nr_gens, initial_hts, nr_thrds,
            max_nr_pairs, 0, la_option, 2, info_level)
        # on failure msolve has allocated nothing
        if nr_terms == -1
            error("msolve could not compute the Gröbner basis over the integers.")
        end
    elseif field_char == 0
        print_gb = only_leading_monomials ? 1 : 2
        nr_terms = @_no_finalizers ccall((:export_groebner_qq, libmsolve), Int,
            (Ptr{Nothing}, Ptr{Cint}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cvoid}},
                Ptr{Cint}, Ptr{Cint}, Ptr{Cvoid}, Cint, Cint, Cint, Cint, Cint, Cint,
                Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint),
            cglobal(:jl_malloc), gb_ld, gb_len, gb_exp, gb_cf, lens, exps, cfs,
            field_char, mon_order, elim_block_size, nr_vars, nr_gens, initial_hts,
            nr_thrds, max_nr_pairs, 0, la_option, print_gb, reduce_gb, 0, truncate_lifting, info_level, elim_full_basis, elim_drl)
    else
        # export_f4_64 takes and returns 32-bit coefficients for p < 2^31,
        # 64-bit ones otherwise
        cfs = convert(Vector{field_char < 2^31 ? Int32 : Int64}, cfs)
        nr_terms = @_no_finalizers ccall((:export_f4_64, libneogb), Int,
            (Ptr{Nothing}, Ptr{Cint}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cvoid}},
                Ptr{Cint}, Ptr{Cint}, Ptr{Cvoid}, UInt64, Cint, Cint, Cint, Cint, Cint,
                Cint, Cint, Cint, Cint, Cint, Cint, Cint),
            cglobal(:jl_malloc), gb_ld, gb_len, gb_exp, gb_cf, lens, exps, cfs,
            field_char, mon_order, elim_block_size, nr_vars, nr_gens, initial_hts,
            nr_thrds, max_nr_pairs, 0, la_option, reduce_gb, 0, info_level)
    end

    # convert to julia array, also give memory management to julia
    jl_ld = gb_ld[]
    jl_len = Vector{Int32}(Base.unsafe_wrap(Array, gb_len[], jl_ld))
    jl_exp = Vector{Int32}(Base.unsafe_wrap(Array, gb_exp[], nr_terms * nr_vars))

    # coefficient handling depending on field characteristic
    if field_char == 0
        ptr = reinterpret(Ptr{BigInt}, gb_cf[])
        jl_cf = BigInt[deepcopy(unsafe_load(ptr, i)) for i in 1:nr_terms]
    elseif field_char < 2^31
        ptr = reinterpret(Ptr{Int32}, gb_cf[])
        jl_cf = Vector{Int64}(Base.unsafe_wrap(Array, ptr, nr_terms))
    else
        ptr = reinterpret(Ptr{Int64}, gb_cf[])
        jl_cf = Vector{Int64}(Base.unsafe_wrap(Array, ptr, nr_terms))
    end

    ccall((:free_f4_julia_result_data, libneogb), Nothing,
        (Ptr{Nothing}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cint}},
            Ptr{Ptr{Cvoid}}, Int, Int),
        cglobal(:jl_free), gb_len, gb_exp, gb_cf, jl_ld, field_char)

    return jl_len, jl_cf, jl_exp
end

function _core_groebner_basis(
        I::Ideal{T} where T <: MPolyRingElem;
        initial_hts::Int=17,
        nr_thrds::Int=1,
        max_nr_pairs::Int=0,
        la_option::Int=2,
        eliminate::Int=0,
        elim_drl::Int=2, # only affects char. 0
        intersect::Bool=true,
        complete_reduction::Bool=true,
        normalize::Bool=false,
        truncate_lifting::Int=0,
        lex::Bool=false,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing,
        info_level::Int=0
        )
    F = I.gens

    # the zero ideal has positive dimension
    if lex && iszero(F)
        error("Lexicographical Gröbner bases are only computed for zero-dimensional ideals.")
    end
    if iszero(F)
        I.gb[eliminate] = length(F)==0 ? F : F[1:1]
        return I.gb[eliminate]
    end

    R = first(F).parent
    nr_vars     = nvars(R)
    nr_gens     = length(F)
    field_char  = Int(characteristic(R))
    # characteristic 0 as QQ: over ZZ msolve computes a reduced strong
    # Gröbner basis
    over_zz     = base_ring(R) isa ZZRing

    mon_order       = 0
    elim_block_size = eliminate
    if elim_block_size >= nr_vars
        error("Number of variables to be eliminated is bigger than number of variables in ring.")
    end
    reduce_gb       = Int(complete_reduction)
    # convert ideal to flattened arrays of ints

    if !(field_char == 0)
        if !(is_probable_prime(field_char))
            error("At the moment we only support finite fields or the rationals.")
        end
    end

    # over GF(16) and GF(256) msolve takes the order of the field instead of
    # the characteristic, and the coefficients are converted with a root r of
    # msolve's modulus; over the other fields r is zero
    r = _msolve_modulus_root(base_ring(R))
    if lex && (over_zz || !iszero(r) || field_char >= 2^31)
        error("Lexicographical Gröbner bases need the rationals or a prime field of characteristic < 2^31.")
    end
    if !iszero(r)
        field_char = Int(order(base_ring(R)))
    end

    # nr_gens might change if F contains zero polynomials
    lens, cfs, exps, nr_gens = _convert_to_msolve(F, r)

    #  recheck if all input data is invalid
    if nr_gens == 0
        I.gb[eliminate] = F
        return I.gb[eliminate]
    end

    run_core_array = () -> _core_groebner_basis_array(
        lens, cfs, exps, field_char;
        initial_hts=initial_hts, nr_thrds=nr_thrds,
        max_nr_pairs=max_nr_pairs, la_option=la_option, eliminate=eliminate,
        # over QQ msolve lifts only the elimination ideal unless asked
        elim_full_basis=(!intersect && eliminate > 0), elim_drl=elim_drl,
        complete_reduction=complete_reduction, truncate_lifting=truncate_lifting,
        info_level=info_level, over_zz=over_zz, lex=lex)

    jl_len, jl_cf, jl_exp = if isnothing(worker_pool)
        run_core_array()
    else
        remotecall_fetch(run_core_array, worker_pool)
    end

    jl_ld = Int32(length(jl_len))
    nr_terms = length(jl_exp) ÷ nr_vars

    if nr_terms == 0
        I.gb[eliminate] = [R(0)]
        return I.gb[eliminate]
    end

    if over_zz
        jl_cf = ZZ.(jl_cf)
    elseif field_char == 0
        jl_cf = QQ.(jl_cf)
    end

    #  convert to basis, removing the eliminated variables if intersect;
    #  normalizing by the leading coefficient would leave ZZ
    if field_char == 0
        basis = _convert_rational_array_to_abstract_algebra(
            jl_ld, jl_len, jl_cf, jl_exp, R, normalize && !over_zz, intersect ? eliminate : 0)
    else
        basis = _convert_finite_field_array_to_abstract_algebra(
            jl_ld, jl_len, jl_cf, jl_exp, R, intersect ? eliminate : 0, r)
    end

    #  a lex basis is cached by groebner_basis under its own key; it gives
    #  the dimension and, in dimension 0, the degree: the number of standard
    #  monomials, which is the same for every monomial order
    if lex
        # a constant element: 1 is in I, the solution set is empty
        if length(basis) == 1 && is_constant(basis[1])
            I.dim = -1
        else
            I.dim = 0
        end
        lead_exps = [_lead_exp_ord(g, :lex) for g in basis]
        I.deg = numerator(_hilbert_series_mono(lead_exps, nr_vars))(1) |> abs
        return basis
    end

    #  only the basis without eliminated variables belongs under the key eliminate, see groebner_basis
    intersect && complete_reduction && !normalize && truncate_lifting == 0 ||
        return isempty(basis) ? [R(0)] : basis
    I.gb[eliminate] = isempty(basis) ? [R(0)] : basis
    return I.gb[eliminate]
end

# leading monomials of a Gröbner basis w.r.t. degrevlex ordering; over ZZ the
# leading terms with their coefficients, which generate the leading term ideal
function _leading_monomials_of_gb(G::Vector{T}) where T <: MPolyRingElem
    if base_ring(parent(first(G))) isa ZZRing
        return [_leading_term(g, :degrevlex) for g in G]
    end
    return [_leading_monomial(g, :degrevlex) for g in G]
end

# compute leading monomials w.r.t. degrevlex ordering
function _core_leading_monomials(
        I::Ideal{T} where T <: MPolyRingElem;
        initial_hts::Int=17,
        nr_thrds::Int=1,
        max_nr_pairs::Int=0,
        la_option::Int=2,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing,
        info_level::Int=0
        )

    F = I.gens
    R  = first(F).parent
    field_char  = Int(characteristic(R))

    # positive field characteristic or ZZ -> just compute a GB
    if !iszero(field_char) || base_ring(R) isa ZZRing
        gb = _core_groebner_basis(I, initial_hts = initial_hts,
                                  nr_thrds = nr_thrds,
                                  max_nr_pairs = max_nr_pairs,
                                  la_option = la_option,
                                  worker_pool = worker_pool)
        return _leading_monomials_of_gb(gb)
    end

    lens, cfs, exps, nr_gens = _convert_to_msolve(F)
    iszero(nr_gens) && error("Input ideal is zero.")

    run_core_array = () -> _core_groebner_basis_array(
        lens, cfs, exps, field_char;
        initial_hts=initial_hts, nr_thrds=nr_thrds,
        max_nr_pairs=max_nr_pairs, la_option=la_option, 
        info_level=info_level, only_leading_monomials=true)

    jl_len, _, jl_exp = if isnothing(worker_pool)
        run_core_array()
    else
        remotecall_fetch(run_core_array, worker_pool)
    end

    jl_ld = Int32(length(jl_len))
    nr_terms = length(jl_exp) ÷ nvars(R)
    iszero(nr_terms) && error("Input ideal is zero.")

    jl_cf = [one(QQ) for _ in 1:jl_ld]

    #  convert to monomials
    return _convert_rational_array_to_abstract_algebra(
        jl_ld, jl_len, jl_cf, jl_exp, R)
end
