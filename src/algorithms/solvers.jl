import msolve_jll: libmsolve

export real_solutions, rational_solutions, rational_parametrization

@doc Markdown.doc"""
    _get_rational_parametrization(nr::Int32, lens::Vector{Int32}, cfs::Union{Vector{BigInt},Vector{Int64}}, cfs_lf::Union{Vector{BigInt},Vector{Int64}}, nr_vars::Int32, K::Field)

Construct the rational parametrization of the solution set computed via msolve,
with polynomials over the ground field `K` (the rationals or a prime field).

**Note**: This is an internal function and should only be used inside `msolve()`.
"""
function _get_rational_parametrization(
        nr::Int32,
        lens::Vector{Int32},
        cfs::Union{Vector{BigInt},Vector{Int64}},
        cfs_lf::Union{Vector{BigInt},Vector{Int64}},
        nr_vars::Int32,
        K::Field
    )

    if isa(cfs, Vector{BigInt}) && characteristic(K) > 0
        error("incompatible coefficient data and ground field.")
    end
    
    if !isempty(cfs_lf)
        lf = [ZZRingElem(cfs_lf[i]) for i in 1:nr_vars]
    else
        lf = ZZRingElem[]
    end
    C, x  = polynomial_ring(K,"x")
    ctr   = 0

    elim  = C(elem_type(K)[K(cfs[i]) for i in 1:lens[1]])
    ctr += lens[1]

    denom = C(elem_type(K)[K(cfs[i+ctr]) for i in 1:lens[2]])
    ctr +=  lens[2]

    size  = nr-2
    p = Vector{elem_type(C)}(undef, size)
    k = 1
    for i in 3:nr
        # typed, a zero polynomial has no coefficients
        p[k]  = C(elem_type(K)[K(cfs[j+ctr]) for j in 1:lens[i]-1])
        # multiply parametrization polynomial directly with
        # corresponding coefficients
        p[k]  *=   -inv(K(cfs[lens[i]+ctr]))
        ctr   +=  lens[i]
        k     +=  1
    end

    return lf, elim, denom, p
end

@doc Markdown.doc"""
    _convert_param_to_msolve(rp::RationalParametrization{QQPolyRingElem})

Convert a rational parametrization to input data for msolve, the inverse of
`_get_rational_parametrization`: return `lens::Vector{Int32}` and `cfs::Vector{BigInt}`.

msolve's parametrization is `w(t) = 0`, `x_i = -v_i(t) / (c_i d(t))` for all
variables but the last one, which is `t`, with integer polynomials `w`, `d`,
`v_i` and nonzero integers `c_i`. `rp` stores `elim`, `denom` and
`param[i] = -v_i / c_i` over QQ. So `w` is `elim` times the lcm of its
denominators (same roots); with `D` the lcm of the denominators of `denom`,
`d = D * denom` and `q_i = D * param[i]`, so that `x_i = q_i / d`; `c_i` is the
lcm of the denominators of `q_i` and `v_i = -c_i * q_i`.

`lens` holds the numbers of coefficients of `w` and `d`, then those of each
`v_i` plus one; `cfs` the coefficients by increasing degrees, each `v_i`
followed by `c_i`.

Raises an error if `elim` is not square-free or not coprime with `denom`.

**Note**: This is an internal function.
"""
function _convert_param_to_msolve(rp::RationalParametrization{QQPolyRingElem})
    if length(rp.param) != length(rp.vars) - 1
        error("A rational parametrization needs one polynomial for each variable but the last one.")
    end
    # msolve isolates the simple real roots of elim, where denom must not vanish
    if iszero(rp.elim) || iszero(rp.denom) ||
            degree(gcd(rp.elim, derivative(rp.elim))) > 0 ||
            degree(gcd(rp.elim, rp.denom)) > 0
        error("The eliminating polynomial of a rational parametrization must be square-free and coprime with the denominator.")
    end

    w = denominator(rp.elim) * rp.elim
    D = denominator(rp.denom)
    d = D * rp.denom

    lens = Int32[degree(w) + 1, degree(d) + 1]
    cfs  = BigInt[]
    append!(cfs, [BigInt(numerator(coeff(w, i))) for i in 0:degree(w)])
    append!(cfs, [BigInt(numerator(coeff(d, i))) for i in 0:degree(d)])
    for p in rp.param
        q = D * p
        c = denominator(q)
        v = -c * q
        # degree(0) = -1: a zero polynomial only gives c
        push!(lens, degree(v) + 2)
        append!(cfs, [BigInt(numerator(coeff(v, i))) for i in 0:degree(v)])
        push!(cfs, BigInt(c))
    end

    return lens, cfs
end

@doc Markdown.doc"""
    _core_real_solutions_param_array(lens::Vector{Int32}, cfs::Vector{BigInt}, nr_vars::Int, last_var_added::Bool; <keyword arguments>)

Isolate the real roots of a rational parametrization via msolve, without any
Gröbner basis computation.

Return the number `nb` of real roots and the ends of the isolating intervals
of their coordinates, as two vectors `num` and `den`: coordinate `j` of root
`i` lies in `[num[k] / 2^den[k], num[k+1] / 2^den[k+1]]` with
`k = 2*((i-1)*n + j) - 1`, where `n` is the number of coordinates, see
`last_var_added`. The coordinates are in the order of the variables of the
parametrization.

**Note**: The input is given as flattened arrays of integers, see
`_convert_param_to_msolve`.

# Arguments
- `lens::Vector{Int32}`: numbers of coefficients of the eliminating polynomial and of the denominator, then those of each coordinate polynomial plus one.
- `cfs::Vector{BigInt}`: coefficients of these polynomials by increasing degrees, each coordinate polynomial followed by its constant.
- `nr_vars::Int`: number of variables of the parametrization.
- `last_var_added::Bool`: whether msolve added the last variable for a linear form; its coordinate is not returned, so `n = nr_vars - 1`, otherwise `n = nr_vars`.
- `precision::Int=32`: bit precision for the computed solutions.
- `nr_thrds::Int=1`: number of threads.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).

**Note**: This is an internal function.
"""
function _core_real_solutions_param_array(
        lens::Vector{Int32},
        cfs::Vector{BigInt},
        nr_vars::Int,
        last_var_added::Bool;
        precision::Int=32,
        nr_thrds::Int=1,
        info_level::Int=0
        )::Tuple{Int,Vector{BigInt},Vector{Int32}}

    nb  = Ref(Cint(0))
    num = Ref(Ptr{Cvoid}(0))
    den = Ref(Ptr{Cint}(0))

    ret = @_no_finalizers ccall((:msolve_julia_real_roots_param, libmsolve), Cint,
        (Ptr{Nothing}, Ptr{Cint}, Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cint}}, Cint,
            Ptr{Cint}, Ptr{Cvoid}, Cint, Cint, Cint, Cint),
        cglobal(:jl_malloc), nb, num, den, nr_vars,
        lens, cfs, last_var_added, precision, nr_thrds, info_level)
    # on invalid input msolve has allocated nothing
    if ret == -1
        error("msolve rejected the rational parametrization.")
    end

    # number of coordinates of each root
    nr_sol_vars = last_var_added ? nr_vars - 1 : nr_vars
    len = 2 * nb[] * nr_sol_vars
    num_ptr = reinterpret(Ptr{BigInt}, num[])
    jl_num = BigInt[deepcopy(unsafe_load(num_ptr, i)) for i in 1:len]
    jl_den = len > 0 ? Vector{Int32}(Base.unsafe_wrap(Array, den[], len)) : Int32[]

    ccall((:free_msolve_julia_real_roots, libmsolve), Nothing,
        (Ptr{Nothing}, Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cint}}, Int64, Int64),
        cglobal(:jl_free), num, den, nb[], nr_sol_vars)

    return Int(nb[]), jl_num, jl_den
end

# the isolating intervals returned by msolve as rational numbers, and their
# midpoints: nb points with nr_coords coordinates each, coordinate j of point i
# lies in [num[k] / 2^den[k], num[k+1] / 2^den[k+1]], k = 2*((i-1)*nr_coords + j) - 1
function _intervals_to_solutions(
        num::Vector{BigInt},
        den::Vector{Int32},
        nb::Int,
        nr_coords::Int
        )
    inter_sols = Vector{Vector{Vector{QQFieldElem}}}(undef, nb)
    sols = Vector{Vector{QQFieldElem}}(undef, nb)
    k = 1
    for i in 1:nb
        inter_sols[i] = Vector{Vector{QQFieldElem}}(undef, nr_coords)
        sols[i] = Vector{QQFieldElem}(undef, nr_coords)
        for j in 1:nr_coords
            lo = QQFieldElem(num[k]) >> Int64(den[k])
            hi = QQFieldElem(num[k+1]) >> Int64(den[k+1])
            inter_sols[i][j] = [lo, hi]
            sols[i][j] = (lo + hi) >> 1
            k += 2
        end
    end
    return inter_sols, sols
end

# the real solutions of rp, as isolating intervals and their midpoints, in the
# order of rp.vars without a variable added by msolve
function _core_real_solutions(
        rp::RationalParametrization{QQPolyRingElem};
        precision::Int=32,
        nr_thrds::Int=1,
        info_level::Int=0,
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing
        )
    # no solutions at all, as stored by _core_msolve
    if isempty(rp.vars)
        return Vector{Vector{QQFieldElem}}[], Vector{QQFieldElem}[]
    end

    lens, cfs = _convert_param_to_msolve(rp)
    nr_vars = length(rp.vars)
    # msolve added the last variable for a linear form
    last_var_added = !isempty(rp.cfs_lf)

    run_core_array = () -> _core_real_solutions_param_array(lens, cfs, nr_vars,
        last_var_added; precision, nr_thrds, info_level)

    nb, num, den = if isnothing(worker_pool)
        run_core_array()
    else
        remotecall_fetch(run_core_array, worker_pool)
    end

    nr_coords = last_var_added ? nr_vars - 1 : nr_vars
    return _intervals_to_solutions(num, den, nb, nr_coords)
end

@doc Markdown.doc"""
    _core_msolve_array(lens::Vector{Int32}, cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}}, exps::Vector{Int32}, variable_names::Vector{String}, field_char::Int; <keyword arguments>)

Compute a rational parametrization and the real solutions of the ideal via msolve.

**Note**: Both the input and output of this function are given as flattened arrays of integers and strings instead of polynomials.

Over a prime field, the coefficients of the parametrization and of the linear
form are returned as `Int64` in `[0, p)` and there are no real solutions.

# Arguments
- `lens::Vector{Int32}`: vector of number of terms per generator.
- `cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}}`: vector of coefficients of all generators, concatenated. When working over the rationals, the coefficients are given as pairs of numerators and denominators, i.e. `cfs[2*i-1]` is the numerator and `cfs[2*i]` the denominator of the `i`-th coefficient.
- `exps::Vector{Int32}`: vector of exponent vectors of all generators, concatenated.
- `variable_names::Vector{String}`: vector of variable names.
- `field_char::Int`: characteristic of the ground field, `0` for the rationals, otherwise a prime `p` with `2^15 <= p < 1515531528`.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `get_param::Int=1`: parametrization option: no (`0`), yes (`1`, default), only rational parametrization, no solutions are computed (`2`).
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `precision::Int=32`: bit precision for the computed solutions.
```

**Note**: This is an internal function.
"""
function _core_msolve_array(
    lens::Vector{Int32},
    cfs::Union{Vector{Int32},Vector{Int64},Vector{BigInt}},
    exps::Vector{Int32},
    variable_names::Vector{String},
    field_char::Int;
    initial_hts::Int=17,
    nr_thrds::Int=1,
    max_nr_pairs::Int=0,
    la_option::Int=2,
    get_param::Int=1,
    info_level::Int=0,
    precision::Int=32
)::Tuple{Vector{Int32},Vector{String},Union{Vector{BigInt},Vector{Int64}},Union{Vector{BigInt},Vector{Int64}},Vector{BigInt},Vector{Int32}}
    # msolve's bounds for sparse FGLM, the upper one is FGLM_SPARSE_MAX_PRIME
    if field_char > 0 && !(2^15 <= field_char < 1515531528)
        error("Over prime fields, rational parametrizations need a characteristic p with 2^15 <= p < 1515531528.")
    end
    # over prime fields msolve reads 32 bit coefficients
    if field_char > 0
        cfs = convert(Vector{Int32}, cfs)
    end

    nr_gens = length(lens)
    nr_vars = length(exps) ÷ sum(lens)

    #= add new variables and linear forms, =#
    genericity_handling = 2

    reset_ht = 0
    print_gb = 0

    mon_order = 0
    elim_block_size = 0
    use_signatures = 0

    res_ld = Ref(Cint(0))
    res_nr_vars = Ref(Cint(0))
    res_dim = Ref(Cint(0))
    res_dquot = Ref(Cint(0))
    nb_sols = Ref(Cint(0))
    res_len = Ref(Ptr{Cint}(0))
    res_vnames = Ref(Ptr{Ptr{Cchar}}(0))
    res_cf_lf = Ref(Ptr{Cvoid}(0))
    res_cf = Ref(Ptr{Cvoid}(0))
    sols_num = Ref(Ptr{Cvoid}(0))
    sols_den = Ref(Ptr{Cint}(0))

    @_no_finalizers ccall((:msolve_julia, libmsolve), Cvoid,
        (Ptr{Nothing}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint},
            Ptr{Ptr{Cint}}, Ptr{Ptr{Ptr{Cchar}}}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cint}, Ptr{Cvoid}, Ptr{Ptr{Cint}},
            Ptr{Cint}, Ptr{Cint}, Ptr{Cvoid}, Ptr{Ptr{Cchar}}, Ptr{Cchar}, Cint, Cint,
            Cint, Cint, Cint, Cint, Cint, Cint, Cint, Cint,
            Cint, Cint, Cint, Cint, Cint, Cint),
        cglobal(:jl_malloc), res_ld, res_nr_vars, res_dim, res_dquot,
        res_len, res_vnames, res_cf_lf, res_cf, nb_sols, sols_num, sols_den,
        lens, exps, cfs, variable_names, "/dev/null", field_char, mon_order,
        elim_block_size, nr_vars, nr_gens, initial_hts, nr_thrds, max_nr_pairs, reset_ht, la_option,
        use_signatures, print_gb, get_param, genericity_handling, precision, info_level)

    # convert to julia array, also give memory management to julia
    jl_ld = res_ld[]
    jl_rp_nr_vars = res_nr_vars[]
    jl_dim = res_dim[]
    jl_dquot = res_dquot[]

    # msolve rejected the input or the computation failed, nothing is allocated
    if jl_ld == -1
        error("msolve could not compute a rational parametrization.")
    end

    if jl_dim > 0
        error("Dimension of ideal is greater than zero, no solutions provided.")
    end

    if jl_dquot == 0
        return Int32[], String[], BigInt[], BigInt[], BigInt[], Int32[]
    end

    # get rational parametrization
    jl_len = Vector{Int32}(Base.unsafe_wrap(Array, res_len[], jl_ld))

    jl_vnames_ptrs = Base.unsafe_wrap(Array, res_vnames[], jl_rp_nr_vars)
    jl_vnames = [unsafe_string(jl_vnames_ptrs[i]) for i in 1:jl_rp_nr_vars]

    if field_char > 0
        # 32 bit coefficients, the linear form lies in the same array as the
        # parametrization and is freed with it
        jl_cf_lf_ptr = reinterpret(Ptr{Int32}, res_cf_lf[])
        if jl_cf_lf_ptr != Ptr{Int32}(0)
            jl_cf_lf = Vector{Int64}(Base.unsafe_wrap(Array, jl_cf_lf_ptr, jl_rp_nr_vars))
        else
            jl_cf_lf = Int64[]
        end
        jl_cf_ptr = reinterpret(Ptr{Int32}, res_cf[])
        jl_cf = Vector{Int64}(Base.unsafe_wrap(Array, jl_cf_ptr, sum(jl_len)))
    else
        jl_cf_lf_ptr = reinterpret(Ptr{BigInt}, res_cf_lf[])
        if jl_cf_lf_ptr != Ptr{BigInt}(0)
            jl_cf_lf = BigInt[deepcopy(unsafe_load(jl_cf_lf_ptr, i)) for i in 1:jl_rp_nr_vars]
        else
            jl_cf_lf = BigInt[]
        end
        jl_cf_ptr = reinterpret(Ptr{BigInt}, res_cf[])
        jl_cf = BigInt[deepcopy(unsafe_load(jl_cf_ptr, i)) for i in 1:sum(jl_len)]
    end

    jl_nb_sols = nb_sols[]

    # get solutions
    len = 2 * jl_nb_sols * nr_vars
    jl_sols_num_ptr = reinterpret(Ptr{BigInt}, sols_num[])
    jl_sols_num = BigInt[deepcopy(unsafe_load(jl_sols_num_ptr, i)) for i in 1:len]
    jl_sols_den_ptr = reinterpret(Ptr{Int32}, sols_den[])
    jl_sols_den = Vector{Int32}(Base.unsafe_wrap(Array, jl_sols_den_ptr, len))

    ccall((:free_msolve_julia_result_data, libmsolve), Nothing,
        (Ptr{Nothing}, Ptr{Ptr{Cint}}, Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cvoid}},
            Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cint}}, Clonglong, Clonglong, Clonglong, Clonglong, Clonglong),
        cglobal(:jl_free), res_len, res_cf, res_cf_lf, sols_num, sols_den,
        jl_ld, jl_rp_nr_vars, nr_vars, jl_nb_sols, field_char)

    return jl_len, jl_vnames, jl_cf_lf, jl_cf, jl_sols_num, jl_sols_den
end

@doc Markdown.doc"""
    _core_msolve(I::Ideal{T} where T <: MPolyRingElem, <keyword arguments>)

Compute a rational parametrization and the real solutions of the ideal `I` via msolve.

**Note**: This is an internal function.
"""
function _core_msolve(
        I::Ideal{T} where T <: MPolyRingElem;     # input generators
        initial_hts::Int=17,                  # hash table size, default 2^17
        nr_thrds::Int=1,                      # number of threads
        max_nr_pairs::Int=0,                  # number of pairs maximally chosen
                                              # in symbolic preprocessing
        la_option::Int=2,                     # linear algebra option
        get_param::Int=1,                     # get rational parametrization
        info_level::Int=0,                    # info level for print outs
        precision::Int=32,                    # precision of the solution set
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing, # worker pool for parallel computation
        )

    F = I.gens
    if (is_zero(F))
        error("Dimension of ideal is greater than zero, no solutions provided.")
    end
    R = first(F).parent
    K = base_ring(R)
    nr_vars     = nvars(R)
    nr_gens     = length(F)
    field_char  = Int(characteristic(R))

    variable_names = map(string, symbols(R))

    # ZZ has characteristic 0 too; the characteristic of a prime field is
    # checked by _core_msolve_array
    if K isa ZZRing || (field_char > 0 && degree(K) != 1)
        error("At the moment we only support the rationals and prime fields as ground field.")
    end
    # convert Singular ideal to flattened arrays of ints
    lens, cfs, exps, nr_gens = _convert_to_msolve(F)

    run_core_array = () -> _core_msolve_array(lens, cfs, exps, variable_names, field_char;
        initial_hts, nr_thrds, max_nr_pairs, la_option, get_param, info_level, precision)

    jl_len, jl_vnames, jl_cf_lf, jl_cf, jl_sols_num, jl_sols_den = if isnothing(worker_pool)
        run_core_array()
    else
        remotecall_fetch(run_core_array, worker_pool)
    end

    # convert to julia array, also give memory management to julia
    jl_ld = Int32(length(jl_len))
    jl_rp_nr_vars = Int32(length(jl_vnames))
    jl_nb_sols = length(jl_sols_num) ÷ (2 * nr_vars)

    I.dim = 0

    # get rational parametrization
    nterms  = 0

    if jl_ld == 0
        I.dim = -1
        C,x = polynomial_ring(K,"x")
        I.rat_param = RationalParametrization(Symbol[], ZZRingElem[], C(-1), C(-1), elem_type(C)[])
        I.real_sols = QQFieldElem[]
        I.inter_sols = Vector{QQFieldElem}[]
        return I.rat_param, I.real_sols
    end
    [nterms += jl_len[i] for i=1:jl_ld]

    vsymbols  = [Symbol(jl_vnames[i]) for i in 1:jl_rp_nr_vars]
    #= get possible variable permutation, ignoring additional variables=#
    perm      = indexin(symbols(R), vsymbols)

    rat_param = _get_rational_parametrization(jl_ld, jl_len,
                                              jl_cf, jl_cf_lf, jl_rp_nr_vars, K)


    I.rat_param = RationalParametrization(vsymbols, rat_param[1],rat_param[2],
                                          rat_param[3], rat_param[4])
    if get_param == 2
        return rat_param, undef
    end

    if jl_nb_sols == 0
        I.real_sols = QQFieldElem[]
        I.inter_sols = Vector{QQFieldElem}[]
        return rat_param, Vector{QQFieldElem}[]
    end

    #= solutions are returned as intervals, i.e. a minimum and a maximum entry for
     = the numerator and denominator; we also sum up and divide by 2 =#

    inter_solutions = Vector{Vector{Vector{QQFieldElem}}}(undef, jl_nb_sols)
    solutions = Vector{Vector{QQFieldElem}}(undef, jl_nb_sols)

    len = 2*jl_nb_sols*nr_vars
    i = 1
    k = 1
    while i <= len
        j = 1
        inter_tmp = Vector{Vector{QQFieldElem}}(undef, nr_vars)
        tmp = Vector{QQFieldElem}(undef, nr_vars)
        while j <= nr_vars
            inter_tmp_coeff = Vector{QQFieldElem}(undef, 2)
            inter_tmp_coeff[1] = QQFieldElem(jl_sols_num[i]) >> Int64(jl_sols_den[i])
            inter_tmp_coeff[2] = QQFieldElem(jl_sols_num[i+1]) >> Int64(jl_sols_den[i+1])
            inter_tmp[perm[j]] = inter_tmp_coeff
            tmp[perm[j]] = sum(inter_tmp_coeff) >> 1
            i += 2
            j += 1
        end
        inter_solutions[k] = inter_tmp
        solutions[k] = tmp
        k += 1
    end
    I.inter_sols = inter_solutions
    I.real_sols = solutions

    return rat_param, solutions
end

@doc Markdown.doc"""
    rational_parametrization(I::Ideal{T} where T <: MPolyRingElem, <keyword arguments>)

Given an ideal `I` with a finite solution set over the complex numbers, return
the rational parametrization of the ideal with a given precision (default 32 bits).

**Note**: At the moment QQ and prime fields of characteristic `p` with
`2^15 <= p < 1515531528` are supported as ground fields. Over prime fields the
denominator of the parametrization is `1` and the coefficients of the linear
form are given as integers in `[0, p)`. If the dimension of the ideal is
greater than zero an ErrorException is thrown.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `precision::Int=32`: bit precision for the computed solutions.

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R,(x1,x2,x3) = polynomial_ring(QQ, ["x1","x2","x3"])
(Multivariate polynomial ring in 3 variables over QQ, QQMPolyRingElem[x1, x2, x3])

julia> I = Ideal([x1+2*x2+2*x3-1, x1^2+2*x2^2+2*x3^2-x1, 2*x1*x2+2*x2*x3-x2])
QQMPolyRingElem[x1 + 2*x2 + 2*x3 - 1, x1^2 - x1 + 2*x2^2 + 2*x3^2, 2*x1*x2 + 2*x2*x3 - x2]

julia> rational_parametrization(I)
AlgebraicSolving.RationalParametrization{Nemo.QQPolyRingElem}([:x1, :x2, :x3], ZZRingElem[], 84*x^4 - 40*x^3 + x^2 + x, 336*x^3 - 120*x^2 + 2*x + 1, Nemo.QQPolyRingElem[184*x^3 - 80*x^2 + 4*x + 1, 36*x^3 - 18*x^2 + 2*x])
```
"""
function rational_parametrization(
        I::Ideal{T} where T <: MPolyRingElem;     # input generators
        initial_hts::Int=17,                  # hash table size, default 2^17
        nr_thrds::Int=1,                      # number of threads
        max_nr_pairs::Int=0,                  # number of pairs maximally chosen
                                              # in symbolic preprocessing
        la_option::Int=2,                     # linear algebra option
        info_level::Int=0,                    # info level for print outs
        precision::Int=32                     # precision of the solution set
        )

    isdefined(I, :rat_param) ||
    _core_msolve(I,
                 initial_hts = initial_hts,
                 nr_thrds = nr_thrds,
                 max_nr_pairs = max_nr_pairs,
                 la_option = la_option,
                 info_level = info_level,
                 get_param = 2, # only rational parametrization, no solutions are computed
                 precision = precision)

    return I.rat_param
end


@doc Markdown.doc"""
    rational_solutions(I::Ideal{T} where T <: MPolyRingElem, <keyword arguments>)

Given an ideal `I` with a finite solution set over the complex numbers, return
the rational roots of the ideal.

**Note**: At the moment only QQ is supported as ground field.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `precision::Int=32`: bit precision for the computed solutions.

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R,(x1,x2,x3) = polynomial_ring(QQ, ["x1","x2","x3"])
(Multivariate polynomial ring in 3 variables over QQ, QQMPolyRingElem[x1, x2, x3])

julia> I = Ideal([x1+2*x2+2*x3-1, x1^2+2*x2^2+2*x3^2-x1, 2*x1*x2+2*x2*x3-x2])
QQMPolyRingElem[x1 + 2*x2 + 2*x3 - 1, x1^2 - x1 + 2*x2^2 + 2*x3^2, 2*x1*x2 + 2*x2*x3 - x2]

julia> rat_sols = rational_solutions(I)
2-element Vector{Vector{QQFieldElem}}:
 [1//3, 0, 1//3]
 [1, 0, 0]

julia> map(r->map(p->evaluate(p, r), I.gens), rat_sols)
2-element Vector{Vector{QQFieldElem}}:
 [0, 0, 0]
 [0, 0, 0]
```
"""
function rational_solutions(
        I::Ideal{T} where T <: MPolyRingElem;     # input generators
        initial_hts::Int=17,                  # hash table size, default 2^17
        nr_thrds::Int=1,                      # number of threads
        max_nr_pairs::Int=0,                  # number of pairs maximally chosen
                                              # in symbolic preprocessing
        la_option::Int=2,                     # linear algebra option
        info_level::Int=0,                    # info level for print outs
        precision::Int=32                     # precision of the solution set
        )
    if characteristic(parent(I)) != 0
        error("At the moment rational solutions are only supported over the rationals.")
    end
    isdefined(I, :rat_param) ||
    _core_msolve(I,
                 initial_hts = initial_hts,
                 nr_thrds = nr_thrds,
                 max_nr_pairs = max_nr_pairs,
                 la_option = la_option,
                 info_level = info_level,
                 get_param = 2, # only rational parametrization, no solutions are computed
                 precision = precision)
    param_t = I.rat_param

    # ge(t variable permutation
    R = parent(first(I.gens))
    perm = indexin(symbols(R), param_t.vars)
    nvars = length(param_t.vars)
    lpol = filter(l->degree(l) == 1, first.(collect(factor(param_t.elim))))
    nb = length(lpol)

    rat_elim = [-coeff(l, 0)// coeff(l, 1) for l in lpol]
    rat_den = map(l->evaluate(param_t.denom, l), rat_elim)
    rat_num = map(r->map(l->evaluate(l, r), param_t.param), rat_elim)

    rat_sols = Vector{Vector{QQFieldElem}}(undef, nb)

    if length(param_t.vars) == length(symbols(R))

      for i in 1:nb
        rat_sols[i] = Vector{QQFieldElem}(undef, nvars)
        for j in 1:(nvars-1)
           rat_sols[i][j] = rat_num[i][j] // rat_den[i]
        end
        rat_sols[i][nvars] = rat_elim[i]
      end

    else

      for i in 1:nb
        rat_sols[i] = Vector{QQFieldElem}(undef, nvars - 1)
        for j in 1:(nvars-1)
           rat_sols[i][j] = rat_num[i][j] // rat_den[i]
        end
      end

    end

    I.rat_sols = [r[perm] for r in rat_sols]

    return I.rat_sols
end


@doc Markdown.doc"""
    real_solutions(I::Ideal{T} where T <: MPolyRingElem, <keyword arguments>)

Given an ideal `I` with a finite solution set over the complex numbers, return
the real roots of the ideal with a given precision (default 32 bits).

If a rational parametrization of `I` is already known, e.g. from
`rational_parametrization(I)`, the real roots are computed from it, without a
Gröbner basis computation (see `real_solutions(rp::RationalParametrization{QQPolyRingElem})`).
The real roots are cached for the precision of the last call.

**Note**: At the moment only QQ is supported as ground field. If the dimension of the ideal
is greater than zero an ErrorException is thrown.

# Arguments
- `I::Ideal{T} where T <: MPolyRingElem`: input generators.
- `initial_hts::Int=17`: initial hash table size `log_2`.
- `nr_thrds::Int=1`: number of threads for parallel linear algebra.
- `max_nr_pairs::Int=0`: maximal number of pairs per matrix, only bounded by minimal degree if `0`.
- `la_option::Int=2`: linear algebra option: exact sparse-dense (`1`), exact sparse (`2`, default), probabilistic sparse-dense (`42`), probabilistic sparse(`44`).
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `precision::Int=32`: bit precision for the computed solutions.
- `interval::Bool=false`: return real solutions as intervals.

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R,(x1,x2,x3) = polynomial_ring(QQ, ["x1","x2","x3"])
(Multivariate polynomial ring in 3 variables over QQ, QQMPolyRingElem[x1, x2, x3])

julia> I = Ideal([x1+2*x2+2*x3-1, x1^2+2*x2^2+2*x3^2-x1, 2*x1*x2+2*x2*x3-x2])
QQMPolyRingElem[x1 + 2*x2 + 2*x3 - 1, x1^2 - x1 + 2*x2^2 + 2*x3^2, 2*x1*x2 + 2*x2*x3 - x2]

julia> real_solutions(I)
4-element Vector{Vector{QQFieldElem}}:
 [93060420424907679169//147573952589676412928, 46530210212453839585//147573952589676412928, -88883072821582797530965783211247430893//680564733841876926926749214863536422912]
 [1, 0, 0]
 [33431538937672103341//147573952589676412928, 16715769468836051671//147573952589676412928, 186106606227565215663358528191752634167//680564733841876926926749214863536422912]
 [12297829382473034411//36893488147419103232, 0, 12297829382473034411//36893488147419103232]

julia> real_solutions(I, interval=true)
4-element Vector{Vector{Vector{QQFieldElem}}}:
 [[1454069069139182487//2305843009213693952, 46530210212453839585//73786976294838206464], [1454069069139182487//4611686018427387904, 23265105106226919793//73786976294838206464], [-44441536410791398765482891605623715447//340282366920938463463374607431768211456, -22220768205395699382741445802811857723//170141183460469231731687303715884105728]]
 [[1, 1], [0, 0], [0, 0]]
 [[8357884734418025835//36893488147419103232, 16715769468836051671//73786976294838206464], [8357884734418025835//73786976294838206464, 2089471183604506459//18446744073709551616], [93053303113782607831679264095876317083//340282366920938463463374607431768211456, 23263325778445651957919816023969079271//85070591730234615865843651857942052864]]
 [[6148914691236517205//18446744073709551616, 3074457345618258603//9223372036854775808], [0, 0], [6148914691236517205//18446744073709551616, 3074457345618258603//9223372036854775808]]
```
"""
function real_solutions(
        I::Ideal{T} where T <: MPolyRingElem;     # input generators
        initial_hts::Int=17,                  # hash table size, default 2^17
        nr_thrds::Int=1,                      # number of threads
        max_nr_pairs::Int=0,                  # number of pairs maximally chosen
                                              # in symbolic preprocessing
        la_option::Int=2,                     # linear algebra option
        info_level::Int=0,                    # info level for print outs
        precision::Int=32,                    # precision of the solution set
        interval::Bool=false,                  # return real solutions as intervals
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing, # worker pool for parallel computation
        )

    if characteristic(parent(I)) != 0
        error("At the moment real solutions are only supported over the rationals.")
    end
    # solutions are cached for one precision
    if !(isdefined(I, :real_sols) && I.real_sols_prec == precision)
        # a curve parametrization is no help, _core_msolve raises the error
        if isdefined(I, :rat_param) && I.rat_param isa RationalParametrization
            # no Gröbner basis needed
            rp = I.rat_param
            inter_sols, sols = _core_real_solutions(rp,
                                                    precision = precision,
                                                    nr_thrds = nr_thrds,
                                                    info_level = info_level,
                                                    worker_pool = worker_pool)
            # from the order of rp.vars to the one of the ring
            perm = indexin(symbols(parent(I)), rp.vars)
            I.inter_sols = [s[perm] for s in inter_sols]
            I.real_sols = [s[perm] for s in sols]
        else
            _core_msolve(I,
                         initial_hts = initial_hts,
                         nr_thrds = nr_thrds,
                         max_nr_pairs = max_nr_pairs,
                         la_option = la_option,
                         info_level = info_level,
                         precision = precision,
                         worker_pool = worker_pool)
        end
        I.real_sols_prec = precision
    end

    if interval
        return I.inter_sols
    else
        return I.real_sols
    end
end

@doc Markdown.doc"""
    real_solutions(rp::RationalParametrization{QQPolyRingElem}, <keyword arguments>)

Given a rational parametrization `rp` of a finite set of points, e.g. computed by
`rational_parametrization`, return the real points with a given precision (default
32 bits).

**Note**: Only parametrizations over QQ are supported.

# Arguments
- `rp::RationalParametrization{QQPolyRingElem}`: rational parametrization, its eliminating polynomial must be square-free and coprime with its denominator.
- `nr_thrds::Int=1`: number of threads.
- `info_level::Int=0`: info level printout: off (`0`, default), summary (`1`), detailed (`2`).
- `precision::Int=32`: bit precision for the computed solutions.
- `interval::Bool=false`: return real solutions as intervals.
- `worker_pool::Union{Nothing,AbstractWorkerPool}=nothing`: if not `nothing`, isolate the real roots on a worker from this pool.

# Examples
```jldoctest
julia> using AlgebraicSolving

julia> R,(x1,x2,x3) = polynomial_ring(QQ, ["x1","x2","x3"])
(Multivariate polynomial ring in 3 variables over QQ, QQMPolyRingElem[x1, x2, x3])

julia> I = Ideal([x1+2*x2+2*x3-1, x1^2+2*x2^2+2*x3^2-x1, 2*x1*x2+2*x2*x3-x2])
QQMPolyRingElem[x1 + 2*x2 + 2*x3 - 1, x1^2 - x1 + 2*x2^2 + 2*x3^2, 2*x1*x2 + 2*x2*x3 - x2]

julia> rp = rational_parametrization(I);

julia> real_solutions(rp)
4-element Vector{Vector{QQFieldElem}}:
 [93060420424907679169//147573952589676412928, 46530210212453839585//147573952589676412928, -88883072821582797530965783211247430893//680564733841876926926749214863536422912]
 [1, 0, 0]
 [33431538937672103341//147573952589676412928, 16715769468836051671//147573952589676412928, 186106606227565215663358528191752634167//680564733841876926926749214863536422912]
 [12297829382473034411//36893488147419103232, 0, 12297829382473034411//36893488147419103232]
```
"""
function real_solutions(
        rp::RationalParametrization{QQPolyRingElem}; # rational parametrization
        nr_thrds::Int=1,                      # number of threads
        info_level::Int=0,                    # info level for print outs
        precision::Int=32,                    # precision of the solution set
        interval::Bool=false,                 # return real solutions as intervals
        worker_pool::Union{Nothing,AbstractWorkerPool}=nothing, # worker pool for parallel computation
        )

    inter_sols, sols = _core_real_solutions(rp,
                                            precision = precision,
                                            nr_thrds = nr_thrds,
                                            info_level = info_level,
                                            worker_pool = worker_pool)
    if interval
        return inter_sols
    else
        return sols
    end
end

# parametrizations over other fields, e.g. prime fields
function real_solutions(rp::RationalParametrization; kwargs...)
    error("At the moment real solutions are only supported over the rationals.")
end
