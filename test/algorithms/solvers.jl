using Distributed

@testset "Algorithms -> Solvers" begin
    R, (x1,x2,x3,x4) = polynomial_ring(QQ,["x1","x2","x3","x4"], internal_ordering=:degrevlex)
    I = AlgebraicSolving.Ideal([x1 + 2*x2 + 2*x3 + 2*x4 - 1,
         x1^2 + 2*x2^2 + 2*x3^2 + 2*x4^2 - x1,
         2*x1*x2 + 2*x2*x3 + 2*x3*x4 - x2,
         x2^2 + 2*x1*x3 + 2*x2*x4 - x3])
    sols = Vector{QQFieldElem}[
        [83537951869277750319//147573952589676412928, 22017083392995295723//147573952589676412928, 37710984632032322317//147573952589676412928, -127790131619565468045599976360401525075//680564733841876926926749214863536422912],
        [64933643507888813299//147573952589676412928, 45328674785914186443//147573952589676412928, 15607459122423412639//147573952589676412928, -90462737786600685789494371169813555473//680564733841876926926749214863536422912],
        [1, 0, 0, 0],
        [110131198773579672771//147573952589676412928, 34454754263560045229//147573952589676412928, -27243324204952071779//147573952589676412928, 53080260958406640315522533723536619277//680564733841876926926749214863536422912],
        [27683887977416604273//147573952589676412928, 11562973054132213995//147573952589676412928, 10860662328301750493//147573952589676412928, 173036901584872969824917106640727034755//680564733841876926926749214863536422912],
        [12297829382473034411//36893488147419103232, 0, 0, 12297829382473034411//36893488147419103232]]

    inter_sols = Vector{Vector{QQFieldElem}}[
        [[41768975934638875159//73786976294838206464, 5221121991829859395//9223372036854775808], [11008541696497647861//73786976294838206464, 5504270848248823931//36893488147419103232], [9427746158008080579//36893488147419103232, 18855492316016161159//73786976294838206464], [-31947532904891367011399994090100381269//170141183460469231731687303715884105728, -63895065809782734022799988180200762537//340282366920938463463374607431768211456]],
        [[32466821753944406649//73786976294838206464, 16233410876972203325//36893488147419103232], [22664337392957093221//73786976294838206464, 11332168696478546611//36893488147419103232], [7803729561211706319//73786976294838206464, 487733097575731645//4611686018427387904], [-45231368893300342894747185584906777737//340282366920938463463374607431768211456, -5653921111662542861843398198113347217//42535295865117307932921825928971026432]],
        [[1, 1], [0, 0], [0, 0], [0, 0]],
        [[55065599386789836385//73786976294838206464, 27532799693394918193//36893488147419103232], [8613688565890011307//36893488147419103232, 17227377131780022615//73786976294838206464], [-6810831051238017945//36893488147419103232, -13621662102476035889//73786976294838206464], [13270065239601660078880633430884154819//170141183460469231731687303715884105728, 26540130479203320157761266861768309639//340282366920938463463374607431768211456]],
        [[1730242998588537767//9223372036854775808, 13841943988708302137//73786976294838206464], [5781486527066106997//73786976294838206464, 2890743263533053499//36893488147419103232], [2715165582075437623//36893488147419103232, 5430331164150875247//73786976294838206464], [86518450792436484912458553320363517377//340282366920938463463374607431768211456, 43259225396218242456229276660181758689//170141183460469231731687303715884105728]],
        [[6148914691236517205//18446744073709551616, 3074457345618258603//9223372036854775808], [0, 0], [0, 0], [6148914691236517205//18446744073709551616, 3074457345618258603//9223372036854775808]]]

    rat_sols = Vector{QQFieldElem}[[1, 0, 0, 0], [1//3, 0, 0, 1//3]]

    @test issetequal(sols, real_solutions(I))
    @test issetequal(inter_sols, real_solutions(I, interval=true))
    @test issetequal(rat_sols, rational_solutions(I))
    @test issetequal(I.real_sols, real_solutions(I))
    @test iszero(I.dim)

    C, x = polynomial_ring(QQ, "x")
    elim  = 128304*x^8 - 93312*x^7 + 15552*x^6 + 3144*x^5 - 1120*x^4 + 36*x^3 + 15*x^2 - x
    denom = 1026432*x^7 - 653184*x^6 + 93312*x^5 + 15720*x^4 - 4480*x^3 + 108*x^2 + 30*x - 1
    p1    = -3872448*x^7 + 2607552*x^6 - 408528*x^5 - 63088*x^4 + 20224*x^3 - 540*x^2 - 172*x + 7
    p2    = -303264*x^7 + 314928*x^6 - 113544*x^5 + 9840*x^4 + 3000*x^3 - 564*x^2 + 12*x
    p3    = -699840*x^7 + 449712*x^6 - 74808*x^5 - 1956*x^4 + 1308*x^3 - 174*x^2 + 18*x
    p1   *= -1//7
    p2   *= -1//7
    p3   *= -1//7

    param = rational_parametrization(I)

    @test param.vars == [:x1, :x2, :x3, :x4]
    @test param.cfs_lf == ZZRingElem[]
    @test param.elim == elim
    @test param.denom == denom
    @test param.param[1] == p1
    @test param.param[2] == p2
    @test param.param[3] == p3
    @test I.rat_param.elim == elim
    @test I.rat_param.denom == denom
    @test I.rat_param.param[1] == p1
    @test I.rat_param.param[2] == p2
    @test I.rat_param.param[3] == p3
    # the same real solutions from the parametrization
    @test issetequal(sols, real_solutions(param))
    @test issetequal(inter_sols, real_solutions(param, interval=true))

    I = AlgebraicSolving.Ideal([x1^2-x2, x1*x3-x4, x2*x4-12, x4^3-x3^2])
    real_solutions(I)
    @test I.rat_param.vars == Symbol[]
    @test I.dim == -1

    I = AlgebraicSolving.Ideal([x1^2-x2, x1*x3, x2-12])
	@test_throws ErrorException real_solutions(I)
    @test_throws ErrorException real_solutions(I, interval=true)
	@test_throws ErrorException rational_solutions(I)
    @test isnothing(I.dim)

    R, (x, y) = polynomial_ring(QQ,["x","y"])
    # issue 54
    I = AlgebraicSolving.Ideal([R(0)])
	@test_throws ErrorException real_solutions(I)
    I = AlgebraicSolving.Ideal([x-1,y+2,R(0)])
    @test issetequal(real_solutions(I), Vector{QQFieldElem}[[1, -2]])

    # check variable permutation
    I = AlgebraicSolving.Ideal([x^2-1, y])
    sols = Vector{QQFieldElem}[
        [-1, 0],
        [1, 0]
            ]
    @test issetequal(sols, real_solutions(I))
    # the same from the cached parametrization, in the order [y, x]
    I = AlgebraicSolving.Ideal([x^2-1, y])
    @test rational_parametrization(I).vars == [:y, :x]
    @test issetequal(sols, real_solutions(I))

    I = AlgebraicSolving.Ideal([x^2-1, y^2])
    @test issetequal(sols, real_solutions(I))

    # issue 5741 from Oscar
    R, (x,y,z) = polynomial_ring(QQ, ["x","y","z"])
    I = AlgebraicSolving.Ideal([(x-1)*x, y-2, z-3])
    rat_sols = Vector{QQFieldElem}[[1, 2, 3], [0, 2, 3]]
    @test issetequal(rat_sols, rational_solutions(I))

    # not over ZZ
    R, (x,y) = polynomial_ring(ZZ,["x","y"])
    @test_throws ErrorException real_solutions(AlgebraicSolving.Ideal([x-1, y+2]))
end

@testset "Algorithms -> Solvers over prime fields" begin
    K = GF(65521)
    R, (x,y) = polynomial_ring(K, ["x","y"])
    C, t = polynomial_ring(K, "x")

    rp = rational_parametrization(AlgebraicSolving.Ideal([x^2-1, y]))
    @test rp.vars == [:y, :x]
    @test rp.elim == t^2 - 1
    @test rp.denom == 1
    @test rp.param == [0]

    # msolve adds a variable A for a linear form
    rp = rational_parametrization(AlgebraicSolving.Ideal([x^2-1, y^2-1]))
    @test rp.vars == [:x, :y, :A]
    @test rp.cfs_lf == [1, 2, 1]
    @test rp.elim == t^4 - 10*t^2 + 9

    @test_throws ErrorException real_solutions(AlgebraicSolving.Ideal([x^2-1, y]))

    # characteristic too small
    R, (x,y) = polynomial_ring(GF(101), ["x","y"])
    @test_throws ErrorException rational_parametrization(AlgebraicSolving.Ideal([x^2-1, y]))
end

@testset "Algorithms -> Solvers (array interface)" begin
    # we represent [x+2*y+2*z-1, x^2-x+2*y^2+2*z^2, 2*x*y+2*y*z-y] in msolve format
    lens = Int32[4, 4, 3]
    cfs = BigInt[
        1, 1, 2, 1, 2, 1, -1, 1, # 1, 2, 2, -1
        1, 1, -1, 1, 2, 1, 2, 1, # 1, -1, 2, 2
        2, 1, 2, 1, -1, 1 # 2, 2, -1
    ]
    exps = Int32[
        1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, # x, y, z, 1
        2, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 2, # x^2, x, y^2, z^2
        1, 1, 0, 0, 1, 1, 0, 1, 0 # x * y, y * z, y
    ]
    variable_names = ["x", "y", "z"]
    field_char = 0

    # the expected parametrization is 84*x^4-40*x^3+x^2+x, 336*x^3-120*x^2+2*x+1, [184*x^3-80*x^2+4*x+1, 36*x^3-18*x^2+2*x]
    # we also represent it in msolve format
    res_len = Int32[5, 4, 5, 5]
    res_vnames = ["x", "y", "z"]
    res_cf_lf = BigInt[]
    res_cf = BigInt[
        0, 1, 1, -40, 84, # 84*x^4 - 40*x^3 + x^2 + x
        1, 2, -120, 336, # 336*x^3 - 120*x^2 + 2*x + 1
        -1, -4, 80, -184, 1, # (-184*x^3 + 80*x^2 - 4*x - 1) * (-1 // 1)
        0, -2, 18, -36, 1 # (-36*x^3 + 18*x^2 - 2*x) * (-1 // 1)
    ]
    res_sols_num = BigInt[]
    res_sols_den = Int32[]

    @test (res_len, res_vnames, res_cf_lf, res_cf, res_sols_num, res_sols_den) == AlgebraicSolving._core_msolve_array(
        lens, cfs, exps, variable_names, field_char; get_param=2)
end

@testset "Algorithms -> Solvers with workers" begin
    R, (x, y) = polynomial_ring(QQ, ["x", "y"])

    F1 = [x - 1, y + 2, R(0)]
    H1 = Vector{QQFieldElem}[
        [1, -2]
    ]

    F2 = [x^2 - 1, y]
    H2 = Vector{QQFieldElem}[
        [-1, 0],
        [1, 0]
    ]

    F3 = [x^2 - 1, y^2]
    H3 = H2

    nb_tests = 42
    F = [F1, F2, F3]
    G = Vector{Vector{Vector{QQFieldElem}}}(undef, nb_tests)
    H = [H1, H2, H3]

    nb_workers = 2
    worker_ids = addprocs(nb_workers; exeflags="--project=$(Base.active_project())")
    @everywhere worker_ids using AlgebraicSolving
    worker_pool = WorkerPool(worker_ids)

    Threads.@threads for i in 1:nb_tests
        G[i] = real_solutions(AlgebraicSolving.Ideal(F[i%3+1]), worker_pool=worker_pool)
    end
    for i in 1:nb_tests
        @test issetequal(G[i], H[i%3+1])
    end

    rmprocs(worker_ids)
end
