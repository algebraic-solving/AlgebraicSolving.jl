@testset "Interfaces -> Nemo" begin
    R, (x,y,z) = polynomial_ring(QQ,["x","y","z"], internal_ordering=:degrevlex)
    F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
    cmp = (Int32[2, 2, 2], BigInt[1, 1, -2, 1, 1, 1, -1, 1, 1, 1, -3, 1], Int32[2, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 2, 0, 2, 0], 3)
    @test AlgebraicSolving._convert_to_msolve(F) == cmp
    # issue #54
    R, (x1, x2) = polynomial_ring(GF(17), ["x1", "x2"])
    I = Ideal([x1, R(0)])
    cmp = (Int32[1], BigInt[1], Int32[1, 0], 1) 
    @test AlgebraicSolving._convert_to_msolve(I.gens) == cmp
    for _GF in [GF, AlgebraicSolving.Nemo.Native.GF]
        R, (x,y,z) = polynomial_ring(_GF(4503599627370517),["x","y","z"], internal_ordering=:degrevlex)
        F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
        # prime is bigger than 2^52, should throw an error
        @test_throws ErrorException AlgebraicSolving._convert_to_msolve(F)
        # primes between 2^31 and 2^52 are supported, coefficients are Int64
        R, (x,y,z) = polynomial_ring(_GF(2147483659),["x","y","z"], internal_ordering=:degrevlex)
        F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
        res = AlgebraicSolving._convert_to_msolve(F)
        @test res[2] isa Vector{Int64}
        @test AlgebraicSolving._convert_finite_field_array_to_abstract_algebra(Int32(3), res[1], res[2], res[3], R) == F
        R, (x,y,z) = polynomial_ring(_GF(101),["x","y","z"], internal_ordering=:degrevlex)
        F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
        res = AlgebraicSolving._convert_to_msolve(F)
        @test AlgebraicSolving._convert_finite_field_array_to_abstract_algebra(Int32(3), res[1], res[2], res[3], R) == F
    end
    R, (x,y,z) = polynomial_ring(QQ,["x","y","z"], internal_ordering=:degrevlex)
    F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
    res = AlgebraicSolving._convert_to_msolve(F)
    res_qq =AlgebraicSolving.QQFieldElem[res[2][i] for i in 1:2:length(res[2])]
    @test AlgebraicSolving._convert_rational_array_to_abstract_algebra(Int32(3), res[1], res_qq, res[3], R) == F
    # ZZ: as over QQ, with all denominators 1
    R, (x,y,z) = polynomial_ring(ZZ,["x","y","z"], internal_ordering=:degrevlex)
    F = [x^2+1-3, x*y-z, x*z^2-3*y^2]
    cmp = (Int32[2, 2, 2], BigInt[1, 1, -2, 1, 1, 1, -1, 1, 1, 1, -3, 1], Int32[2, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 2, 0, 2, 0], 3)
    @test AlgebraicSolving._convert_to_msolve(F) == cmp
    res = AlgebraicSolving._convert_to_msolve(F)
    res_zz = AlgebraicSolving.ZZRingElem[res[2][i] for i in 1:2:length(res[2])]
    @test AlgebraicSolving._convert_rational_array_to_abstract_algebra(Int32(3), res[1], res_zz, res[3], R) == F
    # eliminate = 1 removes the elements whose leading monomial involves x
    F = [y^2-z, x*y-z, z^3-3*y]
    res = AlgebraicSolving._convert_to_msolve(F)
    res_zz = AlgebraicSolving.ZZRingElem[res[2][i] for i in 1:2:length(res[2])]
    @test AlgebraicSolving._convert_rational_array_to_abstract_algebra(Int32(3), res[1], res_zz, res[3], R, false, 1) == [y^2-z, z^3-3*y]
    # GF(16) and GF(256): bit i of msolve's byte is the coefficient of r^i,
    # r a root of msolve's modulus; Nemo's GF(256) and the second GF(16)
    # below are not defined by msolve's modulus
    _, X = polynomial_ring(GF(2), "X")
    for (K, a) in [finite_field(2, 4, "a"), finite_field(X^4 + X^3 + 1, "a"),
                   finite_field(2, 8, "a"), AlgebraicSolving.Nemo.Native.finite_field(2, 8, "a")]
        R, (x,y,z) = polynomial_ring(K, ["x","y","z"], internal_ordering=:degrevlex)
        r = AlgebraicSolving._msolve_modulus_root(K)
        F = [x^2 + r*y + r^2 + 1, x*y + (r^3 + r)*z, x*z^2 + a*y^2 + 1]
        res = AlgebraicSolving._convert_to_msolve(F, r)
        @test res[2][1:5] == [1, 2, 5, 1, 10]
        @test AlgebraicSolving._convert_finite_field_array_to_abstract_algebra(Int32(3), res[1], res[2], res[3], R, 0, r) == F
        # a root is needed, and 1 is not a root of msolve's modulus
        @test_throws ErrorException AlgebraicSolving._convert_to_msolve(F)
        @test_throws ErrorException AlgebraicSolving._convert_to_msolve(F, one(K))
        @test_throws ErrorException AlgebraicSolving._convert_finite_field_array_to_abstract_algebra(Int32(3), res[1], res[2], res[3], R)
    end
    # no root over prime fields
    @test iszero(AlgebraicSolving._msolve_modulus_root(GF(2)))
    @test iszero(AlgebraicSolving._msolve_modulus_root(GF(101)))
end

# an object only reachable from holder, whose finalizer sets flag
function _finalizable_in!(holder::Ref{Any}, flag::Ref{Bool})
    holder[] = finalizer(_ -> (flag[] = true), Ref(0))
    return nothing
end

@testset "Interfaces -> no finalizers during msolve calls" begin
    # finalizers of Nemo's integers re-enter FLINT, so they must not run
    # during a call into msolve, see @_no_finalizers
    holder, flag = Ref{Any}(nothing), Ref(false)
    _finalizable_in!(holder, flag)
    AlgebraicSolving.@_no_finalizers begin
        holder[] = nothing
        GC.gc()
        @test !flag[]
    end
    # run once the call returns
    @test flag[]
    # finalizers are enabled again when the call throws
    @test_throws ErrorException AlgebraicSolving.@_no_finalizers error("msolve failed")
    flag[] = false
    _finalizable_in!(holder, flag)
    holder[] = nothing
    GC.gc()
    @test flag[]
    # the value of the call is returned
    @test AlgebraicSolving.@_no_finalizers(1 + 1) == 2
end
