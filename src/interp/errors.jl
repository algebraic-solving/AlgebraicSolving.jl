@doc Markdown.doc"""
    UnluckyPointError(msg::String)

Exception thrown by a black box function to signal that it cannot be evaluated
meaningfully at the given point, e.g. because the point lies on a proper
algebraic subset of the parameter space where the specialized object has a
different structure than at a generic point.

The interpolation routines (`thiele`, `cuyt_lee`) treat such a point as unlucky:
they skip it and evaluate the black box function elsewhere, within their retry
limits. Any other exception thrown by a black box function is propagated.
"""
struct UnluckyPointError <: Exception
    msg::String
end

Base.show(io::IO, e::UnluckyPointError) = print(io, "UnluckyPointError: ", e.msg)

@doc Markdown.doc"""
    ThieleError(msg::String)

Thrown by `thiele` when it runs out of retries, fails to compute the
interpolating formula, or fails verification.
"""
struct ThieleError <: Exception
    msg::String
end

Base.show(io::IO, e::ThieleError) = print(io, "ThieleError: ", e.msg)

@doc Markdown.doc"""
    ThieleDivideError()

Internal exception thrown while computing a reciprocal difference in `thiele`
when its denominator vanishes. It is handled within `thiele`.
"""
struct ThieleDivideError <: Exception end

@doc Markdown.doc"""
    CuytLeeError(msg::String)

Thrown by `_estimate_total_degree` or `cuyt_lee_shifted` when their retry
limits are reached, and by `cuyt_lee` when interpolation fails after all
allowed shifts.
"""
struct CuytLeeError <: Exception
    msg::String
end

Base.show(io::IO, e::CuytLeeError) = print(io, "CuytLeeError: ", e.msg)
