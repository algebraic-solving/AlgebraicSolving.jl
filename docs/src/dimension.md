```@meta
CurrentModule = AlgebraicSolving
DocTestSetup = quote
  using AlgebraicSolving
end
```

```@setup algebraicsolving
using AlgebraicSolving
```

```@contents
Pages = ["dimension.md"]
```

# Krull dimension of an ideal

## Introduction

AlgebraicSolving allows to compute the Krull dimension for the ideal
spanned by given input generators over prime fields of characteristic
smaller $2^{52}$, the finite fields with $16$ and $256$ elements and
over the rationals.

The underlying engine is provided by msolve.

## Functionality

```@docs
    dimension(I::Ideal{T}) where T <: MPolyRingElem
```

