[![Build Status](https://github.com/jlapeyre/QMatrices.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/jlapeyre/QMatrices.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/jlapeyre/QMatrices.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/jlapeyre/QMatrices.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

# QMatrices

Plain-data matrices and other objects for quantum information and computation.

This is a collection of matrices and tools for generating them. I add things here
when I need them. Everything is a plain `Matrix` or `Vector`; there are no special types.

## Installation

QMatrices is registered in [LapeyreRegistry](https://github.com/jlapeyre/LapeyreRegistry), not in the General registry.

```julia
julia> using Pkg

julia> Pkg.Registry.add(url="https://github.com/jlapeyre/LapeyreRegistry")

julia> Pkg.add("QMatrices")
```

## Example

```julia
julia> using QMatrices

julia> CX * (H ⊗ I2) * ket(0, 0) ≈ b00
true

julia> RXpi(1)
2×2 Matrix{ComplexF64}:
 0.0+0.0im  0.0-1.0im
 0.0-1.0im  0.0+0.0im

julia> compose("HZH") ≈ X
true
```

## Conventions

- Multi-qubit states and operators are ordered with the first qubit most significant.
  So `ket(0, 1) == ket("01") == z0 ⊗ z1`.
- In controlled gates, such as `CX` and `control(A)`, the control qubits come first.
- Rotations are `RX(θ) = exp(-im * θ/2 * X)`, etc. Functions with the suffix `pi` take angles
  in units of `π`, for example `RXpi(z) ≈ RX(π * z)`. These are more accurate for some angles,
  for example integer and half-integer multiples of `π`.
- The constants, such as `X` and `CX`, are ordinary mutable arrays. Don't modify them.
  Use `copy(X)` if you need a matrix to modify.

## Contents

See the docstrings for details. Type `?QMatrices` at the REPL for a summary.

- **States**: `z0, z1, plus, minus, iplus, iminus`; Bell states `b00, b01, b10, b11`, `bell(a, b)`
- **Single-qubit gates**: `I2, X, Y, Z, H, S, T, SX`, and inverses `Sdg, Tdg, SXdg`
- **Multi-qubit gates**: `SWAP, iSWAP, ECR`, controlled gates `CX, CY, CZ, CH, CCX, CCY, CCZ, CCH, CSWAP`,
  and `AB = A ⊗ B` for all `A, B` in `I, X, Y, Z, H` (for example `XZ`, `IH`)
- **Parametric gates**: `RX, RY, RZ, RXX, RYY, RZZ, RXZ, RZX, RXXYY, R, Rphi, U, Ualt, U2`.
  Each has a `pi` variant, such as `RXpi` and `Upi`, which takes angles in units of `π`.
- **Other matrices**: spin-1 matrices `S1x, S1y, S1z`; `magic_basis`; `comp_to_bell, bell_to_comp`; `bell_proj`
- **Construction**: `ket, zeroket, oneket, ketbra, proj, E, control, swap, compose, bell_diag, ⊗`
- **Random matrices**: `random_unitary, random_unitary!, random_special_unitary, random_unitary_hermitian, random_normal, random_orthogonal`.
  Each accepts an optional element type, for example `random_unitary(Float32, 4)`.
