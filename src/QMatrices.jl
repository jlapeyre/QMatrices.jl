"""
    module QMatrices

Plain-data matrices and vectors for quantum information.
Everything is a plain `Matrix` or `Vector`. The first qubit is the most significant.

- States: `z0, z1, plus, minus, iplus, iminus`; Bell states `b00, b01, b10, b11`, `bell`
- Single-qubit gates: `I2` (the 2x2 identity), `X, Y, Z` (Pauli), `H` (Hadamard), `S, T, SX`, and their inverses `Sdg, Tdg, SXdg`
- Multi-qubit gates: `SWAP, iSWAP, ECR`; controlled gates `CX, CY, CZ, CH, CCX, CCY, CCZ, CCH, CSWAP`;
  `AB = A ⊗ B` for all `A, B` in `I, X, Y, Z, H`, for example `XZ` and `IH`
- Parametric gates: `RX, RY, RZ, RXX, RYY, RZZ, RXZ, RZX, RXXYY, R, Rphi, U, Ualt, U2`, and `pi` variants
  `RXpi`, etc., which take angles in units of `π`
- Other matrices: spin-1 matrices `S1x, S1y, S1z`; `magic_basis`; `comp_to_bell, bell_to_comp`; `bell_proj`
- Construction: `ket, zeroket, oneket, ketbra, proj, E, control, swap, compose, bell_diag, ⊗`
- Random matrices: `random_unitary, random_unitary!, random_special_unitary, random_unitary_hermitian,
  random_normal, random_orthogonal`
"""
module QMatrices

export z0, z1, plus, minus, iplus, iminus

export I2, H, CH, CCH, S, T, Sdg, Tdg, SXdg,
    X, CX, CCX, Y, CY, CCY, Z, CZ, CCZ,
    SWAP, CSWAP, iSWAP, ECR,
    Rphi, Rphipi,
    S1x, S1y, S1z,
    SX,
    RX, RXpi,
    RY, RYpi,
    RZ, RZpi,
    RXX, RXXpi,
    RYY, RYYpi,
    RXZ, RXZpi,
    RZX, RZXpi,
    RZZ, RZZpi,
    RXXYY, RXXYYpi,
    U, Upi, Ualt, Ualtpi, U2, U2pi,
    R, Rpi,
    magic_basis,
    random_unitary,
    random_unitary!,
    random_special_unitary,
    random_unitary_hermitian,
    random_normal,
    random_orthogonal

include("basic_dynamic.jl")
include("spin.jl")
include("linalg.jl")
include("construction.jl")
include("parametric.jl")
include("constructed.jl")
include("random.jl")

export compose
include("name_map.jl")

# For compiling workflows for statically-compiled-like latency
using PrecompileTools: @setup_workload, @compile_workload
include("precompile.jl")

end # module QMatrices
