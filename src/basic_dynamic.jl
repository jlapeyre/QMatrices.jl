const z0 = [1, 0]
const z1 = [0, 1]
const plus = (z0 + z1) / sqrt(2)
const minus = (z0 - z1) / sqrt(2)
const iplus = (z0 + im * z1) / sqrt(2)
const iminus = (z0 - im * z1) / sqrt(2)

"""
    z0, z1, plus, minus, iplus, iminus

The states |0⟩, |1⟩, |+⟩, |-⟩, |+i⟩, |-i⟩. These are eigenstates of the Pauli Z, X, and Y operators.

- `z0` is the `+1` eigenvector of the Pauli [`Z`](@ref) operator.
- `z1` is the `-1` eigenvector of the Pauli [`Z`](@ref) operator.
- `plus` is the `+1` eigenvector of the Pauli [`X`](@ref) operator.
- `minus` is the `-1` eigenvector of the Pauli [`X`](@ref) operator.
- `iplus` is the `+1` eigenvector of the Pauli [`Y`](@ref) operator.
- `iminus` is the `-1` eigenvector of the Pauli [`Y`](@ref) operator.

# Examples

```jldoctest
julia> X * (0.1 * plus + 0.2 * minus) == (0.1 * plus - 0.2 * minus)
true

julia> Y * (0.1 * iplus + 0.2 * iminus) == (0.1 * iplus - 0.2 * iminus)
true

julia> Z * (0.1 * z0 + 0.2 * z1) == (0.1 * z0 - 0.2 * z1)
true
```
"""
z0, z1, plus, minus, iplus, iminus

####
#### Single qubit gates
####

"""
    I2

The single-qubit identity operator, the 2x2 identity matrix.
"""
const I2 = [1 0; 0 1]

"""
    X

The Pauli `X` gate.
"""
const X = [0 1; 1 0]

"""
    Y

The Pauli `Y` gate.
"""
const Y = [0 -im; im 0]

"""
    Z

The Pauli `Z` gate.
"""
const Z = [1 0; 0 -1]

"""
    H

The single-qubit Hadamard gate.
"""
const H = (1/sqrt(2)) * [1 1; 1 -1]

"""
    S

The phase gate, `[1 0; 0 im]`. `S ≈ T^2`.
"""
const S = [1 0; 0 im]

"""
    T

The π/8 gate, `[1 0; 0 exp(im*π/4)]`.
"""
const T = [1 0; 0 1/sqrt(2) * (1 + im)]
# Following slightly less accurate.
# Or better said; above T^2 - S is smaller than for the following
# const T = [1 0; 0 (cospi(1/4) + im * sinpi(1/4))]

"""
    SX

The square root of the `X` (or `NOT`) gate.
"""
const SX = (1/2 * [1+im 1-im; 1-im 1+im])::Matrix{ComplexF64}

"""
    SWAP

The 2-qubit `SWAP` gate.
"""
const SWAP = [1 0 0 0
              0 0 1 0
              0 1 0 0
              0 0 0 1]

"""
    iSWAP

The 2-qubit `iSWAP` gate.
"""
const iSWAP = [1 0  0  0
               0 0  im 0
               0 im 0  0
               0 0  0  1]

"""
    ECR

The echoed cross-resonance gate, `(I2 ⊗ X - X ⊗ Y) / √2`.

This is the same matrix as Qiskit's `ECRGate`. Qiskit orders qubits with the first qubit least significant,
but here the first qubit is most significant. So the qubit that plays the role of control,
on which the `Z` in the cross-resonance interaction acts, is the second qubit here.
That is, `ECR ≈ RXZ(-π/4) * (I2 ⊗ X) * RXZ(π/4)`.
"""
const ECR = (1/sqrt(2)) * (kron(I2, X) - kron(X, Y))

"""
    magic_basis

The 4x4 unitary matrix whose columns are the magic basis vectors
`b00`, `im * b01`, `b11`, and `im * b10`, in that order.
"""
const magic_basis = (1 / sqrt(2)) *
    [1  0    0   im
     0  im   1    0
     0  im  -1    0
     1  0    0  -im]


let oneqs = (:I2, :X, :Y, :Z, :H)
    for a in oneqs, b in oneqs
        as = a === :I2 ? :I : a
        bs = b === :I2 ? :I : b
        name = Symbol(as, bs)
        dstr = """
                   $name

               The two-qubit gate `$as ⊗ $bs`, that is, `kron($a, $b)`.
               """
        @eval const $name = kron($a, $b)
        @eval export $name
        @eval @doc $dstr $name
    end
end
