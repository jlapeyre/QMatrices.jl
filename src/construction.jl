import LinearAlgebra
import ILog2

export control
export swap, proj, ket, ketbra, zeroket, oneket
export ⊗

const ⊗ = kron

"""
    swap(G::AbstractMatrix)

Swap the first and second qubits in the two-qubit operator `G`.
"""
swap(G) = SWAP * G * SWAP

"""
    ket(b::Integer)
    ket(bs::Integer...)
    ket(s::AbstractString)

Return a computational-basis state as a vector.

- `ket(b)`: the single-qubit state `|b⟩`, where `b` is `0` or `1`. This returns `z0` or `z1`.
- `ket(bs...)`: the `length(bs)`-qubit state `|b1 b2 ...⟩`. Each bit must be `0` or `1`.
- `ket(s)`: the state labeled by the bitstring `s`, for example `ket("0110")`.

The first bit is the most significant. So `ket(0, 1) == ket("01") == kron(z0, z1)`.

`ket(0)` and `ket(1)` return the constants `z0` and `z1` themselves, not copies. Don't modify them.
"""
ket(b::Integer) = b == 0 ? z0 : b == 1 ? z1 : throw(DomainError(b))

function _ket(position::Integer, n_qubits::Integer)
    v = zeros(Int, 2^n_qubits)
    v[position] = 1
    return v
end

ket(b0::Integer, bs::Integer...) = _ket_from_int_args(b0, bs...)

function _ket_from_int_args(bs::Integer...)
    pos = 1
    n = length(bs)
    for (i, val) in enumerate(bs)
        (val == 0 || val == 1) || throw(DomainError(val, "each bit must be 0 or 1"))
        # Convert to `Int` first. Shifting a narrow type, such as `Int8`, may overflow.
        pos += Int(val) << (n-i)
    end
    return _ket(pos, length(bs))
end

# Example: ket("01101")
function ket(s::AbstractString)
    # Check each character, because `parse` also accepts a sign and surrounding whitespace.
    pos = 1
    n_qubits = length(s)
    n_qubits > 0 || throw(ArgumentError("ket: empty bitstring"))
    for (i, c) in enumerate(s)
        (c == '0' || c == '1') || throw(ArgumentError("ket: bitstring must contain only '0' and '1', got $(repr(s))"))
        pos += (c == '1') << (n_qubits - i)
    end
    return _ket(pos, n_qubits)
end

"""
    zeroket(n_qubits)

Return the `n_qubits`-qubit ket `|00…0⟩`.
"""
zeroket(n_qubits::Integer) = _ket(1, n_qubits)

"""
    oneket(n_qubits)

Return the `n_qubits`-qubit ket `|11…1⟩`.
"""
oneket(n_qubits::Integer) = _ket(2^n_qubits, n_qubits)

"""
    ketbra(ket::AbstractVector, bra::LinearAlgebra.Adjoint)

Return `ket * bra`. That is, the operator `|ket⟩⟨bra|`.
"""
ketbra(ket::AbstractVector, bra::LinearAlgebra.Adjoint) = ket * bra

"""
    ketbra(ket1::AbstractVector, ket2::AbstractVector)

Return `ket1 * ket2'`.
"""
ketbra(ket1::AbstractVector, ket2::AbstractVector) = ketbra(ket1, ket2')

"""
    ketbra(bits1::Tuple, bits2::Tuple)

Return `ketbra(ket(bits1...), ket(bits2...))`. For example, `ketbra((0, 1), (1, 1))` is `|01⟩⟨11|`.
"""
ketbra(ket1::Tuple, ket2::Tuple) = ketbra(ket(ket1...), ket(ket2...))

"""
    ketbra(s1::AbstractString, s2::AbstractString)

Return `ketbra(ket(s1), ket(s2))`. For example, `ketbra("01", "11")` is `|01⟩⟨11|`.
"""
ketbra(s1::AbstractString, s2::AbstractString) = ketbra(ket(s1), ket(s2))

"""
    ketbra(b0::Integer, b1::Integer)

Return `ketbra(ket(b0), ket(b1))`.
"""
ketbra(b0::Integer, b1::Integer) = ketbra(ket(b0), ket(b1))

# `ket2` is a materialized covector, that is, a 1xn matrix. This is 8 or so times slower
# than using the `Adjoint` wrapper (on Julia 1.2).
ketbra(ket1::AbstractVector, ket2::AbstractMatrix) = ket1 * ket2

"""
    proj(ket::AbstractVector)

Return `ketbra(ket, ket)`.
"""
proj(ket::AbstractVector) = ketbra(ket, ket)

"""
    proj(b::Integer)
    proj(bs::Integer...)
    proj(s::AbstractString)

Return the projector onto a computational-basis state, `proj(ket(b))`, `proj(ket(bs...))`, or
`proj(ket(s))`. For example, `proj(0, 1) == proj("01")` is `|01⟩⟨01|`. See [`ket`](@ref).
"""
proj(b0::Integer, bs::Integer...) = proj(ket(b0, bs...))
proj(s::AbstractString) = proj(ket(s))

"""
    control(A::AbstractMatrix, n_control_bits=1)

Return a controlled-`A` gate with `n_control_bits` control qubits.

The control qubits are the leading (most significant) qubits. `A` is applied
if all control qubits are `1`. The dimension of `A` must be a power of 2.
"""
function control(A::AbstractMatrix, n_control_bits=1)
    n_control_bits >= 0 || throw(DomainError(n_control_bits, "control: n_control_bits must be non-negative"))
    T = eltype(A)
    dA = checksquare(A)
    ispow2(dA) || throw(DimensionMismatch("control: dimension of A must be a power of 2, got $dA"))
    nqubits = ILog2.ilog2(dA) + n_control_bits
    d = 2^nqubits
    controlled_A = zeros(T, (d, d))
    @inbounds for i in 1:(d-dA)
        controlled_A[i, i] = one(T)
    end
    @inbounds controlled_A[d-dA+1:d, d-dA+1:d] .= A
    return controlled_A
end
