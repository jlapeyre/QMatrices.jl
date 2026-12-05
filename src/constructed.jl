export E
export b00, b01, b10, b11, plus, minus, iplus, iminus
export bell_proj, bell, bell_diag, comp_to_bell, bell_to_comp

"""
    E(n::Integer, m::Integer, a::Integer, b::Integer)
    E(n::Integer, a::Integer, b::Integer)

Return the `n`x`m` matrix with a `1` in position `(a, b)` and zeros
elsewhere. That is, a computational-basis element of the space of `n`x`m` matrices.
If `m` is omitted, it is equal to `n`. The element type is `Int8`.
"""
function E(n::Integer, m::Integer, a::Integer, b::Integer)
    (1 <= a <= n && 1 <= b <= m) || throw(ArgumentError("E: invalid indices, require 1 <= $a <= $n and 1 <= $b <= $m"))
    Em = zeros(Int8,  n, m)
    Em[a, b] = 1
    return Em
end
E(n::Integer, a::Integer, b::Integer) = E(n, n, a, b)

####
#### Bell States
####

"""
    b00, b01, b10, b11

The Bell states `bab = (|0b⟩ + (-1)^a |1b̄⟩) / √2`, where `b̄` is the complement of `b`.

- `b00 = (|00⟩ + |11⟩) / √2`
- `b01 = (|01⟩ + |10⟩) / √2`
- `b10 = (|00⟩ - |11⟩) / √2`
- `b11 = (|01⟩ - |10⟩) / √2`

See also [`bell`](@ref).
"""
const b00 = (ket(0, 0) + ket(1, 1)) / sqrt(2)
const b10 = (ket(0, 0) - ket(1, 1)) / sqrt(2)
const b01 = (ket(0, 1) + ket(1, 0)) / sqrt(2)
const b11 = (ket(0, 1) - ket(1, 0)) / sqrt(2)
@doc (@doc b00) b01
@doc (@doc b00) b10
@doc (@doc b00) b11

# indexable Bell states
const _bells = (b00, b01, b10, b11)

"""
    bell_proj

Tuple of the four projectors onto the Bell states `b00, b01, b10, b11`, in that order.
"""
const bell_proj = proj.(_bells)

"""
    bell(a, b)

Return the Bell state `bab`, for example `bell(0, 1) === b01`. `a` and `b` must be `0` or `1`.

This returns the constant itself, not a copy. Don't modify it.
"""
function bell(a, b)
    (a == 0 || a == 1) || throw(DomainError(a, "bell: a must be 0 or 1"))
    (b == 0 || b == 1) || throw(DomainError(b, "bell: b must be 0 or 1"))
    return _bells[2*a + b + 1]
end

"""
    bell_diag(c0, c1, c2, c3)

Return the Bell-diagonal operator `c0 * proj(b00) + c1 * proj(b01) + c2 * proj(b10) + c3 * proj(b11)`
in the computational basis.
"""
bell_diag(c0, c1, c2, c3) = sum((c0, c1, c2, c3) .* bell_proj)


"""
    comp_to_bell

Unitary transform from computational to Bell basis. Maps `ket(a, b)` to `bell(a, b)`.
"""
const comp_to_bell = sum(bell(a,b) * ket(a,b)' for a in (0,1) for b in (0,1))

"""
    bell_to_comp

Unitary transform from Bell to computational basis. The inverse of [`comp_to_bell`](@ref).
"""
const bell_to_comp = collect(comp_to_bell')


# Controlled X, Y, Z, H with one and two control qubits
for gate in (:X, :Y, :Z, :H)
    for n in 1:2
        cgate = Symbol(fill(:C, n)..., gate)
        gatestr = string(gate)
        cgatestr = string(cgate)
        expl = n == 2 ? "gate with two control qubits." : "gate."
        @eval begin
"""
    $($cgatestr)

The controlled-`$($gatestr)` $($expl) The control qubits are the leading (most significant) qubits.
See [`control`](@ref).
"""
        const $cgate = control($gate, $n)
        end
    end
end


"""
    CSWAP

The controlled-`SWAP` (Fredkin) gate. The control qubit is the first (most significant) qubit.
See [`control`](@ref).
"""
const CSWAP = control(SWAP)

