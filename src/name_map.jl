const GATE_NAME_MAP = Dict{Symbol, Matrix{ComplexF64}}()

for g in (:X, :Y, :Z, :H, :S, :T, :SX)
    GATE_NAME_MAP[g] = ComplexF64.(getfield(@__MODULE__, g))
end

GATE_NAME_MAP[:I] = ComplexF64.(I2)
GATE_NAME_MAP[:W] = ComplexF64.(cispi(1/4) * [1 0; 0 1])

function gate_from_name(s)
    return GATE_NAME_MAP[Symbol(s)]
end


"""
    compose(gates::AbstractString; map=gate_from_name)

Return the product of the single-qubit gates named by the characters in `gates`.

The gates are applied from right to left, as in the usual operator notation.
So `compose("XYZ") ≈ X * Y * Z`.

`map` is a function mapping a character to a 2x2 matrix representation of the gate.
The default `map` recognizes `I`, `X`, `Y`, `Z`, `H`, `S`, `T`, and `W`, where `W` is the global phase
`exp(im * π/4) * I2`. The default `map` does not recognize `SX`, which has more than one character.

# Examples
```julia
julia> compose("HZH") ≈ X
true
```
"""
function compose(gates::AbstractString; map=gate_from_name)
    c = complex(float([1 0; 0 1]))
    for g in Iterators.reverse(gates)
        c = map(g) * c
    end
    return c
end
