const GATE_NAME_MAP = Dict{Symbol, Matrix{ComplexF64}}()

for g in (:X, :Y, :Z, :H, :S, :T, :SX)
    GATE_NAME_MAP[g] = ComplexF64.(getfield(@__MODULE__, g))
end

GATE_NAME_MAP[:W] = ComplexF64.(cispi(1/4) * [1 0; 0 1])

function gate_from_name(s)
    return GATE_NAME_MAP[Symbol(s)]
end


"""
    compose(gates::AbstractString; map=gate_from_name)

Compose the gates in `gates` from right to left.

`map` is a function mapping a character (or Symbol) to
a dense matrix representation of the gate.

### Examples:
```julia
compose("XYZ")
```
"""
function compose(gates::AbstractString; map=gate_from_name)
    c = complex(float([1 0; 0 1]))
    for g in Iterators.reverse(gates)
        c = map(g) * c
    end
    return c
end
