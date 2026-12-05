####
#### Parametric gates
####

# Performance note: building a small matrix with a literal like `[a b; c d]` is
# slow compared to allocating with `undef` and then setting elements one at a time
# using literal indices. For example, 10 times slower for RX and 20 times slower for RXX.
# So the functions below do the latter.

# Return the 2x2 matrix `[a b; c d]`, with the same element type as the literal.
@inline function _mat2x2(a, b, c, d)
    m = Matrix{promote_type(typeof(a), typeof(b), typeof(c), typeof(d))}(undef, 2, 2)
    @inbounds m[1, 1] = a
    @inbounds m[2, 1] = c
    @inbounds m[1, 2] = b
    @inbounds m[2, 2] = d
    return m
end

"""
    Rphi(ϕ)

The phase shift gate ``R_ϕ = [1 0; 0 e^{iϕ}]``.
This is equivalent to qiskit's `u1` (or `p`) gate.
"""
function Rphi(ϕ)
    return _mat2x2(1, 0, 0, cis(ϕ))
end

"""
    _exp_ipi(z)

Return `exp(im * pi * z)`, computed accurately with `cispi`.
"""
_exp_ipi(z) = cispi(z)

"""
    Rphipi(z)

Return the ``R_ϕ`` gate for ``ϕ = zπ``. This is more accurate
than `Rphi(π * z)` for some values of `z`, for example integers and half-integers.
"""
function Rphipi(z)
    return _mat2x2(1, 0, 0, _exp_ipi(z))
end

"""
    U2(ϕ, λ)

Qiskit's `u2` gate. `U2(ϕ, λ) ≈ U(π/2, ϕ, λ)`.
"""
function U2(ϕ, λ)
    m = _mat2x2(1, -cis(λ), cis(ϕ), cis(ϕ + λ))
    # Compute `sqrt(2)` in the element type, which may be, for example, `Complex{BigFloat}`.
    m ./= sqrt(real(eltype(m))(2))
    return m
end

"""
    U2pi(ϕ, λ)

Equal to `U2(π*ϕ, π*λ)`. That is, `ϕ` and `λ` are given as multiples of `π`.
This is more accurate than `U2` for some values, for example integers and half-integers.
"""
function U2pi(ϕ, λ)
    m = _mat2x2(1, -cispi(λ), cispi(ϕ), cispi(ϕ + λ))
    m ./= sqrt(real(eltype(m))(2))
    return m
end

# This does not appear any faster than computing each separately
# function RXalt(θ)
#     (s, c) = sincos(θ/2)
#     si = - im * s
#     return [c si; si c]
# end

"""
    RX(θ)

The rotation `exp(-im * θ/2 * X)`.
"""
function RX(θ)
    c = cos(θ/2)
    s = - im * sin(θ/2)
    return _mat2x2(c, s, s, c)
end

"""
    RXpi(z)

The rotation `RX(π * z)`. This is more accurate than `RX(π * z)` for some values of `z`, for
example integers and half-integers.
"""
function RXpi(z)
    c = cospi(z/2)
    s = -im * sinpi(z/2)
    return _mat2x2(c, s, s, c)
end

"""
    RY(θ)

The rotation `exp(-im * θ/2 * Y)`.
"""
function RY(θ)
    c = cos(θ/2)
    s = sin(θ/2)
    return _mat2x2(c, -s, s, c)
end

"""
    RYpi(z)

The rotation `RY(π * z)`, computed more accurately for some values of `z`.
"""
function RYpi(z)
    c = cospi(z/2)
    s = sinpi(z/2)
    return _mat2x2(c, -s, s, c)
end

"""
    RZ(θ)

The rotation `exp(-im * θ/2 * Z)`.
"""
function RZ(θ)
    return _mat2x2(cis(-θ/2), 0, 0, cis(θ/2))
end

"""
    RZpi(z)

The rotation `RZ(π * z)`, computed more accurately for some values of `z`.
"""
function RZpi(z)
    return _mat2x2(_exp_ipi(-z/2), 0, 0, _exp_ipi(z/2))
end

"""
    Ualt(θ, ϕ, λ)

Matrix from SU(2). This is [`U(θ, ϕ, λ)`](@ref U) times the global phase `exp(-im * (ϕ + λ)/2)`,
so that the determinant is `1`.
"""
function Ualt(θ, ϕ, λ)
    c = cos(θ/2)
    s = sin(θ/2)
    fpl =  (ϕ + λ) / 2
    cfpl = cos(fpl)
    sfpl = sin(fpl)
    fml =  (ϕ - λ) / 2
    cfml = cos(fml)
    sfml = sin(fml)
    f00 = complex(cfpl, -sfpl) * c
    f01 = complex(-cfml, sfml) * s
    f10 = complex(cfml, sfml) * s
    f11 = complex(cfpl, sfpl) * c
    return _mat2x2(f00, f01, f10, f11)
end

"""
    U(θ, ϕ, λ)

Matrix from U(2). This is
the same as Qiskit's `U` or `u3` gate. See also [`Ualt`](@ref).

```
U(θ, ϕ, λ) = [cos(θ/2)            -exp(iλ) sin(θ/2)
              exp(iϕ) sin(θ/2)    exp(i(ϕ+λ)) cos(θ/2)]
```
"""
function U(θ, ϕ, λ)
    c = cos(θ/2)
    s = sin(θ/2)
    fpl =  (ϕ + λ)
    cfpl = cos(fpl)
    sfpl = sin(fpl)
    f00 = c
    f01 = -s * complex(cos(λ), sin(λ))
    f10 = s * complex(cos(ϕ), sin(ϕ))
    f11 = c * complex(cfpl, sfpl)
    return _mat2x2(f00, f01, f10, f11)
end

"""
    Upi(θ, ϕ, λ)

Equal to `U(π*θ, π*ϕ, π*λ)`. That is, `θ`, `ϕ`, and `λ` are given as multiples of `π`.
This is more accurate than `U` for some values, for example integers and half-integers.
"""
function Upi(θ, ϕ, λ)
    (s, c) = sincospi(θ/2)
    f01 = -s * cispi(λ)
    f10 = s * cispi(ϕ)
    f11 = c * cispi(ϕ + λ)
    return _mat2x2(c, f01, f10, f11)
end

"""
    Ualtpi(θ, ϕ, λ)

Equal to `Ualt(π*θ, π*ϕ, π*λ)`. That is, `θ`, `ϕ`, and `λ` are given as multiples of `π`.
This is more accurate than `Ualt` for some values, for example integers and half-integers.
"""
function Ualtpi(θ, ϕ, λ)
    c = cospi(θ/2)
    s = sinpi(θ/2)
    fpl =  (ϕ + λ) / 2
    fml =  (ϕ - λ) / 2
    cfpl = cospi(fpl)
    sfpl = sinpi(fpl)
    cfml = cospi(fml)
    sfml = sinpi(fml)
    f00 = complex(cfpl, -sfpl) * c
    f01 = complex(-cfml, sfml) * s
    f10 = complex(cfml, sfml) * s
    f11 = complex(cfpl, sfpl) * c
    return _mat2x2(f00, f01, f10, f11)
end

function _R(θ, ϕ, sincosf)
    (s, c) = sincosf(θ/2)
    (sp, cp) = sincosf(ϕ)
    m21 = (-im*cp + sp) * s
    m12 = (-im*cp - sp) * s
    # Element type from the computed values, not from `θ`, which may be an integer.
    T = promote_type(typeof(m21), typeof(m12), typeof(complex(c)))
    m = Matrix{T}(undef, 2, 2)
    @inbounds m[1] = c
    @inbounds m[2] = m21
    @inbounds m[3] = m12
    @inbounds m[4] = c
    return m

    # Slower :(
    # for (i, x) in enumerate([c, (-im*cp + sp) * s, (-im*cp - sp) * s, c])
    #     @inbounds m[i] = x
    # end
    # m
    # More slower. Following is several times slower method in use above
    # return [c  (-im*cp - sp) * s;
    #         (-im*cp + sp) * s c]
end

@doc raw"""
    R(θ, ϕ)

The R gate, a rotation by `θ` about an axis in the `xy` plane at angle `ϕ` from the `x` axis.
```math
R(\theta, \phi) = e^{-i \frac{\theta}{2} (\cos{\phi} X + \sin{\phi} Y)}
```
"""
function R(θ, ϕ)
    _R(θ, ϕ, sincos)
end


@doc raw"""
    Rpi(θ, ϕ)

The R gate with `θ` and `ϕ` given as multiples of `π`. This may be more accurate,
for example with integral and half-integral multiples of `π`.
```math
\mathrm{Rpi}(\theta, \phi) = e^{-i \frac{\pi\theta}{2} (\cos{\pi\phi} X + \sin{\pi\phi} Y)}
```
"""
function Rpi(θ, ϕ)
    _R(θ, ϕ, sincospi)
end

"""
    RXX(θ)

The ``R_{XX}`` gate, `exp(-im * θ/2 * X ⊗ X)`.
"""
function RXX(θ)
    _RXX(θ, sincos)
end

"""
    RXXpi(θ)

The ``R_{XX}`` gate with `θ` given as a multiple of `π`:
`exp(-im * π * θ/2 * X ⊗ X)`.
"""
function RXXpi(θ)
    _RXX(θ, sincospi)
end

function _RXX(θ, sincosf)
    (s_a, c) = sincosf(θ / 2)
    s = -im * s_a
    z = zero(θ)
    m = zeros(promote_type(typeof(c), typeof(s), typeof(z)), 4, 4)
    @inbounds for i in 1:4
        m[i, i] = c
        m[i, 5 - i] = s
    end
    return m
end

"""
    RYY(θ)

The ``R_{YY}`` gate, `exp(-im * θ/2 * Y ⊗ Y)`.
"""
function RYY(θ)
    _RYY(θ, sincos)
end

"""
    RYYpi(θ)

The ``R_{YY}`` gate with `θ` given as a multiple of `π`:
`exp(-im * π * θ/2 * Y ⊗ Y)`.
"""
function RYYpi(θ)
    _RYY(θ, sincospi)
end

# Y ⊗ Y is antidiagonal with entries -1, 1, 1, -1
function _RYY(θ, sincosf)
    (s_a, c) = sincosf(θ / 2)
    s = -im * s_a
    z = zero(θ)
    m = zeros(promote_type(typeof(c), typeof(s), typeof(z)), 4, 4)
    @inbounds for i in 1:4
        m[i, i] = c
    end
    @inbounds m[4, 1] = -s
    @inbounds m[3, 2] = s
    @inbounds m[2, 3] = s
    @inbounds m[1, 4] = -s
    return m
end

"""
    RXXYY(θ)

The ``R_{XX+YY}`` gate, `exp(-im * θ/2 * (X ⊗ X + Y ⊗ Y))`.
"""
function RXXYY(θ)
    _RXXYY(θ, cos, sin)
end

"""
    RXXYYpi(θ)

The ``R_{XX+YY}`` gate with `θ` given as a multiple of `π`:
`exp(-im * π * θ/2 * (X ⊗ X + Y ⊗ Y))`.
"""
function RXXYYpi(θ)
    _RXXYY(θ, cospi, sinpi)
end


# (X⊗X + Y⊗Y)/2 swaps |01⟩ and |10⟩ and annihilates |00⟩ and |11⟩.
# So the gate is the identity on |00⟩ and |11⟩, and `RX(2θ)` on the span of |01⟩ and |10⟩.
function _RXXYY(θ, cfunc, sfunc)
    c = cfunc(θ)
    s = -im * sfunc(θ)
    m = zeros(promote_type(typeof(c), typeof(s)), 4, 4)
    @inbounds m[1, 1] = 1
    @inbounds m[2, 2] = c
    @inbounds m[3, 2] = s
    @inbounds m[2, 3] = s
    @inbounds m[3, 3] = c
    @inbounds m[4, 4] = 1
    return m
end

"""
    RXZ(θ)

The ``R_{XZ}`` gate, `exp(-im * θ/2 * X ⊗ Z)`.
"""
function RXZ(θ)
    _RXZ(θ, cos, sin)
end

"""
    RXZpi(θ)

The ``R_{XZ}`` gate with `θ` given as a multiple of `π`: `exp(-im * π * θ/2 * X ⊗ Z)`.
"""
function RXZpi(θ)
    _RXZ(θ, cospi, sinpi)
end

function _RXZ(θ, cosf, sinf)
    t =  θ / 2
    c = cosf(t)
    s = im * sinf(t)
    # [c  0 -s  0
    #  0  c  0  s
    # -s  0  c  0
    #  0  s  0  c]
    m = zeros(promote_type(typeof(c), typeof(s)), 4, 4)
    @inbounds for i in 1:4
        m[i, i] = c
    end
    @inbounds m[3, 1] = -s
    @inbounds m[1, 3] = -s
    @inbounds m[4, 2] = s
    @inbounds m[2, 4] = s
    return m
end

"""
    RZZ(θ)

The ``R_{ZZ}`` gate, `exp(-im * θ/2 * Z ⊗ Z)`.
"""
function RZZ(θ)
    _RZZ(θ, sincos)
end

"""
    RZZpi(θ)

The ``R_{ZZ}`` gate with `θ` given as a multiple of `π`: `exp(-im * π * θ/2 * Z ⊗ Z)`.
"""
function RZZpi(θ)
    _RZZ(θ, sincospi)
end

function _RZZ(θ, sincosf)
    t =  θ / 2
    (s, c) = sincosf(t)
    a = c - im  * s
    b = c + im * s
    # Element type from the computed values, not from `t`, which may be, for example, `Rational`.
    m = zeros(promote_type(typeof(a), typeof(b)), 4, 4)
    @inbounds m[1,1] = a
    @inbounds m[2,2] = b
    @inbounds m[3,3] = b
    @inbounds m[4,4] = a
    return m
    # Following is slower, but still faster than writing elements
    # explicitly
    # return c * II - im * s * ZZ
end

# In Qiskit, there is only RZX, but they write two versions with swapped qubits.
# Here the first qubit is the most significant, so `Z ⊗ X` means `Z` on the first qubit.
"""
    RZX(θ)

The ``R_{ZX}`` gate, `exp(-im * θ/2 * Z ⊗ X)`. `Z` acts on the first (most significant) qubit.
"""
function RZX(θ)
    _RZX(θ, cos, sin)
end

"""
    RZXpi(θ)

The ``R_{ZX}`` gate with `θ` given as a multiple of `π`: `exp(-im * π * θ/2 * Z ⊗ X)`.
"""
function RZXpi(θ)
    _RZX(θ, cospi, sinpi)
end

function _RZX(θ, cosf, sinf)
    t =  θ / 2
    c = cosf(t)
    s = im * sinf(t)
    # [c -s  0  0
    # -s  c  0  0
    #  0  0  c  s
    #  0  0  s  c]
    m = zeros(promote_type(typeof(c), typeof(s)), 4, 4)
    @inbounds for i in 1:4
        m[i, i] = c
    end
    @inbounds m[2, 1] = -s
    @inbounds m[1, 2] = -s
    @inbounds m[4, 3] = s
    @inbounds m[3, 4] = s
    return m
end
