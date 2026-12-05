import LinearAlgebra
using LinearAlgebra: Diagonal
import Random

"""
    random_unitary(n::Integer)
    random_unitary(::Type{T}, n::Integer) where T <: AbstractFloat

Return a Haar-random `n`x`n` unitary matrix with elements of type `Complex{T}`.
The default `T` is `Float64`.

# Reference
F Mezzadri, arXiv:math-ph/0609050
"""
function random_unitary(::Type{T}, n::Integer) where T <: AbstractFloat
    return random_unitary!(Matrix{Complex{T}}(undef, n, n))
end

function random_unitary(n::Integer)
    return random_unitary(Float64, n)
end

"""
    random_unitary!(A::AbstractMatrix{<:Complex})

Overwrite the square matrix `A` with a Haar-random unitary matrix and return `A`.
"""
function random_unitary!(A::AbstractMatrix{<:Complex})
    Base.require_one_based_indexing(A)
    n = checksquare(A)
    return n == 2 ? _random_unitary_2x2!(A) : _random_unitary!(A)
end

"""
    _random_unitary_2x2!(a::AbstractMatrix{Complex{T}})

Overwrite the 2x2 matrix `a` with a Haar-random unitary matrix and return `a`.

This is about 10 times faster than the general method for `n`x`n` matrices.
"""
function _random_unitary_2x2!(a::AbstractMatrix{Complex{T}}) where T
    sp_squared = rand(T) # sin^2(phi)
    sp = sqrt(sp_squared) # sin(phi)
    cp = sqrt(1 - sp_squared) # cos(phi)
    (alpha, beta, gamma) = T(2) * pi .* (rand(T), rand(T), rand(T))
    @inbounds a[1,1] = cis(beta + alpha) * cp
    @inbounds a[2,1] = -cis(-gamma + alpha) * sp
    @inbounds a[1,2] = cis(gamma + alpha) * sp
    @inbounds a[2,2] = cis(-beta + alpha) * cp
    return a
end

# Fill `A` with standard normal samples.
_randn!(A::AbstractArray{<:Union{Float32, Float64, ComplexF32, ComplexF64}}) = Random.randn!(A)

# Fallback for real element types for which `randn` may be missing, e.g. `BigFloat`
# before Julia 1.9. Box-Muller transform.
function _randn!(A::AbstractArray{T}) where T <: AbstractFloat
    for i in eachindex(A)
        @inbounds A[i] = sqrt(-2 * log(1 - rand(T))) * cos(2 * T(pi) * rand(T))
    end
    return A
end

# Fallback for element types for which `randn` may be missing, e.g. `Complex{BigFloat}`
# before Julia 1.9. If `r^2` is exponentially distributed with mean 1, and the phase is
# uniform, then `r * cis(phase)` is standard complex normal.
function _randn!(A::AbstractArray{Complex{T}}) where T
    for i in eachindex(A)
        @inbounds A[i] = sqrt(-log(1 - rand(T))) * cis(2 * T(pi) * rand(T))
    end
    return A
end

# There ought to be a way to multiply by the diagonal to save operations.
# But everything I try is more than an order of magnitude slower than
# the naive/simple implementation.
function _random_unitary!(A::AbstractMatrix)
    _randn!(A)
    qr_fac = LinearAlgebra.qr(A) # This copies A, so we can reuse A for the result.
    ph = LinearAlgebra.diagm([x / abs(x) for x in LinearAlgebra.diag(qr_fac.R)])
    return LinearAlgebra.mul!(A, qr_fac.Q, ph)
end

# Note: exp(im*θ*U) has det=1 if U is Hermitian, unitary, with trace 0.
"""
    random_unitary_hermitian(n::Integer; trace=nothing)
    random_unitary_hermitian(::Type{T}, n::Integer; trace=nothing) where T <: AbstractFloat

Return a random `n`x`n` Hermitian unitary matrix with elements of type `Complex{T}`.
The default `T` is `Float64`. That is, `U * D * U'`, where `U` is
Haar-random and `D` is diagonal with entries `±1`. The result is Hermitian only up to
floating-point error; wrap it in `LinearAlgebra.Hermitian` if you need exact symmetry.

If `trace` is `nothing`, each diagonal entry of `D` is chosen independently and uniformly
from `±1`. Note that this measure gives positive weight to each of the isolated points `±I`.

If `trace` is an integer, then exactly `(n + trace) / 2` of the entries of `D` are `+1`.
`trace` must satisfy `-n <= trace <= n`, and have the same parity as `n`.
"""
function random_unitary_hermitian(n::Integer; trace::Union{Integer,Nothing}=nothing)
    return random_unitary_hermitian(Float64, n; trace=trace)
end

function random_unitary_hermitian(::Type{T}, n::Integer; trace::Union{Integer,Nothing}=nothing) where T <: AbstractFloat
    if n < 0
        throw(DomainError(n, "n must be non-negative"))
    end
    m = random_unitary(T, n)
    # Unitaries have eigvals with modulus 1. Hermitian means real eigvals.
    # So they must be all +-1
    if isnothing(trace)
        d = Diagonal([rand(Bool) ? -one(T) : one(T) for i in 1:n])
    else
        if ! iseven(trace + n)
            throw(ArgumentError("Requested trace must be of the same parity as matrix dimension n."))
        end
        if trace > n || trace < -n
            throw(ArgumentError("Trace must be less than or equal to n and greater than or equal to -n."))
        end
        num_plus_one = div(trace+n, 2)
        d = Diagonal(Random.shuffle!([i <= num_plus_one ? one(T) : -one(T) for i in 1:n]))
    end
    return m * d * m'
end

"""
    random_special_unitary(n::Integer)
    random_special_unitary(::Type{T}, n::Integer) where T <: AbstractFloat

Return an `n`x`n` Haar-random special unitary matrix with elements of type `Complex{T}`.
The default `T` is `Float64`.

This is computed by dividing a Haar-random unitary matrix `u` by an `n`th root of `det(u)`.
"""
random_special_unitary(n::Integer) = random_special_unitary(Float64, n)

function random_special_unitary(::Type{T}, n::Integer) where T <: AbstractFloat
    u = random_unitary(T, n)
    u ./= LinearAlgebra.det(u)^(one(T) / n)
    return u
end

"""
    random_normal(n::Integer)
    random_normal(::Type{T}, n::Integer) where T <: AbstractFloat

Return a random `n`x`n` normal matrix `U * D * U'` with elements of type `Complex{T}`,
where `U` is Haar-random and `D` is diagonal. The default `T` is `Float64`.
The real and imaginary parts of the eigenvalues are normally distributed.
"""
random_normal(n::Integer) = random_normal(Float64, n)

function random_normal(::Type{T}, n::Integer) where T <: AbstractFloat
    eigvals = _randn!(Vector{Complex{T}}(undef, n))
    U = random_unitary(T, n)
    return U * Diagonal(eigvals) * U'
end

"""
    random_orthogonal(n::Integer)
    random_orthogonal(::Type{T}, n::Integer) where T <: AbstractFloat

Return a Haar-random `n`x`n` real orthogonal matrix with elements of type `T`.
The default `T` is `Float64`.
"""
random_orthogonal(n::Integer) = random_orthogonal(Float64, n)

function random_orthogonal(::Type{T}, n::Integer) where T <: AbstractFloat
    Q, R = LinearAlgebra.qr(_randn!(Matrix{T}(undef, n, n)))
    return Q * Diagonal(sign.(LinearAlgebra.diag(R)))
end

# Probably not Haar random
# function random_orthogonal(n::Integer)
#     m = rand(Float64, n, n)
#     diff = m' - m
#     return (LinearAlgebra.I + diff) / (LinearAlgebra.I - diff)
# end
