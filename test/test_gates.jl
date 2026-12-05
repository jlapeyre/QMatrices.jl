using QMatrices
using LinearAlgebra: LinearAlgebra, I, det, tr, eigvals, Hermitian

isunitary(m) = isapprox(m * m', I)

const XX_ = kron(X, X); const YY_ = kron(Y, Y); const ZZ_ = kron(Z, Z)
const XZ_ = kron(X, Z); const ZX_ = kron(Z, X)

@testset "Fixed gates are unitary" begin
    for m in (I2, X, Y, Z, H, S, T, SX, Sdg, Tdg, SXdg, SWAP, iSWAP, ECR, magic_basis,
              CX, CY, CZ, CH, CCX, CCY, CCZ, CCH, CSWAP,
              comp_to_bell, bell_to_comp, XX, YH, IZ)
        @test isunitary(m)
    end
end

@testset "Fixed gate relations" begin
    @test S ≈ T^2
    # Inverses are exact
    @test Sdg == S' && Tdg == T' && SXdg == SX'
    @test eltype(Sdg) == eltype(S) && eltype(Tdg) == eltype(T) && eltype(SXdg) == eltype(SX)
    @test SX^2 ≈ X
    @test H * Z * H ≈ X
    @test bell_to_comp * comp_to_bell ≈ I
    # ECR follows the package convention: the first qubit is the control-like qubit
    @test ECR ≈ (kron(X, I2) - kron(Y, X)) / sqrt(2)
    @test ECR ≈ RZX(-π/4) * kron(X, I2) * RZX(π/4)
    @test ECR ≈ ECR' && ECR * ECR ≈ I
    # Qiskit's matrix, whose first qubit is least significant
    @test swap(ECR) ≈ [0 1 0 im; 1 0 -im 0; 0 im 0 1; -im 0 1 0] / sqrt(2)
    @test XY == kron(X, Y)
    @test II == kron(I2, I2)
    @test X * plus ≈ plus && X * minus ≈ -minus
    @test Y * iplus ≈ iplus && Y * iminus ≈ -iminus
    @test Z * z0 == z0 && Z * z1 == -z1
end

@testset "Parametric gates match exponentials" begin
    for θ in (0.0, 0.3, -1.7, 2.5)
        @test RX(θ) ≈ exp(-im * θ / 2 * X)
        @test RY(θ) ≈ exp(-im * θ / 2 * Y)
        @test RZ(θ) ≈ exp(-im * θ / 2 * Z)
        @test RXX(θ) ≈ exp(-im * θ / 2 * XX_)
        @test RYY(θ) ≈ exp(-im * θ / 2 * YY_)
        @test RZZ(θ) ≈ exp(-im * θ / 2 * ZZ_)
        @test RXZ(θ) ≈ exp(-im * θ / 2 * XZ_)
        @test RZX(θ) ≈ exp(-im * θ / 2 * ZX_)
        @test RXXYY(θ) ≈ exp(-im * θ / 2 * (XX_ + YY_))
        @test Rphi(θ) ≈ [1 0; 0 exp(im * θ)]
        for ϕ in (0.0, 0.4)
            @test R(θ, ϕ) ≈ exp(-im * θ / 2 * (cos(ϕ) * X + sin(ϕ) * Y))
        end
    end
end

@testset "pi variants" begin
    for z in (0.0, 0.25, 0.5, 1, -1.5)
        @test RXpi(z) ≈ RX(π * z)
        @test RYpi(z) ≈ RY(π * z)
        @test RZpi(z) ≈ RZ(π * z)
        @test RXXpi(z) ≈ RXX(π * z)
        @test RYYpi(z) ≈ RYY(π * z)
        @test RZZpi(z) ≈ RZZ(π * z)
        @test RXZpi(z) ≈ RXZ(π * z)
        @test RZXpi(z) ≈ RZX(π * z)
        @test RXXYYpi(z) ≈ RXXYY(π * z)
        @test Rphipi(z) ≈ Rphi(π * z)
        @test Rpi(z, 0.3) ≈ R(π * z, π * 0.3)
    end
    # Exact for half-integers
    @test RXpi(1) == [0 -im; -im 0]
    @test RZpi(1) == [-im 0; 0 im]
end

@testset "U, Ualt, U2" begin
    (θ, ϕ, λ) = (0.3, 0.7, 1.1)
    @test isunitary(U(θ, ϕ, λ))
    @test U(θ, ϕ, λ) ≈ [cos(θ/2) -cis(λ)*sin(θ/2); cis(ϕ)*sin(θ/2) cis(ϕ+λ)*cos(θ/2)]
    @test Ualt(θ, ϕ, λ) ≈ cis(-(ϕ + λ) / 2) * U(θ, ϕ, λ)
    @test det(Ualt(θ, ϕ, λ)) ≈ 1
    @test Ualtpi(θ, ϕ, λ) ≈ Ualt(π * θ, π * ϕ, π * λ)
    @test U2(ϕ, λ) ≈ U(π / 2, ϕ, λ)
    @test Upi(θ, ϕ, λ) ≈ U(π * θ, π * ϕ, π * λ)
    @test U2pi(ϕ, λ) ≈ U2(π * ϕ, π * λ)
    # Exact for half-integers
    @test Upi(1, 0, 1//2) == [0 -im; 1 0]
    @test U2pi(0, 1) == [1 1; 1 -1] / sqrt(2)
    @test eltype(Upi(1, 0, 0)) == ComplexF64
    @test eltype(U2pi(0.5f0, 0.5f0)) == ComplexF32
end

@testset "Integer arguments" begin
    # These threw InexactError
    @test R(1, 0.3) ≈ R(1.0, 0.3)
    @test Rpi(1, 0.25) ≈ Rpi(1.0, 0.25)
    @test R(1, 0) ≈ R(1.0, 0.0)
    @test RX(1) ≈ RX(1.0)
    @test RZZ(1) ≈ RZZ(1.0)
end

@testset "Element types" begin
    # RZZ and RZZpi returned Complex{Rational} for Rational θ
    @test eltype(RZZpi(1//2)) == ComplexF64
    @test RZZpi(1//2) ≈ RZZ(π / 2)
    for f in (RX, RXpi, RZ, RZpi, Rphi, Rphipi, RXX, RXXpi, RYY, RYYpi, RXZ, RXZpi, RZX, RZXpi, RZZ, RZZpi, RXXYY, RXXYYpi)
        @test eltype(f(0.3f0)) == ComplexF32
        @test eltype(f(0.3)) == ComplexF64
        @test eltype(f(big(0.3))) == Complex{BigFloat}
    end
    @test eltype(RY(0.3f0)) == Float32
    @test eltype(RYpi(1)) == Float64
    @test eltype(U2(big(0.3), 0.2)) == Complex{BigFloat}
    @test eltype(U2(0.3f0, 0.2f0)) == ComplexF32
    # Divided by Float64 sqrt(2), so was accurate only to about 1e-17
    @test U2(big(0.3), big(0.2)) ≈ U(big(π) / 2, big(0.3), big(0.2)) atol=1e-60
end

@testset "Spin-1" begin
    @test S1x * S1y - S1y * S1x ≈ im * S1z
    @test S1y * S1z - S1z * S1y ≈ im * S1x
    @test S1z * S1x - S1x * S1z ≈ im * S1y
    for s in (S1x, S1y, S1z)
        @test eigvals(Hermitian(s)) ≈ [-1, 0, 1] atol=1e-12
    end
end

@testset "kets" begin
    @test ket(0) === z0
    @test ket(1) === z1
    @test_throws DomainError ket(2)
    @test ket(0, 1) == ket("01") == kron(z0, z1)
    @test ket(1, 1, 0) == ket("110") == kron(z1, z1, z0)
    @test_throws DomainError ket(0, 2)
    @test_throws DomainError ket(-1, 0)
    # `parse` accepted a sign and whitespace
    @test_throws ArgumentError ket("+1")
    @test_throws ArgumentError ket(" 1")
    @test_throws ArgumentError ket("-1")
    @test_throws ArgumentError ket("012")
    @test_throws ArgumentError ket("")
    # Shifting `Int8` overflowed
    @test ket(Int8(1), 0, 0, 0, 0, 0, 0, 0, 0) == ket("100000000")
    @test ket(true, false) == ket(1, 0)
    @test zeroket(3) == ket("000")
    @test oneket(3) == ket("111")
    @test ketbra(0, 1) == [0 1; 0 0]
    @test ketbra((0, 1), (1, 0)) == ket(0, 1) * ket(1, 0)'
    @test proj(1) == [0 0; 0 1]
    @test proj(0, 1) == proj("01") == ket(0, 1) * ket(0, 1)'
    @test proj(1, 1, 0) == proj("110") == proj(ket(1, 1, 0))
    @test_throws DomainError proj(0, 2)
    @test_throws ArgumentError proj("+1")
    @test ketbra("01", "11") == ketbra((0, 1), (1, 1)) == ket(0, 1) * ket(1, 1)'
    @test ketbra("1", "0") == ketbra(1, 0)
    @test size(ketbra("01", "1")) == (4, 2)
    @test E(2, 1, 2) == [0 1; 0 0]
    @test E(2, 3, 2, 3) == [0 0 0; 0 0 1]
    @test_throws ArgumentError E(2, 3, 3)
end

@testset "Bell states" begin
    @test b00 ≈ (ket(0, 0) + ket(1, 1)) / sqrt(2)
    @test b01 ≈ (ket(0, 1) + ket(1, 0)) / sqrt(2)
    @test b10 ≈ (ket(0, 0) - ket(1, 1)) / sqrt(2)
    @test b11 ≈ (ket(0, 1) - ket(1, 0)) / sqrt(2)
    for a in 0:1, b in 0:1
        @test comp_to_bell * ket(a, b) ≈ bell(a, b)
        @test CX * kron(H, I2) * ket(a, b) ≈ bell(a, b)
    end
    # Out-of-range arguments returned a wrong state, for example bell(0, 2) === b10
    @test_throws DomainError bell(0, 2)
    @test_throws DomainError bell(-1, 2)
    @test_throws DomainError bell(2, 0)
    @test sum(bell_proj) ≈ I
    @test bell_diag(1, 0, 0, 0) ≈ proj(b00)
    @test tr(bell_diag(0.1, 0.2, 0.3, 0.4)) ≈ 1
end

@testset "control" begin
    @test CX == [1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0]
    @test CX * ket(1, 0) == ket(1, 1)
    @test CX * ket(0, 1) == ket(0, 1)
    @test control(SWAP) == CSWAP
    @test size(control(X, 3)) == (16, 16)
    @test_throws DimensionMismatch control(ones(3, 3))
    @test_throws DimensionMismatch control(ones(2, 3))
    @test control(X, 0) == X
    @test_throws DomainError control(X, -1)
end

@testset "swap" begin
    @test swap(CX) == [1 0 0 0; 0 0 0 1; 0 0 1 0; 0 1 0 0]
    @test swap(kron(X, Z)) == kron(Z, X)
end

@testset "compose" begin
    @test compose("XYZ") ≈ X * Y * Z
    @test compose("HZH") ≈ X
    @test compose("IXI") ≈ X
    @test compose("") ≈ I
    @test compose("TT") ≈ S
    @test compose("W") ≈ cispi(1/4) * I2
    # `map` was ignored
    @test compose("XY"; map = c -> c == 'X' ? Z : Y) ≈ Z * Y
end

@testset "random" begin
    for n in (2, 3, 4)
        @test isunitary(random_unitary(n))
        @test isunitary(random_special_unitary(n))
        @test det(random_special_unitary(n)) ≈ 1
        m = random_normal(n)
        @test m * m' ≈ m' * m
        o = random_orthogonal(n)
        @test eltype(o) <: Real
        @test o * o' ≈ I
    end
    for T in (Float32, Float64, BigFloat), n in (1, 2, 3)
        u = random_unitary(T, n)
        @test eltype(u) == Complex{T}
        @test isapprox(u * u', I; atol = 10 * eps(T))
    end
    for T in (ComplexF32, ComplexF64, Complex{BigFloat}), n in (2, 4)
        A = zeros(T, n, n)
        @test random_unitary!(A) === A
        @test isunitary(A)
    end
    A = zeros(ComplexF64, 4, 4)
    random_unitary!(view(A, :, :))
    @test isunitary(A)
    @test_throws DimensionMismatch random_unitary!(zeros(ComplexF64, 2, 3))
end

@testset "random_unitary_hermitian" begin
    m = random_unitary_hermitian(4)
    @test isunitary(m)
    @test m ≈ m'
    # Only trace = n was accepted
    for t in (-4, -2, 0, 2, 4)
        m = random_unitary_hermitian(4; trace = t)
        @test isunitary(m)
        @test m ≈ m'
        @test real(tr(m)) ≈ t atol=1e-10
    end
    @test_throws ArgumentError random_unitary_hermitian(4; trace = 1)
    @test_throws ArgumentError random_unitary_hermitian(4; trace = 6)
    @test_throws ArgumentError random_unitary_hermitian(4; trace = -6)
    @test_throws DomainError random_unitary_hermitian(-1)
end

@testset "random with element type" begin
    for T in (Float32, Float64, BigFloat), n in (1, 2, 4)
        tol = 100 * eps(T)
        u = random_special_unitary(T, n)
        @test eltype(u) == Complex{T}
        @test isapprox(u * u', I; atol = tol)
        @test isapprox(det(u), 1; atol = tol)
        h = random_unitary_hermitian(T, n)
        @test eltype(h) == Complex{T}
        @test isapprox(h * h', I; atol = tol)
        @test isapprox(h, h'; atol = tol)
        iseven(n) && @test isapprox(real(tr(random_unitary_hermitian(T, n; trace = 0))), 0; atol = tol)
        m = random_normal(T, n)
        @test eltype(m) == Complex{T}
        @test isapprox(m * m', m' * m; atol = 1000 * eps(T))
        o = random_orthogonal(T, n)
        @test eltype(o) == T
        @test isapprox(o * o', I; atol = tol)
    end
end
