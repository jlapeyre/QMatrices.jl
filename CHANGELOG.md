# Changelog

## v0.16.0

### Breaking
- `ECR` now follows the package convention that the first qubit is most significant.
  It is `(X ⊗ I2 - Y ⊗ X) / √2`, and the first qubit plays the role of control.
  Before, `ECR` was Qiskit's matrix, in which that qubit is the second one.
  The old matrix is `swap(ECR)`.

### Added
- `RYY` and `RYYpi`.
- `Upi` and `U2pi`. Every parametric gate now has a `pi` variant.
- Inverse gates `Sdg`, `Tdg`, and `SXdg`.
- `random_special_unitary`, `random_unitary_hermitian`, `random_normal`, and `random_orthogonal`
  accept an element type, like `random_unitary`. For example `random_orthogonal(BigFloat, 4)`.
- `proj(bs::Integer...)` and `proj(s::AbstractString)`, matching `ket`. For example `proj(0, 1) == proj("01")`.
- `ketbra(s1::AbstractString, s2::AbstractString)`. For example `ketbra("01", "11")`.
- `compose` recognizes `I`.

## v0.15.1

Bug fixes, performance, and documentation. No intended breaking changes, but some invalid
input that returned a wrong result now throws an error.

### Fixed
- `ket(s::AbstractString)` accepted a sign and whitespace, for example `ket("+1")` returned a
  2-qubit ket. It now throws `ArgumentError` unless every character is `0` or `1`.
- `ket(bs...)` returned a wrong ket for more than 8 qubits if the bits were `Int8`.
- `bell(a, b)` returned a wrong state for arguments other than `0` and `1`, for example
  `bell(0, 2) === b10`. It now throws `DomainError`.
- `control(A, n)` returned a wrong matrix for `n < 0`. It now throws `DomainError`.
- `RZZ` and `RZZpi` returned a `Complex{Rational}` matrix for `Rational` angles.
- `U2` with `BigFloat` arguments was accurate only to about `1e-17`.

### Changed
- The parametric gates are 3 to 15 times faster, for example `RX` and `RXX`.
  They now build matrices element by element rather than with matrix literals.
- `RXXYY`, `RXXYYpi`, and `U2` return `ComplexF32` for `Float32` arguments, like the
  other gates. They returned `ComplexF64`.

### Documentation
- Reorganized the module docstring. Corrected docstrings for `I2`, `R`, `Rpi`, the spin-1 matrices,
  and the controlled gates. Documented the qubit order of `ECR`, the vectors in `magic_basis`,
  and other details.
- Added an installation section to the README.

## v0.15.0

### Breaking
- Removed `flipbit`.
- `random_unitary!` on a non-square matrix throws `DimensionMismatch` rather than `ErrorException`.
- `E` with invalid indices throws `ArgumentError` rather than `ErrorException`.

### Changed
- `random_special_unitary` is now Haar-random on SU(n), and faster. Before, it returned
  a special unitary matrix that was not the rescaled Haar-random unitary described in its docstring.
- `random_unitary(T, n)` supports any `n` for any float type `T`, for example `Float32` and `BigFloat`.
  Before, `T` other than `Float64` was supported only for `n == 2`.
- `random_unitary!` accepts any `AbstractMatrix{<:Complex}`, not only `Matrix{ComplexF64}`.

### Other
- Re-enabled JET static analysis, in its own environment `test/jet` and its own CI job.

## v0.14.1

Cleanup release. No breaking changes.

### Fixed
- Package failed to load on Julia 1.6 and 1.7 (used `lazy""`, which requires Julia 1.8).
- Tests could not be resolved on Julia 1.12 and later (stale JET compat bound).
- `R` and `Rpi` threw `InexactError` for integer `θ`.
- `random_unitary_hermitian(n; trace=t)` rejected every `t` other than `n`.
- `compose` ignored its `map` keyword argument.
- `control(A)` returned a wrong matrix if the dimension of `A` is not a power of 2.
  It now throws `DimensionMismatch`.
- `ket(bs...)` returned a wrong ket if a bit was not `0` or `1`. It now throws `DomainError`.

### Added
- Export `Ualtpi`.
- Many tests.

### Documentation
- Corrected docstrings for `RXXpi`, `RXZpi`, `RZXpi`, `U`, `random_unitary_hermitian`, and others.
- Added docstrings for `RX`, `RY`, `RZ` and their `pi` variants, `random_unitary!`, and spin-1 matrices.
- Expanded README.

### Other
- Updated CI.
- Removed dead code.
