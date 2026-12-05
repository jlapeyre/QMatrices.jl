# Changelog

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
