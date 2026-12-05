# Changelog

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
