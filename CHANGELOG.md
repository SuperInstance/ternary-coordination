# Changelog

## 0.2.0

Fixes
- 3 x 3 eigenvalues were wrong for many matrices (the cubic was deflated with the wrong sign, and the determinant was reduced mod 3).
- `converges` accepted matrices whose powers cycle.
- `fully_connected_mixing_matrix` did not reach agreement for every `n`.
- `determinant` and `inverse` took factorial time; they now use elimination.
- Panics on unsupported sizes, out-of-range indices and overflow are now errors or `None`.

Breaking changes
- `eigenvalues`, `spectral_radius`, `converges` return `Result`.
- `zeros`, `identity`, `get`, `transpose`, `row_echelon`, `to_i32`, `TernaryGroup::inv`, `TernaryModule::zero` and the mixing-matrix builders return `Option`; `set` returns `bool`.
- Matrices are limited to 1024 rows and columns.
- `run_to_convergence` stops when the votes repeat and runs at most 10,000 rounds; empty votes are not unanimous.
