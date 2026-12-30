# News

## 0.2.3 - 2026-12-29

- Fix incorrect LEMON matchings caused by integer overflow or excluded edges.
- Fix `maximum_weight_matching_reduction` for graphs with unmatched vertices.

## 0.2.2 - 2026-09-12

- Require LEMONGraphs 0.1.2 to fix perfect matching with current LEMON binaries.

## 0.2.1 - 2025-07-05

- Introduce LEMONGraphs as an option for running `minimum_weight_perfect_matching` and make it default.
- Move the BlossomV dispatch of `minimum_weight_perfect_matching` to a package extension as an optional dependency, thus making it possible to install GraphsMatching on systems where BlossomV does not install.

## pre 0.2.0

Not tracked
