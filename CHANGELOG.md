# Changelog

## 0.2.0

- `exterior_derivative` differentiates coefficients (d(1) is now 0); `wedge` has the right sign and returns `Option`.
- `function_dimension` is 2^q; odd generators of the symmetric algebra anticommute.
- `is_associative` really checks the table.
- `berezinian` returns `None` where real odd blocks make the two formulas disagree.
- Mismatched sizes and indexes give NaN, `None` or `false` instead of a panic.
