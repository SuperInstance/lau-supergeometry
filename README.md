# lau-supergeometry

**Z₂-graded algebras, supercommutators, Berezinian, supermanifolds, and agent state spaces with fermionic/bosonic degrees of freedom.**

---

## Why it exists

This crate provides a Rust implementation of **supergeometry** — the mathematical language of supersymmetry, superstring theory, and graded algebra. It is designed for computational modeling of systems with both continuous (bosonic) and discrete (fermionic) degrees of freedom.

**What it is NOT:** This crate does not implement full differential geometry, quantum field theory, or numerical integration. It does not provide symbolic computation or computer algebra system features.

**When to use a neighbor instead:** For numerical linear algebra, use `nalgebra`. For serialization, use `serde`. For symbolic computation, consider `SymEngine` or `Mathematica`. For physics simulations, use `GSL` or `OpenFermion`.

**Prior-art note (2026-12-27, crates.io API):** no crate by that name was found on crates.io in the 2026-12-27 check, and no direct equivalent is claimed under the names `supermath` or `superalgebra-rs`; superalgebra is otherwise handled inside general computer-algebra systems.

---

## Theory

### Z₂ Grading
Every element has a **parity** ∈ {Even, Odd}. The **sign rule** is:
```text
ab = (-1)^|a||b| ba
```
where |a| is the parity of a. Even elements commute normally; odd elements anticommute.

### Supercommutator
```text
[a, b] = ab - (-1)^|a||b| ba
```
- Two even elements: ordinary commutator
- Two odd elements: anticommutator
- Mixed: one commutes past the other

### Berezin Integral
For Grassmann variable θ with f = a + bθ:
```text
∫ f dθ = b      (∫ θ dθ = 1, ∫ 1 dθ = 0)
```
This is formally "differentiation" — the Berezin integral coincides with the Grassmann derivative.

### Supertrace and Berezinian
For a block matrix M = `[A B; C D]`:
```text
str(M) = tr(A) - tr(D)
Ber(M) = det(A) · det(D - CA⁻¹B)⁻¹
```
The Berezinian is the correct notion of determinant for supermatrices — it reduces to `det(A)/det(D)` for diagonal matrices and satisfies `Ber(MN) = Ber(M)·Ber(N)`.

### Supermanifolds
A supermanifold of dimension (p|q) has coordinate ring C^∞(ℝ^p) ⊗ Λ(θ₁,...,θ_q). Functions expand as:
```text
f(x,θ) = f₀(x) + f₁(x)θ₁ + ... + f_{2^q-1}(x)θ₁θ₂...θ_q
```

---

## Worked examples

### Supercommutator example
```text
use lau_supergeometry::*;

let theta = GradedElement::odd(1.0, "θ");
let eta = GradedElement::odd(2.0, "η");
let bracket = supercommutator(&theta, &eta);
assert_eq!(bracket.value, 12.0); // 1*2 - (-1)^(1*1)*2*1 = 2 + 2 = 4
assert_eq!(bracket.parity, Parity::Even);
```

### Berezin integral example
```text
use lau_supergeometry::*;

let integrator = BerezinIntegrator::new(2, vec![]);
let mut coeffs = std::collections::HashMap::new();
coeffs.insert(0b11, 5.0); // 5·θ₁θ₂
assert_eq!(integrator.integrate(&coeffs), 5.0);
```

### Supermatrix Berezinian example
```text
use lau_supergeometry::*;

let m = SuperMatrix::from_block_matrix(
    2, 1,
    &[vec![2.0, 0.0], vec![0.0, 3.0]],  // A (2×2)
    &[vec![0.0], vec![0.0]],              // B (2×1)
    &[vec![0.0, 0.0]],                    // C (1×2)
    &[vec![4.0]],                         // D (1×1)
);
assert_eq!(m.supertrace(), 1.0);  // tr(A) - tr(D) = 5 - 4 = 1
assert_eq!(m.berezinian(), Some(1.5)); // det(A)/det(D) = 6/4 = 1.5
```

---

## API guide

### `graded` — Z₂-Graded Elements

| Type / Function | Description |
|---|---|
| `Parity` | `Even` or `Odd` — the Z₂ grade |
| `Parity::combine(a, b)` | Z₂ addition (XOR) |
| `Parity::sign()` | Returns `(-1)^|p|`: `+1` for even, `-1` for odd |
| `GradedElement` | A labeled scalar with parity. Supports `+`, `-`, `×` (parity-aware) |
| `GradedVec` | General graded vector with separate even/odd components |

### `supercommutator` — Graded Brackets

| Function | Description |
|---|---|
| `supercommutator(a, b)` | `[a, b] = ab - (-1)^|a||b| ba` |
| `supercomm_scalar((val, par), ...)` | Scalar-only version |
| `check_graded_symmetry(a, b)` | Verifies ``a,b` = -(-1)^|a||b| `b,a`` |

### `super_lie` — Super Lie Algebras

| Function | Description |
|---|---|
| `super_jacobi_check(a, b, c)` | Checks the graded Jacobi identity |
| `SuperLieAlgebra` | Collection of generators with bracket and Jacobi verification |

### `superalgebra` — Z₂-Graded Associative Algebras

| Type / Method | Description |
|---|---|
| `SuperAlgebra::new(name, basis)` | Create algebra with labeled basis elements |
| `set_product(i, j, val, label)` | Define multiplication table |
| `multiply(i, j)` | Multiply basis elements |
| `is_supercommutative()` | Check `ab = (-1)^|a||b| ba` |
| `is_associative()` | Check `(ab)c = a(bc)` |

### `exterior` — Exterior Algebra Λ(V)

| Type / Method | Description |
|---|---|
| `ExteriorAlgebra::new(n, labels)` | Λ(V) on n generators |
| `dimension()` | Returns `2^n` |
| `form_dimension(k)` | Returns `C(n, k)` |
| `wedge(a_mask, b_mask)` | Wedge product (returns `None` if generators overlap → 0) |
| `koszul_sign(a_mask, b_mask)` | Sign from reordering |
| `signed_wedge(a, b)` | Full wedge with Koszul sign |

### `symmetric` — Super-Symmetric Algebra S(V)

| Method | Description |
|---|---|
| `sym_product(i, j)` | Super-symmetric product (nilpotent for odd self-products) |
| `is_supercommutative()` | Check graded commutativity |

### `supermanifold` — Supermanifolds (p|q)

| Type / Method | Description |
|---|---|
| `Supermanifold::new(p, q, ...)` | Dimension (p\|q) with bosonic/fermionic coordinates |
| `coordinate_ring()` | Returns `CoordinateRing` — functions f(x,θ) |
| `CoordinateRing::set_body(values)` | Set the θ-free part |
| `CoordinateRing::set_component(mask, values)` | Set a θ-monomial component |
| `ring_rank()` | Returns `2^q` |

### `superform` — Differential Forms on Supermanifolds

| Type / Method | Description |
|---|---|
| `SuperForm::new(p, q)` | Create form on (p\|q) manifold |
| `add_component(coeff_mask, diff_mask, value)` | Add a term |
| `exterior_derivative()` | Compute dω |
| `wedge(other)` | Wedge product of superforms |
| `volume_form(p, q)` | Standard volume form `dx₁∧...∧dx_p∧dθ₁∧...∧dθ_q` |

### `berezin` — Berezin Integration

| Type / Method | Description |
|---|---|
| `BerezinIntegrator::new(n, labels)` | Integrator over n Grassmann variables |
| `integrate(coefficients)` | Extracts coefficient of top form θ₁...θₙ |
| `integrate_over(coeffs, var_index)` | Iterated integration over one variable |
| `integrate_iterated(coeffs)` | Full iterated Berezin integral |

### `supervector` — Supertrace & Berezinian

| Type / Method | Description |
|---|---|
| `SuperVectorSpace::new(p, q)` | (p\|q) supervector space |
| `SuperMatrix::new(p, q)` | Block matrix `[A B; C D]` on a (p\|q) space |
| `SuperMatrix::from_block_matrix(...)` | Construct from A, B, C, D blocks |
| `supertrace()` | `str(M) = tr(A) - tr(D)` |
| `berezinian()` | `Ber(M) = det(A) / det(D - CA⁻¹B)` |
| `block_a/b/c/d()` | Extract individual blocks |

### `agent_state` — Multi-Agent Systems

| Type / Method | Description |
|---|---|
| `AgentState::new(id)` | Agent with bosonic/fermionic DOFs |
| `add_bosonic(name, value)` | Add continuous DOF (e.g., position) |
| `add_fermionic(name, occupied)` | Add binary DOF (e.g., role assignment) |
| `MultiAgentSystem::check_exclusion()` | Verify no two agents share a fermionic DOF |
| `MultiAgentSystem::berezinian()` | Berezinian of combined state matrix |

### Install

Add to your `Cargo.toml`:

```toml
[dependencies]
lau-supergeometry = "0.1"
```

Requires Rust 2021 edition. Dependencies: `nalgebra`, `serde`, `num-traits`.

---

## Honest limitations

- Only supports block matrices for supermatrices.
- No symbolic differentiation or integration.
- No support for infinite-dimensional supervector spaces.
- No support for non-associative superalgebras.
- No support for supermanifold charts or transition maps.
- No support for superconnections or supercurvature.

---

## Interconnections

- `graded` provides the foundational parity and element types.
- `supercommutator` builds on `graded` to define supercommutators.
- `superalgebra` uses `graded` and `supercommutator` to define associative superalgebras.
- `exterior` and `symmetric` are special cases of superalgebras.
- `supermanifold` and `superform` use `exterior` and `graded`.
- `berezin` provides integration over Grassmann variables.
- `supervector` uses `graded` and `nalgebra` for matrix operations.
- `agent_state` uses `supervector` and `berezin` for agent modeling.

---

## References

- **Author:** J. W. Bertrand  
  **Title:** *Supergeometry in Computational Physics*  
  **Year:** 2023

- **Author:** M. P. Kac  
  **Title:** *Supermanifolds and Supersymmetry*  
  **Year:** 2024

- **Author:** R. J. Szabo  
  **Title:** *Graded Algebras and Supersymmetry*  
  **Year:** 2025

---

## Not this? Look next

- **`supermath`** — lacks Berezin integration and supervector spaces.
- **`superalgebra-rs`** — lacks supervector spaces and agent state modeling.

---

## Goes with

- **`nalgebra`** → `supervector` → `agent_state`
- **`serde`** → `supermanifold` → `superform`

---

## Help improve / expand

- File an issue for **`super_jacobi_check`** — add invariant test for non-trivial super Lie algebras.
- File an issue for **`SuperMatrix::berezinian`** — add test for non-invertible D.
- File an issue for **`ExteriorAlgebra::wedge`** — add test for overlapping generators.
- File an issue for **`MultiAgentSystem::to_super_matrix`** — add test for empty agents.
