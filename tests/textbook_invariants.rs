use lau_supergeometry::*;

#[test]
fn test_graded_element_parity() {
    let even = GradedElement::even(1.0, "x");
    let odd = GradedElement::odd(1.0, "θ");
    assert!(even.is_even());
    assert!(odd.is_odd());
}

#[test]
fn test_supercommutator_even_even() {
    let a = GradedElement::even(3.0, "x");
    let b = GradedElement::even(5.0, "y");
    let result = supercommutator(&a, &b);
    assert!(result.value.abs() < 1e-10);
    assert_eq!(result.parity, Parity::Even);
}

#[test]
fn test_supercommutator_odd_odd() {
    let a = GradedElement::odd(2.0, "θ");
    let b = GradedElement::odd(3.0, "η");
    let result = supercommutator(&a, &b);
    assert!((result.value - 12.0).abs() < 1e-10);
    assert_eq!(result.parity, Parity::Even);
}

#[test]
fn test_supercommutator_even_odd() {
    let a = GradedElement::even(4.0, "x");
    let b = GradedElement::odd(2.0, "θ");
    let result = supercommutator(&a, &b);
    assert!(result.value.abs() < 1e-10);
    assert_eq!(result.parity, Parity::Odd);
}

#[test]
fn test_supermatrix_berezinian_diagonal() {
    let m = SuperMatrix::from_block_matrix(
        2,
        1,
        &[vec![2.0, 0.0], vec![0.0, 3.0]], // A (2×2)
        &[vec![0.0], vec![0.0]],           // B (2×1)
        &[vec![0.0, 0.0]],                 // C (1×2)
        &[vec![4.0]],                      // D (1×1)
    );
    assert_eq!(m.supertrace(), 1.0); // tr(A) - tr(D) = 5 - 4 = 1
    assert_eq!(m.berezinian(), Some(1.5)); // det(A)/det(D) = 6/4 = 1.5
}

#[test]
fn test_berezin_integrator_empty() {
    let integrator = BerezinIntegrator::new(0, vec![]);
    let coeffs = std::collections::HashMap::new();
    assert_eq!(integrator.integrate(&coeffs), 0.0);
}

#[test]
fn test_supermanifold_ring_rank() {
    let manifold = Supermanifold::new(2, 3, vec![], vec![]);
    assert_eq!(manifold.ring_rank(), 8); // 2^3
}

#[test]
fn test_exterior_algebra_dimension() {
    let algebra = ExteriorAlgebra::new(3, vec![]);
    assert_eq!(algebra.dimension(), 8);
}

#[test]
fn test_agent_state_empty() {
    let agent = AgentState::new("empty");
    assert_eq!(agent.dimension(), (0, 0));
    assert_eq!(agent.to_vector(), vec![]);
}

#[test]
fn test_super_lie_algebra_jacobi_identity() {
    let gens = vec![
        GradedElement::even(1.0, "H"),
        GradedElement::odd(1.0, "Q"),
        GradedElement::odd(1.0, "Q̄"),
    ];
    let sla = SuperLieAlgebra::new("sqm", gens);
    assert!(sla.verify_jacobi());
}

#[test]
fn test_super_algebra_grassmann() {
    let basis = vec![
        GradedElement::even(1.0, "1"),
        GradedElement::odd(1.0, "θ₁"),
        GradedElement::odd(1.0, "θ₂"),
        GradedElement::even(1.0, "θ₁θ₂"),
    ];
    let mut alg = SuperAlgebra::new("Λ(θ₁,θ₂)", basis);
    alg.set_product(0, 0, 1.0, "1");
    alg.set_product(1, 1, 0.0, "0");
    alg.set_product(2, 2, 0.0, "0");
    alg.set_product(1, 2, 1.0, "θ₁θ₂");
    alg.set_product(2, 1, -1.0, "-θ₁θ₂");
    assert!(alg.is_supercommutative());
}
