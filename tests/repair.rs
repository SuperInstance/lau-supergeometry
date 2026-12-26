use lau_supergeometry::*;

#[test]
fn derivative_differentiates_the_coefficient() {
    // d(1) = 0
    let mut one = SuperForm::new(2, 0);
    one.add_component(0, 0, 1.0);
    assert!(one
        .exterior_derivative()
        .components
        .values()
        .all(|v| *v == 0.0));
    // d(x0 x1 ) = x1 dx0 + x0 dx1
    let mut f = SuperForm::new(2, 0);
    f.add_component(0b11, 0, 1.0);
    let df = f.exterior_derivative();
    assert_eq!(df.components.get(&(0b10, 0b01)), Some(&1.0));
    assert_eq!(df.components.get(&(0b01, 0b10)), Some(&1.0));
    assert!(df
        .exterior_derivative()
        .components
        .values()
        .all(|v| *v == 0.0));
}

#[test]
fn function_dimension_is_two_to_the_q() {
    for q in 0..6 {
        let m = Supermanifold::new(1, q, vec![], vec![]);
        assert_eq!(m.function_dimension(), 1 << q);
    }
}

#[test]
fn odd_generators_anticommute() {
    let s = SymmetricAlgebra::new(vec![Parity::Odd, Parity::Odd], vec![]);
    assert!(s.is_supercommutative());
}

#[test]
fn a_non_associative_table_is_rejected() {
    let basis = vec![GradedElement::even(1.0, "a"), GradedElement::even(1.0, "b")];
    let mut alg = SuperAlgebra::new("x", basis);
    // (aa)a = ba = 0 but a(aa) = ab = a
    alg.set_product(0, 0, 1.0, "b");
    alg.set_product(0, 1, 1.0, "a");
    assert!(!alg.is_associative());
}
