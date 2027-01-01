//! Superalgebra: Z₂-graded associative algebra.

use crate::graded::{GradedElement, Parity};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A Z₂-graded associative algebra with a multiplication table.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SuperAlgebra {
    pub name: String,
    pub basis: Vec<GradedElement>,
    /// Multiplication table: (i, j) -> (result_value, result_label)
    pub mult_table: HashMap<(usize, usize), (f64, String)>,
}

impl SuperAlgebra {
    pub fn new(name: &str, basis: Vec<GradedElement>) -> Self {
        SuperAlgebra {
            name: name.to_string(),
            basis,
            mult_table: HashMap::new(),
        }
    }

    /// Set multiplication: basis\[i\] * basis\[j\] = value with label.
    pub fn set_product(&mut self, i: usize, j: usize, value: f64, label: &str) {
        self.mult_table.insert((i, j), (value, label.to_string()));
    }

    /// Product of basis elements i and j, if it has been set.
    pub fn multiply(&self, i: usize, j: usize) -> Option<(f64, Parity)> {
        let result_parity = self.basis.get(i)?.parity.combine(self.basis.get(j)?.parity);
        self.mult_table
            .get(&(i, j))
            .map(|(v, _)| (*v, result_parity))
    }

    /// Check ab = (-1)^(|a||b|) ba for every pair. A product that has not been
    /// set is zero. False if a product names no basis element.
    pub fn is_supercommutative(&self) -> bool {
        let n = self.basis.len();
        (0..n).all(|i| {
            (0..n).all(|j| {
                let odd =
                    self.basis[i].parity == Parity::Odd && self.basis[j].parity == Parity::Odd;
                let sign = if odd { -1.0 } else { 1.0 };
                match (self.product(i, j), self.product(j, i)) {
                    (Some((ab, k)), Some((ba, l))) => {
                        (ab - sign * ba).abs() <= 1e-10 && (ab == 0.0 || k == l)
                    }
                    _ => false,
                }
            })
        })
    }

    /// e_i e_j as (coefficient, basis index of the result). The label of a
    /// product names that basis element; a leading minus sign is ignored.
    fn product(&self, i: usize, j: usize) -> Option<(f64, usize)> {
        match self.mult_table.get(&(i, j)) {
            None => Some((0.0, 0)),
            Some((v, _)) if *v == 0.0 => Some((0.0, 0)),
            Some((v, label)) => {
                let name = label.trim_start_matches('-');
                let k = self.basis.iter().position(|b| b.label == name)?;
                Some((*v, k))
            }
        }
    }

    /// Check (ab)c = a(bc) on every triple of basis elements. A product that
    /// has not been set is zero. False if it cannot be checked: a product
    /// names no basis element, or the basis has more than 200 elements.
    pub fn is_associative(&self) -> bool {
        let n = self.basis.len();
        if n > 200 {
            return false;
        }
        let pairs = || (0..n).flat_map(move |i| (0..n).map(move |j| (i, j)));
        pairs().all(|(i, j)| {
            (0..n).all(|k| {
                let left = self
                    .product(i, j)
                    .and_then(|(v, m)| self.product(m, k).map(|(w, r)| (v * w, r)));
                let right = self
                    .product(j, k)
                    .and_then(|(v, m)| self.product(i, m).map(|(w, r)| (v * w, r)));
                match (left, right) {
                    (Some((a, r)), Some((b, s))) => (a - b).abs() <= 1e-10 && (a == 0.0 || r == s),
                    _ => false,
                }
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_super_algebra_basic() {
        let basis = vec![GradedElement::even(1.0, "1"), GradedElement::odd(1.0, "θ")];
        let mut alg = SuperAlgebra::new("Λ(θ)", basis);
        alg.set_product(0, 0, 1.0, "1");
        alg.set_product(0, 1, 1.0, "θ");
        alg.set_product(1, 0, 1.0, "θ");
        alg.set_product(1, 1, 0.0, "0"); // θ² = 0

        assert!(alg.is_supercommutative());
        let prod = alg.multiply(1, 1).unwrap();
        assert!(prod.0.abs() < 1e-10);
    }

    #[test]
    fn test_super_algebra_grassmann2() {
        let basis = vec![
            GradedElement::even(1.0, "1"),
            GradedElement::odd(1.0, "θ₁"),
            GradedElement::odd(1.0, "θ₂"),
            GradedElement::even(1.0, "θ₁θ₂"),
        ];
        let mut alg = SuperAlgebra::new("Λ(θ₁,θ₂)", basis);
        // Identity
        alg.set_product(0, 0, 1.0, "1");
        alg.set_product(0, 1, 1.0, "θ₁");
        alg.set_product(0, 2, 1.0, "θ₂");
        alg.set_product(1, 0, 1.0, "θ₁");
        alg.set_product(2, 0, 1.0, "θ₂");
        // θ₁² = 0
        alg.set_product(1, 1, 0.0, "0");
        alg.set_product(2, 2, 0.0, "0");
        // θ₁θ₂ and θ₂θ₁ = -θ₁θ₂
        alg.set_product(1, 2, 1.0, "θ₁θ₂");
        alg.set_product(2, 1, -1.0, "-θ₁θ₂");

        assert!(alg.is_supercommutative());
    }
}
