//! Superforms: differential forms on supermanifolds.

use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A superform on a supermanifold.
/// Combines ordinary differential forms with Grassmann-odd differentials dθ.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SuperForm {
    pub manifold_dim: (usize, usize), // (p, q)
    /// Components: (form_coefficient_mask, differential_mask) -> value
    /// form_coefficient_mask encodes which coordinates appear in the square-free
    /// monomial coefficient (treated as commuting)
    /// differential_mask encodes which differentials (dx and dθ) appear
    pub components: HashMap<(u64, u64), f64>,
    pub labels: Vec<String>,
}

impl SuperForm {
    pub fn new(p: usize, q: usize) -> Self {
        SuperForm {
            manifold_dim: (p, q),
            components: HashMap::new(),
            labels: vec![],
        }
    }

    /// Add a component: coefficient θ-mask, differential mask, value.
    pub fn add_component(&mut self, coeff_mask: u64, diff_mask: u64, value: f64) {
        *self
            .components
            .entry((coeff_mask, diff_mask))
            .or_insert(0.0) += value;
    }

    /// The exterior derivative of a form whose coefficients are square-free
    /// monomials (`coeff_mask`) in commuting coordinates:
    /// d(x_S dx_D) = sum over k in S, not in D, of dx_k dx_D times x_{S-k}.
    ///
    /// All differentials anticommute, also for the odd directions, so this is
    /// not the super de Rham complex when `q > 0`.
    pub fn exterior_derivative(&self) -> SuperForm {
        let mut result = SuperForm::new(self.manifold_dim.0, self.manifold_dim.1);
        for (&(coeff, diff), &val) in &self.components {
            for k in 0..64u64 {
                let bit = 1u64 << k;
                if coeff & bit != 0 && diff & bit == 0 {
                    // sign from moving dx_k past the differentials below it
                    let sign = if Self::count_bits_below(diff, k) % 2 == 0 {
                        1.0
                    } else {
                        -1.0
                    };
                    result.add_component(coeff ^ bit, diff | bit, sign * val);
                }
            }
        }
        result
    }

    fn count_bits_below(mask: u64, bit: u64) -> u32 {
        if bit >= 64 {
            mask.count_ones()
        } else {
            let below_mask = (1u64 << bit) - 1;
            (mask & below_mask).count_ones()
        }
    }

    /// Wedge product. `None` if the product needs a coordinate squared, which
    /// the square-free coefficients cannot hold.
    pub fn wedge(&self, other: &SuperForm) -> Option<SuperForm> {
        let mut result = SuperForm::new(self.manifold_dim.0, self.manifold_dim.1);
        for (&(c1, d1), &v1) in &self.components {
            for (&(c2, d2), &v2) in &other.components {
                if d1 & d2 != 0 {
                    continue;
                }
                if c1 & c2 != 0 {
                    return None;
                }
                // one swap for each pair (i in d1, j in d2) with i > j
                let swaps: u32 = (0..64u64)
                    .filter(|j| d2 & (1 << j) != 0)
                    .map(|j| d1.count_ones() - Self::count_bits_below(d1, j + 1))
                    .sum();
                let sign = if swaps.is_multiple_of(2) { 1.0 } else { -1.0 };
                result.add_component(c1 | c2, d1 | d2, sign * v1 * v2);
            }
        }
        Some(result)
    }

    /// Form degree (number of differentials).
    pub fn degree(&self) -> Option<u32> {
        let degrees: std::collections::HashSet<u32> = self
            .components
            .keys()
            .map(|(_, d)| d.count_ones())
            .collect();
        if degrees.len() == 1 {
            Some(*degrees.iter().next().unwrap())
        } else {
            None
        }
    }
}

/// The volume form dx1..dxp dθ1..dθq, on at most 64 directions.
pub fn volume_form(p: usize, q: usize) -> SuperForm {
    let mut f = SuperForm::new(p, q);
    let total = p.saturating_add(q).min(64);
    let diff_mask = if total == 64 {
        u64::MAX
    } else {
        (1u64 << total) - 1
    };
    f.add_component(0, diff_mask, 1.0);
    f
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_superform_creation() {
        let mut f = SuperForm::new(2, 2);
        f.add_component(0, 0b01, 1.0); // dx₁
        assert_eq!(f.degree(), Some(1));
    }

    #[test]
    fn test_superform_wedge() {
        let mut f1 = SuperForm::new(2, 0);
        f1.add_component(0, 0b01, 1.0); // dx₁
        let mut f2 = SuperForm::new(2, 0);
        f2.add_component(0, 0b10, 1.0); // dx₂
        let f12 = f1.wedge(&f2).unwrap();
        assert!(f12.components.contains_key(&(0, 0b11)));
    }

    #[test]
    fn test_exterior_derivative() {
        let mut f = SuperForm::new(1, 1);
        f.add_component(0b01, 0, 1.0); // the function x0
        let df = f.exterior_derivative();
        assert!(!df.components.is_empty());
    }

    #[test]
    fn test_volume_form() {
        let vol = volume_form(2, 2);
        assert_eq!(vol.degree(), Some(4));
    }
}
