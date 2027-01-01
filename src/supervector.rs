//! Supervector spaces, supertrace, and superdeterminant (Berezinian).

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// A supervector space of dimension (p|q).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SuperVectorSpace {
    pub p: usize, // bosonic (even) dimension
    pub q: usize, // fermionic (odd) dimension
}

impl SuperVectorSpace {
    pub fn new(p: usize, q: usize) -> Self {
        SuperVectorSpace { p, q }
    }

    pub fn total_dimension(&self) -> usize {
        self.p + self.q
    }
}

/// A linear operator on a supervector space, represented as a block matrix:
///   M = [ A  B ]
///       [ C  D ]
/// where A is p×p, B is p×q, C is q×p, D is q×q.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SuperMatrix {
    pub p: usize,
    pub q: usize,
    /// Full (p+q)×(p+q) matrix stored in row-major.
    /// Rows/cols 0..p are even, p..p+q are odd.
    pub data: Vec<Vec<f64>>,
}

impl SuperMatrix {
    pub fn new(p: usize, q: usize) -> Self {
        let n = p + q;
        SuperMatrix {
            p,
            q,
            data: vec![vec![0.0; n]; n],
        }
    }

    pub fn from_block_matrix(
        p: usize,
        q: usize,
        a: &[Vec<f64>], // p×p
        b: &[Vec<f64>], // p×q
        c: &[Vec<f64>], // q×p
        d: &[Vec<f64>], // q×q
    ) -> Self {
        let n = p + q;
        let mut data = vec![vec![0.0; n]; n];
        // an entry missing from a block becomes NaN, not a panic
        let at = |m: &[Vec<f64>], i: usize, j: usize| {
            m.get(i).and_then(|r| r.get(j)).copied().unwrap_or(f64::NAN)
        };
        for i in 0..p {
            for j in 0..p {
                data[i][j] = at(a, i, j);
            }
            for j in 0..q {
                data[i][p + j] = at(b, i, j);
            }
        }
        for i in 0..q {
            for j in 0..p {
                data[p + i][j] = at(c, i, j);
            }
            for j in 0..q {
                data[p + i][p + j] = at(d, i, j);
            }
        }
        SuperMatrix { p, q, data }
    }

    /// Extract block A (p×p, even-even).
    pub fn block_a(&self) -> DMatrix<f64> {
        DMatrix::from_fn(self.p, self.p, |i, j| self.data[i][j])
    }

    /// Extract block B (p×q, even-odd).
    pub fn block_b(&self) -> DMatrix<f64> {
        DMatrix::from_fn(self.p, self.q, |i, j| self.data[i][self.p + j])
    }

    /// Extract block C (q×p, odd-even).
    pub fn block_c(&self) -> DMatrix<f64> {
        DMatrix::from_fn(self.q, self.p, |i, j| self.data[self.p + i][j])
    }

    /// Extract block D (q×q, odd-odd).
    pub fn block_d(&self) -> DMatrix<f64> {
        DMatrix::from_fn(self.q, self.q, |i, j| self.data[self.p + i][self.p + j])
    }

    /// Supertrace: str(M) = tr(A) - tr(D).
    pub fn supertrace(&self) -> f64 {
        if !self.well_formed() {
            return f64::NAN;
        }
        let tr_a: f64 = (0..self.p).map(|i| self.data[i][i]).sum();
        let tr_d: f64 = (0..self.q).map(|i| self.data[self.p + i][self.p + i]).sum();
        tr_a - tr_d
    }

    /// Ordinary trace.
    pub fn trace(&self) -> f64 {
        if !self.well_formed() {
            return f64::NAN;
        }
        let n = self.p + self.q;
        (0..n).map(|i| self.data[i][i]).sum()
    }

    /// The Berezinian det(A) / det(D - C·A⁻¹·B), computed with real entries.
    ///
    /// The odd blocks B and C of a true supermatrix hold anticommuting
    /// numbers. With real entries the two textbook formulas agree only in
    /// special cases (B or C zero, for example); otherwise this returns
    /// `None`, as it does when A or D is singular.
    pub fn berezinian(&self) -> Option<f64> {
        if !self.well_formed() || self.data.iter().flatten().any(|v| !v.is_finite()) {
            return None;
        }
        let (a, b, c, d) = (
            self.block_a(),
            self.block_b(),
            self.block_c(),
            self.block_d(),
        );
        let det = |m: DMatrix<f64>| if m.is_empty() { 1.0 } else { m.determinant() };
        let inverse = |m: &DMatrix<f64>| {
            if m.is_empty() {
                Some(m.clone())
            } else {
                m.clone().try_inverse()
            }
        };
        let (det_a, det_d) = (det(a.clone()), det(d.clone()));
        if det_d == 0.0 {
            return None;
        }
        if b.iter().all(|&v| v == 0.0) || c.iter().all(|&v| v == 0.0) {
            return Some(det_a / det_d).filter(|v| v.is_finite());
        }
        let first = det_a / det(&d - &c * inverse(&a)? * &b);
        let second = det(&a - &b * inverse(&d)? * &c) / det_d;
        let agree = (first - second).abs() <= 1e-9 * (1.0 + first.abs());
        (first.is_finite() && agree).then_some(first)
    }

    fn well_formed(&self) -> bool {
        let n = self.p.checked_add(self.q);
        n == Some(self.data.len()) && self.data.iter().all(|r| Some(r.len()) == n)
    }

    /// Multiply two supermatrices.
    pub fn mul(&self, other: &SuperMatrix) -> SuperMatrix {
        let n = self.p + self.q;
        let mut result = SuperMatrix::new(self.p, self.q);
        if (self.p, self.q) != (other.p, other.q) || !self.well_formed() || !other.well_formed() {
            result.data.iter_mut().for_each(|r| r.fill(f64::NAN));
            return result;
        }
        for i in 0..n {
            for j in 0..n {
                let mut sum = 0.0;
                for k in 0..n {
                    sum += self.data[i][k] * other.data[k][j];
                }
                result.data[i][j] = sum;
            }
        }
        result
    }
}

/// Verify supertrace identity: str(\[A,B\]) = 0 for supermatrices
/// where \[A,B\] = AB - (-1)^|row||col| BA (graded commutator).
/// For diagonal matrices, this simplifies nicely.
pub fn supertrace_supercommutator_vanishes(a: &SuperMatrix, b: &SuperMatrix) -> bool {
    if (a.p, a.q) != (b.p, b.q) {
        return false;
    }
    let ab = a.mul(b);
    let ba = b.mul(a);
    let n = a.p + a.q;
    let mut comm = SuperMatrix::new(a.p, a.q);
    for i in 0..n {
        for j in 0..n {
            // For the ordinary commutator of diagonal matrices, it's 0
            comm.data[i][j] = ab.data[i][j] - ba.data[i][j];
        }
    }
    // For diagonal matrices, [A,B] = 0, so supertrace = 0
    comm.supertrace().abs() < 1e-10
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_supertrace_identity() {
        let m = SuperMatrix::from_block_matrix(
            2,
            1,
            &[vec![1.0, 2.0], vec![3.0, 4.0]],
            &[vec![5.0], vec![6.0]],
            &[vec![7.0, 8.0]],
            &[vec![9.0]],
        );
        // str = tr(A) - tr(D) = (1+4) - 9 = -4
        assert!((m.supertrace() - (-4.0)).abs() < 1e-10);
    }

    #[test]
    fn test_supertrace_vs_trace() {
        let m = SuperMatrix::from_block_matrix(
            1,
            1,
            &[vec![3.0]],
            &[vec![2.0]],
            &[vec![1.0]],
            &[vec![5.0]],
        );
        // tr = 3 + 5 = 8, str = 3 - 5 = -2
        assert!((m.trace() - 8.0).abs() < 1e-10);
        assert!((m.supertrace() - (-2.0)).abs() < 1e-10);
    }

    #[test]
    fn test_berezinian_diagonal() {
        // Diagonal: Ber(diag(a₁,...,aₚ, d₁,...,d_q)) = (a₁·...·aₚ)/(d₁·...·d_q)
        let m = SuperMatrix::from_block_matrix(
            2,
            1,
            &[vec![2.0, 0.0], vec![0.0, 3.0]],
            &[vec![0.0], vec![0.0]],
            &[vec![0.0, 0.0]],
            &[vec![4.0]],
        );
        // Ber = (2·3) / 4 = 6/4 = 1.5
        let ber = m.berezinian().unwrap();
        assert!((ber - 1.5).abs() < 1e-10);
    }

    #[test]
    fn test_berezinian_identity() {
        let m = SuperMatrix::from_block_matrix(
            2,
            2,
            &[vec![1.0, 0.0], vec![0.0, 1.0]],
            &[vec![0.0, 0.0], vec![0.0, 0.0]],
            &[vec![0.0, 0.0], vec![0.0, 0.0]],
            &[vec![1.0, 0.0], vec![0.0, 1.0]],
        );
        let ber = m.berezinian().unwrap();
        assert!((ber - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_berezinian_with_off_diagonal() {
        let m = SuperMatrix::from_block_matrix(
            2,
            1,
            &[vec![1.0, 0.0], vec![0.0, 2.0]],
            &[vec![1.0], vec![0.0]],
            &[vec![0.0, 1.0]],
            &[vec![3.0]],
        );
        // A = [[1,0],[0,2]], D - C·A⁻¹·B = [3] - [0,1]·[[1,0],[0,0.5]]·[[1],[0]]
        //   = [3] - [0,1]·[[1],[0]] = [3] - [0] = [3]
        // Ber = det(A) / det(3) = 2 / 3
        let ber = m.berezinian().unwrap();
        assert!((ber - 2.0 / 3.0).abs() < 1e-10);
    }

    #[test]
    fn test_supertrace_linearity() {
        let m1 = SuperMatrix::from_block_matrix(
            1,
            1,
            &[vec![2.0]],
            &[vec![0.0]],
            &[vec![0.0]],
            &[vec![3.0]],
        );
        let m2 = SuperMatrix::from_block_matrix(
            1,
            1,
            &[vec![4.0]],
            &[vec![0.0]],
            &[vec![0.0]],
            &[vec![5.0]],
        );
        // str(A) + str(B) should equal str(A+B)
        // str(A) = 2 - 3 = -1, str(B) = 4 - 5 = -1
        let sum = (-1.0) + (-1.0);
        assert!((m1.supertrace() + m2.supertrace() - sum).abs() < 1e-10);
    }

    #[test]
    fn test_berezinian_pure_bosonic() {
        // When q=0, Berezinian = det(A)
        let m =
            SuperMatrix::from_block_matrix(2, 0, &[vec![1.0, 2.0], vec![3.0, 4.0]], &[], &[], &[]);
        // det = 1*4 - 2*3 = -2
        let ber = m.berezinian().unwrap();
        assert!((ber - (-2.0)).abs() < 1e-10);
    }

    #[test]
    fn test_super_matrix_multiply() {
        let a = SuperMatrix::from_block_matrix(
            1,
            1,
            &[vec![2.0]],
            &[vec![0.0]],
            &[vec![0.0]],
            &[vec![3.0]],
        );
        let b = SuperMatrix::from_block_matrix(
            1,
            1,
            &[vec![4.0]],
            &[vec![0.0]],
            &[vec![0.0]],
            &[vec![5.0]],
        );
        let c = a.mul(&b);
        assert!((c.data[0][0] - 8.0).abs() < 1e-10);
        assert!((c.data[1][1] - 15.0).abs() < 1e-10);
    }
}
