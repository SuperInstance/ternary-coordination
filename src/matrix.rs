//! Ternary matrices over Z/3Z.
//!
//! Supports multiplication, transpose, determinant, inverse (when it exists),
//! and row reduction over the ternary field.

use crate::ternary::Ternary;
use serde::{Deserialize, Serialize};

/// A matrix with ternary entries.
/// Largest number of rows or of columns a matrix may have.
pub const MAX_DIM: usize = 1024;

/// A dense row-major matrix over Z/3Z.
///
/// The fields are public; a matrix whose `data` does not hold `rows * cols`
/// entries, or that is larger than [`MAX_DIM`], is rejected by every operation
/// that could otherwise read out of bounds.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "RawMatrix")]
pub struct TernaryMatrix {
    /// Number of rows.
    pub rows: usize,
    /// Number of columns.
    pub cols: usize,
    /// Entries, row by row.
    pub data: Vec<Ternary>,
}

#[derive(Deserialize)]
struct RawMatrix {
    rows: usize,
    cols: usize,
    data: Vec<Ternary>,
}

impl TryFrom<RawMatrix> for TernaryMatrix {
    type Error = String;

    fn try_from(raw: RawMatrix) -> Result<Self, String> {
        TernaryMatrix::from_vec(raw.rows, raw.cols, raw.data)
            .ok_or_else(|| "matrix shape does not match its data or is too large".to_string())
    }
}

/// Gauss-Jordan elimination over Z/3Z, taking pivots from the first
/// `pivot_cols` columns. Returns the rank and, for use when the matrix is square
/// with full rank, the determinant.
fn reduce(data: &mut [Ternary], rows: usize, cols: usize, pivot_cols: usize) -> (usize, Ternary) {
    let mut rank = 0;
    let mut det = Ternary::Pos;
    for col in 0..pivot_cols {
        let Some(p) = (rank..rows).find(|&r| !data[r * cols + col].is_zero()) else {
            continue;
        };
        if p != rank {
            for c in 0..cols {
                data.swap(p * cols + c, rank * cols + c);
            }
            det = det.neg();
        }
        let pivot = data[rank * cols + col];
        det = det.mul(pivot);
        for c in 0..cols {
            // 1 and -1 are their own inverses.
            data[rank * cols + c] = data[rank * cols + c].mul(pivot);
        }
        for r in 0..rows {
            let factor = data[r * cols + col];
            if r == rank || factor.is_zero() {
                continue;
            }
            for c in 0..cols {
                data[r * cols + c] = data[r * cols + c].sub(factor.mul(data[rank * cols + c]));
            }
        }
        rank += 1;
    }
    (rank, det)
}

impl TernaryMatrix {
    /// Whether the shape matches the data and is within [`MAX_DIM`].
    pub fn is_valid(&self) -> bool {
        self.rows <= MAX_DIM && self.cols <= MAX_DIM && self.data.len() == self.rows * self.cols
    }

    /// The zero matrix, or `None` if a side exceeds [`MAX_DIM`].
    pub fn zeros(rows: usize, cols: usize) -> Option<Self> {
        if rows > MAX_DIM || cols > MAX_DIM {
            return None;
        }
        Some(TernaryMatrix {
            rows,
            cols,
            data: vec![Ternary::Zero; rows * cols],
        })
    }

    /// The `n x n` identity, or `None` if `n` exceeds [`MAX_DIM`].
    pub fn identity(n: usize) -> Option<Self> {
        let mut m = Self::zeros(n, n)?;
        for i in 0..n {
            m.data[i * n + i] = Ternary::Pos;
        }
        Some(m)
    }

    /// A matrix from row-major entries; `None` if the shape does not fit.
    pub fn from_vec(rows: usize, cols: usize, data: Vec<Ternary>) -> Option<Self> {
        let m = TernaryMatrix { rows, cols, data };
        m.is_valid().then_some(m)
    }

    /// Like [`Self::from_vec`], reducing each integer mod 3.
    pub fn from_i32_slice(rows: usize, cols: usize, vals: &[i32]) -> Option<Self> {
        Self::from_vec(
            rows,
            cols,
            vals.iter().map(|&v| Ternary::from_i32(v)).collect(),
        )
    }

    /// The entry at `(r, c)`, or `None` if there is none.
    pub fn get(&self, r: usize, c: usize) -> Option<Ternary> {
        if r >= self.rows || c >= self.cols {
            return None;
        }
        self.data.get(r.checked_mul(self.cols)? + c).copied()
    }

    /// Set the entry at `(r, c)`. Returns `false` if there is no such entry.
    pub fn set(&mut self, r: usize, c: usize, v: Ternary) -> bool {
        if r >= self.rows || c >= self.cols {
            return false;
        }
        let index = r.checked_mul(self.cols).map(|i| i + c);
        match index.and_then(|i| self.data.get_mut(i)) {
            Some(entry) => {
                *entry = v;
                true
            }
            None => false,
        }
    }

    /// The transpose.
    pub fn transpose(&self) -> Option<Self> {
        if !self.is_valid() {
            return None;
        }
        let mut data = Vec::with_capacity(self.data.len());
        for c in 0..self.cols {
            for r in 0..self.rows {
                data.push(self.data[r * self.cols + c]);
            }
        }
        Self::from_vec(self.cols, self.rows, data)
    }

    /// The matrix product mod 3.
    pub fn mul(&self, other: &TernaryMatrix) -> Option<TernaryMatrix> {
        if !self.is_valid() || !other.is_valid() || self.cols != other.rows {
            return None;
        }
        let mut result = Self::zeros(self.rows, other.cols)?;
        for r in 0..self.rows {
            for c in 0..other.cols {
                let mut sum = Ternary::Zero;
                for k in 0..self.cols {
                    sum = sum.add(self.data[r * self.cols + k].mul(other.data[k * other.cols + c]));
                }
                result.data[r * other.cols + c] = sum;
            }
        }
        Some(result)
    }

    /// Every entry multiplied by `s`.
    pub fn scale(&self, s: Ternary) -> Self {
        TernaryMatrix {
            rows: self.rows,
            cols: self.cols,
            data: self.data.iter().map(|&v| v.mul(s)).collect(),
        }
    }

    /// The entrywise sum mod 3.
    pub fn add(&self, other: &TernaryMatrix) -> Option<TernaryMatrix> {
        if !self.is_valid() || self.rows != other.rows || self.cols != other.cols {
            return None;
        }
        if !other.is_valid() {
            return None;
        }
        let data = self.data.iter().zip(&other.data).map(|(&a, &b)| a.add(b));
        Self::from_vec(self.rows, self.cols, data.collect())
    }

    /// The determinant over Z/3Z, by elimination. `None` if not square.
    pub fn determinant(&self) -> Option<Ternary> {
        if !self.is_valid() || !self.is_square() {
            return None;
        }
        let mut data = self.data.clone();
        let (rank, det) = reduce(&mut data, self.rows, self.cols, self.cols);
        Some(if rank == self.rows {
            det
        } else {
            Ternary::Zero
        })
    }

    /// The inverse over Z/3Z. `None` if not square or singular.
    pub fn inverse(&self) -> Option<TernaryMatrix> {
        if !self.is_valid() || !self.is_square() {
            return None;
        }
        let n = self.rows;
        let mut augmented = vec![Ternary::Zero; 2 * n * n];
        for r in 0..n {
            augmented[2 * n * r..2 * n * r + n].copy_from_slice(&self.data[n * r..n * r + n]);
            augmented[2 * n * r + n + r] = Ternary::Pos;
        }
        let (rank, _) = reduce(&mut augmented, n, 2 * n, n);
        if rank < n {
            return None;
        }
        let data = (0..n).flat_map(|r| augmented[2 * n * r + n..2 * n * (r + 1)].to_vec());
        Self::from_vec(n, n, data.collect())
    }

    /// The reduced row echelon form and the rank.
    pub fn row_echelon(&self) -> Option<(TernaryMatrix, usize)> {
        if !self.is_valid() {
            return None;
        }
        let mut m = self.clone();
        let (rank, _) = reduce(&mut m.data, self.rows, self.cols, self.cols);
        Some((m, rank))
    }

    /// Whether `rows == cols`.
    pub fn is_square(&self) -> bool {
        self.rows == self.cols
    }
}

impl std::fmt::Display for TernaryMatrix {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if !self.is_valid() {
            return writeln!(f, "[invalid matrix]");
        }
        for r in 0..self.rows {
            let row: Vec<String> = (0..self.cols)
                .map(|c| format!("{:>3}", self.data[r * self.cols + c]))
                .collect();
            writeln!(f, "[{}]", row.join(" "))?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_identity_mul() {
        let id = TernaryMatrix::identity(3).unwrap();
        let a = TernaryMatrix::from_i32_slice(3, 3, &[1, -1, 0, 0, 1, 1, -1, 0, 1]).unwrap();
        assert_eq!(id.mul(&a).unwrap(), a);
        assert_eq!(a.mul(&id).unwrap(), a);
    }

    #[test]
    fn test_matrix_multiply_2x2() {
        let a = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, 0, 1]).unwrap();
        let b = TernaryMatrix::from_i32_slice(2, 2, &[1, 0, -1, 1]).unwrap();
        // [1 1] * [1  0] = [1+(-1)  0+1] = [0 1]
        // [0 1]   [-1 1]   [0+(-1)  0+1]   [-1 1]
        let c = a.mul(&b).unwrap();
        assert_eq!(c.get(0, 0).unwrap(), Ternary::Zero);
        assert_eq!(c.get(0, 1).unwrap(), Ternary::Pos);
        assert_eq!(c.get(1, 0).unwrap(), Ternary::Neg);
        assert_eq!(c.get(1, 1).unwrap(), Ternary::Pos);
    }

    #[test]
    fn test_transpose() {
        let a = TernaryMatrix::from_i32_slice(2, 3, &[1, -1, 0, 0, 1, 1]).unwrap();
        let t = a.transpose().unwrap();
        assert_eq!(t.rows, 3);
        assert_eq!(t.cols, 2);
        assert_eq!(t.get(0, 0).unwrap(), Ternary::Pos);
        assert_eq!(t.get(1, 0).unwrap(), Ternary::Neg);
        assert_eq!(t.get(2, 0).unwrap(), Ternary::Zero);
        assert_eq!(t.get(0, 1).unwrap(), Ternary::Zero);
        assert_eq!(t.get(1, 1).unwrap(), Ternary::Pos);
        assert_eq!(t.get(2, 1).unwrap(), Ternary::Pos);
    }

    #[test]
    fn test_double_transpose() {
        let a = TernaryMatrix::from_i32_slice(2, 3, &[1, -1, 0, 0, 1, 1]).unwrap();
        assert_eq!(a.transpose().unwrap().transpose().unwrap(), a);
    }

    #[test]
    fn test_determinant_2x2() {
        // det [1 1] = 1*1 - 1*(-1) = 1+1 = -1 (mod 3)
        //     [-1 1]
        let m = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, -1, 1]).unwrap();
        assert_eq!(m.determinant(), Some(Ternary::Neg)); // 1 - (-1) = 2 ≡ -1

        // det [1 0] = 1
        //     [0 1]
        let id2 = TernaryMatrix::identity(2).unwrap();
        assert_eq!(id2.determinant(), Some(Ternary::Pos));

        // Singular: det [1 1] = 1*(-1) - 1*1 = -1-1 = 1 (mod 3)... wait
        // [1 1]: det = 1*(-1) - 1*1 = -1-1 = -2 = 1 (mod 3)
        let sing = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, 1, -1]).unwrap();
        assert_eq!(sing.determinant(), Some(Ternary::Pos)); // 1*(-1) - 1*1 = -2 ≡ 1
    }

    #[test]
    fn test_determinant_3x3() {
        let id3 = TernaryMatrix::identity(3).unwrap();
        assert_eq!(id3.determinant(), Some(Ternary::Pos));

        // [1 1 1]
        // [1 0 1]
        // [0 1 0]
        // det = 1*(0*0 - 1*1) - 1*(1*0 - 1*0) + 1*(1*1 - 0*0)
        //     = 1*(-1) - 1*(0) + 1*(1) = -1 + 0 + 1 = 0
        let m = TernaryMatrix::from_i32_slice(3, 3, &[1, 1, 1, 1, 0, 1, 0, 1, 0]).unwrap();
        assert_eq!(m.determinant(), Some(Ternary::Zero));
    }

    #[test]
    fn test_inverse_2x2() {
        // [1 1] has det = -1, inverse of -1 is -1
        // [-1 1]
        let m = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, -1, 1]).unwrap();
        let inv = m.inverse().expect("should be invertible");
        let product = m.mul(&inv).unwrap();
        assert_eq!(product, TernaryMatrix::identity(2).unwrap());
    }

    #[test]
    fn test_inverse_singular() {
        // All-zeros matrix is singular
        let m = TernaryMatrix::zeros(2, 2).unwrap();
        assert!(m.inverse().is_none());
    }

    #[test]
    fn test_row_echelon_identity() {
        let id = TernaryMatrix::identity(3).unwrap();
        let (reduced, rank) = id.row_echelon().unwrap();
        assert_eq!(rank, 3);
        assert_eq!(reduced, id);
    }

    #[test]
    fn test_row_echelon_reduces() {
        // [1 1] → R2 = R2 - R1 = [0 0]. Rank 1.
        // [1 1]
        // In Z/3Z: R2 - R1 means subtracting, which is same as adding neg.
        let m = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, 1, 1]).unwrap();
        let (reduced, rank) = m.row_echelon().unwrap();
        assert_eq!(rank, 1);
        // Row 0 should be [1 1] (pivot at col 0, but col 1 = 1, not zero because
        // row echelon doesn't guarantee reduced form for non-trivial row)
        // Actually, our algorithm eliminates BOTH above and below.
        // R1 is [1 1]. Pivot = 1 at (0,0). Scale row by inv(1)=1.
        // R2 = R2 - 1*R1 = [1-1, 1-1] = [0, 0].
        assert_eq!(reduced.get(0, 0).unwrap(), Ternary::Pos);
        // After normalization: R1 has pivot at col 0, no more pivots.
        assert_eq!(reduced.get(1, 0).unwrap(), Ternary::Zero);
        assert_eq!(reduced.get(1, 1).unwrap(), Ternary::Zero);
    }

    #[test]
    fn test_row_echelon_2x3() {
        // [1 0 1] → R2 = R2 - R1
        // [1 0 -1]  → [0 0 1-(-1)] = [0 0 -1] since 1-(-1)=2≡-1
        // But our algorithm also eliminates above: R1 = R1 - 1*R2
        // [1 0 1] → [1 0 1-1*(-1)] = [1 0 1+(-1)] ... wait, the algorithm
        // only eliminates below, not above (row echelon, not RREF).
        // Actually looking at the code, it eliminates both above AND below.
        // So this is actually RREF.
        let m = TernaryMatrix::from_i32_slice(2, 3, &[1, 0, 1, 1, 0, -1]).unwrap();
        let (reduced, rank) = m.row_echelon().unwrap();
        assert_eq!(rank, 2);
        assert_eq!(reduced.get(0, 0).unwrap(), Ternary::Pos);
        assert_eq!(reduced.get(1, 2).unwrap(), Ternary::Pos);
    }

    #[test]
    fn test_matrix_add() {
        let a = TernaryMatrix::from_i32_slice(2, 2, &[1, 0, -1, 1]).unwrap();
        let b = TernaryMatrix::from_i32_slice(2, 2, &[1, 1, 1, 0]).unwrap();
        let c = a.add(&b).unwrap();
        assert_eq!(c.get(0, 0).unwrap(), Ternary::Neg); // 1+1 = -1
        assert_eq!(c.get(0, 1).unwrap(), Ternary::Pos);
        assert_eq!(c.get(1, 0).unwrap(), Ternary::Zero);
        assert_eq!(c.get(1, 1).unwrap(), Ternary::Pos);
    }

    #[test]
    fn test_scale() {
        let m = TernaryMatrix::from_i32_slice(2, 2, &[1, -1, 0, 1]).unwrap();
        let s = m.scale(Ternary::Neg);
        assert_eq!(s.get(0, 0).unwrap(), Ternary::Neg);
        assert_eq!(s.get(0, 1).unwrap(), Ternary::Pos);
        assert_eq!(s.get(1, 0).unwrap(), Ternary::Zero);
        assert_eq!(s.get(1, 1).unwrap(), Ternary::Neg);
    }
}
