//! Ternary matrix eigenvalues over the complex numbers.
//!
//! These describe the matrix over the reals, not the mod-3 consensus step.
//! We lift ternary matrices to complex number matrices and compute eigenvalues
//! using the characteristic polynomial.

use crate::matrix::TernaryMatrix;

/// A complex number (f64).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub fn new(re: f64, im: f64) -> Self {
        Complex { re, im }
    }
    pub fn real(r: f64) -> Self {
        Complex { re: r, im: 0.0 }
    }
    pub fn zero() -> Self {
        Complex { re: 0.0, im: 0.0 }
    }

    pub fn add(self, other: Self) -> Self {
        Complex {
            re: self.re + other.re,
            im: self.im + other.im,
        }
    }
    pub fn sub(self, other: Self) -> Self {
        Complex {
            re: self.re - other.re,
            im: self.im - other.im,
        }
    }
    pub fn mul(self, other: Self) -> Self {
        Complex {
            re: self.re * other.re - self.im * other.im,
            im: self.re * other.im + self.im * other.re,
        }
    }
    pub fn scale(self, s: f64) -> Self {
        Complex {
            re: self.re * s,
            im: self.im * s,
        }
    }
    pub fn abs(self) -> f64 {
        (self.re * self.re + self.im * self.im).sqrt()
    }
    pub fn conj(self) -> Self {
        Complex {
            re: self.re,
            im: -self.im,
        }
    }
}

impl std::fmt::Display for Complex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.im.abs() < 1e-10 {
            write!(f, "{:.6}", self.re)
        } else if self.re.abs() < 1e-10 {
            write!(f, "{:.6}i", self.im)
        } else {
            write!(f, "{:.6}{:+.6}i", self.re, self.im)
        }
    }
}

/// Why a spectrum could not be computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpectrumError {
    /// The matrix is not square.
    NotSquare,
    /// Only matrices up to 3 x 3 are supported; holds the size given.
    Unsupported(usize),
    /// The data does not match the shape.
    Malformed,
}

impl std::fmt::Display for SpectrumError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SpectrumError::NotSquare => write!(f, "matrix is not square"),
            SpectrumError::Unsupported(n) => {
                write!(f, "{n} x {n} is not supported (at most 3 x 3)")
            }
            SpectrumError::Malformed => write!(f, "matrix data does not match its shape"),
        }
    }
}

impl std::error::Error for SpectrumError {}

/// The entries read as the real numbers -1, 0 and 1.
pub fn to_complex_matrix(m: &TernaryMatrix) -> Vec<Vec<Complex>> {
    m.data
        .chunks(m.cols.max(1))
        .map(|row| {
            row.iter()
                .map(|t| Complex::real(f64::from(t.to_i32())))
                .collect()
        })
        .collect()
}

/// Eigenvalues, with multiplicity, of the matrix read over the real numbers
/// (not mod 3). Sizes up to 3 x 3.
pub fn eigenvalues(m: &TernaryMatrix) -> Result<Vec<Complex>, SpectrumError> {
    let n = m.rows;
    if n != m.cols {
        return Err(SpectrumError::NotSquare);
    }
    if n > 3 {
        return Err(SpectrumError::Unsupported(n));
    }
    if !m.is_valid() {
        return Err(SpectrumError::Malformed);
    }
    let e = |r: usize, c: usize| i64::from(m.data[r * n + c].to_i32());
    Ok(match n {
        0 => vec![],
        1 => vec![Complex::real(e(0, 0) as f64)],
        2 => solve_quadratic(-(e(0, 0) + e(1, 1)), e(0, 0) * e(1, 1) - e(0, 1) * e(1, 0)),
        _ => {
            let minor = |a: usize, b: usize| e(a, a) * e(b, b) - e(a, b) * e(b, a);
            let det = e(0, 0) * (e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1))
                - e(0, 1) * (e(1, 0) * e(2, 2) - e(1, 2) * e(2, 0))
                + e(0, 2) * (e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0));
            solve_cubic(
                -(e(0, 0) + e(1, 1) + e(2, 2)),
                minor(0, 1) + minor(0, 2) + minor(1, 2),
                -det,
            )
        }
    })
}

/// Roots of `x^2 + b x + c`.
fn solve_quadratic(b: i64, c: i64) -> Vec<Complex> {
    quadratic_roots(b as f64, c as f64)
}

fn quadratic_roots(b: f64, c: f64) -> Vec<Complex> {
    let disc = b * b - 4.0 * c;
    let root = disc.abs().sqrt() / 2.0;
    if disc >= 0.0 {
        vec![
            Complex::real(-b / 2.0 + root),
            Complex::real(-b / 2.0 - root),
        ]
    } else {
        vec![Complex::new(-b / 2.0, root), Complex::new(-b / 2.0, -root)]
    }
}

/// Roots of `x^3 + p x^2 + q x + r` for small integers, so that repeated roots
/// can be recognised exactly.
fn solve_cubic(p: i64, q: i64, r: i64) -> Vec<Complex> {
    let disc = p * p * q * q - 4 * q * q * q - 4 * p * p * p * r - 27 * r * r + 18 * p * q * r;
    if disc == 0 {
        let spread = p * p - 3 * q;
        if spread == 0 {
            return vec![Complex::real(-p as f64 / 3.0); 3];
        }
        let double = (9 * r - p * q) as f64 / (2 * spread) as f64;
        let single = (4 * p * q - 9 * r - p * p * p) as f64 / spread as f64;
        return vec![
            Complex::real(double),
            Complex::real(double),
            Complex::real(single),
        ];
    }
    // One real root by bisection inside Cauchy's bound, then deflate.
    let (p, q, r) = (p as f64, q as f64, r as f64);
    let value = |x: f64| ((x + p) * x + q) * x + r;
    let mut high = 1.0 + p.abs().max(q.abs()).max(r.abs());
    let mut low = -high;
    for _ in 0..200 {
        let middle = (low + high) / 2.0;
        if value(middle) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let first = if value(low).abs() < value(high).abs() {
        low
    } else {
        high
    };
    let mut roots = vec![Complex::real(first)];
    roots.extend(quadratic_roots(p + first, q + first * (p + first)));
    roots
}

/// The largest absolute eigenvalue (0 for the empty matrix).
pub fn spectral_radius(m: &TernaryMatrix) -> Result<f64, SpectrumError> {
    Ok(eigenvalues(m)?
        .iter()
        .map(|e| e.abs())
        .fold(0.0_f64, f64::max))
}

/// Whether the powers of the matrix, **over the real numbers**, approach a
/// nonzero limit: 1 is an eigenvalue with as many eigenvectors as its
/// multiplicity, and every other eigenvalue is smaller than 1 in absolute value.
///
/// This says nothing about [`crate::ConsensusState`], which computes mod 3.
pub fn converges(m: &TernaryMatrix) -> Result<bool, SpectrumError> {
    let eigs = eigenvalues(m)?;
    let is_one = |e: &Complex| e.sub(Complex::real(1.0)).abs() < 1e-9;
    let ones = eigs.iter().filter(|e| is_one(e)).count();
    let rest_shrinks = eigs.iter().all(|e| is_one(e) || e.abs() < 1.0 - 1e-9);
    Ok(ones > 0 && rest_shrinks && m.rows - rank_of_minus_identity(m) == ones)
}

/// Rank of `W - I` over the rationals, by fraction-free elimination.
fn rank_of_minus_identity(m: &TernaryMatrix) -> usize {
    let n = m.rows;
    let mut a: Vec<Vec<i64>> = (0..n)
        .map(|r| {
            (0..n)
                .map(|c| i64::from(m.data[r * n + c].to_i32()) - i64::from(r == c))
                .collect()
        })
        .collect();
    let mut rank = 0;
    for col in 0..n {
        let Some(p) = (rank..n).find(|&r| a[r][col] != 0) else {
            continue;
        };
        a.swap(p, rank);
        for r in rank + 1..n {
            let factor = a[r][col];
            for c in 0..n {
                a[r][c] = a[r][c] * a[rank][col] - a[rank][c] * factor;
            }
        }
        rank += 1;
    }
    rank
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_identity_eigenvalues() {
        let id = TernaryMatrix::identity(2).unwrap();
        let eigs = eigenvalues(&id).unwrap();
        assert_eq!(eigs.len(), 2);
        for e in &eigs {
            assert!((e.re - 1.0).abs() < 1e-6, "expected 1, got {}", e);
        }
    }

    #[test]
    fn test_zero_matrix_eigenvalues() {
        let z = TernaryMatrix::zeros(2, 2).unwrap();
        let eigs = eigenvalues(&z).unwrap();
        for e in &eigs {
            assert!(e.re.abs() < 1e-6, "expected 0, got {}", e);
        }
    }

    #[test]
    fn test_spectral_radius_identity() {
        let id = TernaryMatrix::identity(2).unwrap();
        let sr = spectral_radius(&id).unwrap();
        assert!((sr - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_3x3_eigenvalues() {
        let id = TernaryMatrix::identity(3).unwrap();
        let eigs = eigenvalues(&id).unwrap();
        assert_eq!(eigs.len(), 3);
        for e in &eigs {
            assert!((e.re - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn test_complex_arithmetic() {
        let a = Complex::new(1.0, 2.0);
        let b = Complex::new(3.0, 4.0);
        let sum = a.add(b);
        assert!((sum.re - 4.0).abs() < 1e-10);
        assert!((sum.im - 6.0).abs() < 1e-10);

        let prod = a.mul(b);
        assert!((prod.re - (-5.0)).abs() < 1e-10);
        assert!((prod.im - 10.0).abs() < 1e-10);
    }

    #[test]
    fn test_complex_abs() {
        let z = Complex::new(3.0, 4.0);
        assert!((z.abs() - 5.0).abs() < 1e-10);
    }

    #[test]
    fn test_to_complex_matrix() {
        let m = TernaryMatrix::from_i32_slice(2, 2, &[1, -1, 0, 1]).unwrap();
        let cm = to_complex_matrix(&m);
        assert!((cm[0][0].re - 1.0).abs() < 1e-10);
        assert!((cm[0][1].re - (-1.0)).abs() < 1e-10);
        assert!((cm[1][0].re - 0.0).abs() < 1e-10);
        assert!((cm[1][1].re - 1.0).abs() < 1e-10);
    }
}
