use ternary_coordination::consensus::fully_connected_mixing_matrix;
use ternary_coordination::spectrum::{converges, eigenvalues, Complex, SpectrumError};
use ternary_coordination::{ConsensusState, Ternary, TernaryMatrix};

fn matrix(n: usize, v: &[i32]) -> TernaryMatrix {
    TernaryMatrix::from_i32_slice(n, n, v).unwrap()
}

fn has_root(roots: &[Complex], re: f64, im: f64) -> bool {
    roots
        .iter()
        .any(|z| z.sub(Complex::new(re, im)).abs() < 1e-9)
}

#[test]
fn cyclic_permutation_has_the_cube_roots_of_unity() {
    let w = matrix(3, &[0, 1, 0, 0, 0, 1, 1, 0, 0]);
    let roots = eigenvalues(&w).unwrap();
    let s = 3f64.sqrt() / 2.0;
    assert!(has_root(&roots, 1.0, 0.0));
    assert!(has_root(&roots, -0.5, s));
    assert!(has_root(&roots, -0.5, -s));
    assert!(!converges(&w).unwrap(), "its powers cycle");
}

#[test]
fn eigenvalues_use_the_real_determinant() {
    // All-ones minus the identity: eigenvalues 2, -1, -1; determinant 2.
    let roots = eigenvalues(&matrix(3, &[0, 1, 1, 1, 0, 1, 1, 1, 0])).unwrap();
    assert!(has_root(&roots, 2.0, 0.0));
    assert!(has_root(&roots, -1.0, 0.0));
}

#[test]
fn fully_connected_matrix_agrees_from_every_start() {
    for n in 1..=7u32 {
        let w = fully_connected_mixing_matrix(n as usize).unwrap();
        for code in 0..3i32.pow(n) {
            let votes = (0..n)
                .map(|i| Ternary::from_i32(code / 3i32.pow(i)))
                .collect();
            let mut state = ConsensusState::new(votes);
            let rounds = state.run_to_convergence(&w, 2);
            assert!(matches!(rounds, Some(0 | 1)), "n = {n}, start {code}");
        }
    }
}

#[test]
fn unsupported_sizes_are_errors() {
    let big = TernaryMatrix::identity(4).unwrap();
    assert_eq!(eigenvalues(&big), Err(SpectrumError::Unsupported(4)));
}

#[test]
fn large_determinant_finishes() {
    let m = TernaryMatrix::identity(64).unwrap();
    assert_eq!(m.determinant(), Some(Ternary::Pos));
    assert_eq!(m.inverse(), Some(m.clone()));
}

#[test]
fn a_cycle_is_given_up_at_once() {
    let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Neg]);
    let identity = TernaryMatrix::identity(2).unwrap();
    assert_eq!(state.run_to_convergence(&identity, usize::MAX), None);
    assert!(state.round < 4);
}
