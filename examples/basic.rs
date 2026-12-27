fn main() {
    use ternary_coordination::{
        BalancedTernary, ConsensusState, Ternary, TernaryMatrix, TernaryRing,
    };

    // Ternary arithmetic over Z/3Z
    assert_eq!(Ternary::Pos.add(Ternary::Pos), Ternary::Neg); // 1 + 1 = -1 (mod 3)
    assert_eq!(Ternary::Neg.mul(Ternary::Neg), Ternary::Pos); // (-1) × (-1) = +1

    // Negation is an involution: -(-x) = x
    for t in Ternary::all() {
        assert_eq!(t.neg().neg(), t);
    }

    // Ternary matrices
    let a = TernaryMatrix::from_i32_slice(2, 2, &[1, -1, 0, 1]).unwrap();
    let b = TernaryMatrix::from_i32_slice(2, 2, &[1, 0, -1, 1]).unwrap();
    let c = a.mul(&b).unwrap();
    println!("{}", c); // pretty-prints the matrix

    // Determinant and inverse
    let det = a.determinant(); // Some(Ternary::Pos)
    assert_eq!(det, Some(Ternary::Pos));
    let inv = a.inverse();
    println!("inverse exists: {}", inv.is_some()); // Some(TernaryMatrix) — invertible since det ≠ 0

    // Consensus
    let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Zero]);
    assert!(state.is_unanimous() == false);
    let (negs, zeros, poss) = state.tally();
    println!("tally: {negs} neg, {zeros} zero, {poss} pos");

    // Balanced ternary: every i32 has a unique {-1,0,+1} representation
    let bt = BalancedTernary::from_i32(2); // 2 = 1×3 + (-1) → "+-"
    assert_eq!(bt.to_string_msb(), "+-");
    assert_eq!(bt.to_i32(), Some(2)); // roundtrip

    // Verify Z/3Z is a field
    let (all_pass, failures) = TernaryRing::verify_all_axioms();
    assert!(all_pass, "axiom failures: {failures:?}");
    assert!(TernaryRing::is_field());
    assert!(!TernaryRing::has_zero_divisors());
    assert_eq!(TernaryRing::characteristic(), 3);
}
