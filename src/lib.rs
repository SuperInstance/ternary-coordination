//! Ternary Coordination Algebra
//!
//! Formalizes {-1, 0, +1} as a coordination algebra with ternary matrices,
//! ternary consensus, and provable convergence.

pub mod algebra;
pub mod balance;
pub mod consensus;
pub mod matrix;
pub mod spectrum;
pub mod ternary;

pub use algebra::TernaryRing;
pub use balance::BalancedTernary;
pub use consensus::ConsensusState;
pub use matrix::TernaryMatrix;
pub use ternary::Ternary;
