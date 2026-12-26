//! Ternary Coordination Algebra
//!
//! Formalizes {-1, 0, +1} as a coordination algebra with ternary matrices,
//! a linear consensus step mod 3, and balanced ternary.

// `add`, `mul` and friends are plain methods on purpose.
#![allow(clippy::should_implement_trait)]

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

/// Compiles the README examples as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;
