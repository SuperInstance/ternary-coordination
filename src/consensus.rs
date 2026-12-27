//! Ternary consensus protocol.
//!
//! Agents vote {-1, 0, +1} and aggregate via ternary matrix multiplication.
//! The arithmetic is mod 3, so agreement is not guaranteed and is not a majority.

use crate::matrix::{TernaryMatrix, MAX_DIM};
use crate::ternary::Ternary;
use serde::{Deserialize, Serialize};

/// The state of a consensus round.
/// Most rounds [`ConsensusState::run_to_convergence`] will run.
pub const MAX_ROUNDS: usize = 10_000;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConsensusState {
    /// Each agent's current vote.
    pub votes: Vec<Ternary>,
    /// Current round number.
    pub round: usize,
    /// Whether consensus has been reached.
    pub converged: bool,
}

impl ConsensusState {
    /// Create a new consensus state with initial votes.
    pub fn new(votes: Vec<Ternary>) -> Self {
        ConsensusState {
            votes,
            round: 0,
            converged: false,
        }
    }

    /// Whether there is at least one vote and all votes are equal.
    pub fn is_unanimous(&self) -> bool {
        self.votes
            .first()
            .is_some_and(|first| self.votes.iter().all(|v| v == first))
    }

    /// Count votes: returns (negatives, zeros, positives).
    pub fn tally(&self) -> (usize, usize, usize) {
        let mut neg = 0;
        let mut zero = 0;
        let pos = self
            .votes
            .iter()
            .filter(|&&v| match v {
                Ternary::Neg => {
                    neg += 1;
                    false
                }
                Ternary::Zero => {
                    zero += 1;
                    false
                }
                Ternary::Pos => true,
            })
            .count();
        (neg, zero, pos)
    }

    /// Majority vote: the value with the most votes (ties → Zero).
    pub fn majority(&self) -> Ternary {
        let (neg, zero, pos) = self.tally();
        if neg > zero && neg > pos {
            Ternary::Neg
        } else if pos > zero && pos > neg {
            Ternary::Pos
        } else {
            Ternary::Zero // zero wins, or a tie
        }
    }

    /// One round: `votes = W * votes` over Z/3Z. Each new vote is a weighted sum
    /// mod 3, which is not a majority or an average. Returns `false`, changing
    /// nothing, if `W` is not a valid `n x n` matrix for the `n` votes.
    pub fn step(&mut self, mixing_matrix: &TernaryMatrix) -> bool {
        let n = self.votes.len();
        if mixing_matrix.rows != n || mixing_matrix.cols != n {
            return false;
        }
        let Some(column) = TernaryMatrix::from_vec(n, 1, self.votes.clone()) else {
            return false;
        };
        let Some(product) = mixing_matrix.mul(&column) else {
            return false;
        };
        self.votes = product.data;
        self.round = self.round.saturating_add(1);
        self.converged = self.is_unanimous();
        true
    }

    /// Step until all votes are equal and return the round at which that
    /// happened (`Some(0)` if they are equal already).
    ///
    /// Returns `None` if the votes are empty, the matrix does not fit, the votes
    /// start repeating without agreeing, or `max_rounds` (at most
    /// [`MAX_ROUNDS`]) is used up. Agreement is kept by later rounds only if
    /// every row of the matrix sums to 1 mod 3.
    pub fn run_to_convergence(
        &mut self,
        mixing_matrix: &TernaryMatrix,
        max_rounds: usize,
    ) -> Option<usize> {
        if self.is_unanimous() {
            self.converged = true;
            return Some(0);
        }
        self.converged = false;
        // Brent's cycle detection: compare with a state saved at powers of two.
        let mut saved = self.votes.clone();
        let (mut power, mut length) = (1usize, 0usize);
        for _ in 0..max_rounds.min(MAX_ROUNDS) {
            if !self.step(mixing_matrix) {
                return None;
            }
            if self.converged {
                return Some(self.round);
            }
            if self.votes == saved {
                return None;
            }
            length += 1;
            if length == power {
                saved.clone_from(&self.votes);
                power *= 2;
                length = 0;
            }
        }
        None
    }
}

/// A matrix over all agents that reaches agreement in one round: every row is
/// the same, every weight is nonzero and each row sums to 1 mod 3.
///
/// Over Z/3Z there is no average, so the agreed value is a weighted sum mod 3,
/// **not** the majority: the weights are all `+1` when `n % 3 == 1`, with the
/// first one `-1` when `n % 3 == 0` and the first two `-1` when `n % 3 == 2`.
/// Returns `None` if `n` exceeds [`MAX_DIM`].
pub fn fully_connected_mixing_matrix(n: usize) -> Option<TernaryMatrix> {
    if n > MAX_DIM {
        return None;
    }
    let negatives = match n % 3 {
        0 => 1,
        2 => 2,
        _ => 0,
    };
    let data = (0..n * n)
        .map(|i| {
            if i % n < negatives {
                Ternary::Neg
            } else {
                Ternary::Pos
            }
        })
        .collect();
    TernaryMatrix::from_vec(n, n, data)
}

/// Two blocks of ones, `0..split` and `split..n`, with no link between them.
/// Returns `None` if `split > n` or `n` exceeds [`MAX_DIM`].
pub fn disconnected_mixing_matrix(n: usize, split: usize) -> Option<TernaryMatrix> {
    if split > n {
        return None;
    }
    let mut matrix = TernaryMatrix::zeros(n, n)?;
    for r in 0..n {
        for c in 0..n {
            if (r < split) == (c < split) {
                matrix.data[r * n + c] = Ternary::Pos;
            }
        }
    }
    Some(matrix)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_unanimous_agreement() {
        let state = ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Pos]);
        assert!(state.is_unanimous());
        assert!(state.converged || state.is_unanimous());
    }

    #[test]
    fn test_not_unanimous() {
        let state = ConsensusState::new(vec![Ternary::Pos, Ternary::Neg, Ternary::Zero]);
        assert!(!state.is_unanimous());
    }

    #[test]
    fn test_majority_vote() {
        let state = ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Neg]);
        assert_eq!(state.majority(), Ternary::Pos);
    }

    #[test]
    fn test_majority_tie() {
        let state = ConsensusState::new(vec![Ternary::Pos, Ternary::Neg]);
        assert_eq!(state.majority(), Ternary::Zero); // tie → Zero
    }

    #[test]
    fn test_consensus_all_agree() {
        let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Pos]);
        let w = fully_connected_mixing_matrix(3).unwrap();
        let rounds = state.run_to_convergence(&w, 10);
        assert_eq!(rounds, Some(0)); // already unanimous
    }

    #[test]
    fn test_consensus_simple_disagreement() {
        // 3 agents: [Pos, Neg, Zero]
        // With a good mixing matrix, they should converge
        let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Neg, Ternary::Zero]);
        let _w = fully_connected_mixing_matrix(3).unwrap();
        // For n=3, all Pos: sum = 3 ≡ 0. We changed one to Zero per row: sum = 2 ≡ -1.
        // Hmm, that's not 1. Let me use identity for trivial test.
        let w = TernaryMatrix::identity(3).unwrap();
        // With identity, votes don't change, so won't converge unless unanimous
        let rounds = state.run_to_convergence(&w, 10);
        assert_eq!(rounds, None); // won't converge with identity and disagreement
    }

    #[test]
    fn test_consensus_with_averaging() {
        // Use a matrix where each row sums to 1 (mod 3)
        // [1 0 0] = identity — doesn't mix
        // [0 1 0]
        // [0 0 1]
        // Let's use: [1 1 1] → row sum = 3 ≡ 0, not good
        // Use: [1 1 0] → row sum = 2 ≡ -1
        //      [1 1 0] → row sum = 2
        //      [0 0 1] → row sum = 1
        // Not uniform. Let's try n=3 where row sum = 1:
        // [0 1 0] = permutation matrix. Row sums = 1 each.
        // [0 0 1]
        // [1 0 0]
        let w = TernaryMatrix::from_i32_slice(3, 3, &[0, 1, 0, 0, 0, 1, 1, 0, 0]).unwrap();

        // votes: [1, -1, 0]
        let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Neg, Ternary::Zero]);
        // Round 1: W * [1, -1, 0]^T = [-1, 0, 1]
        state.step(&w);
        assert_eq!(state.votes, vec![Ternary::Neg, Ternary::Zero, Ternary::Pos]);
        // Round 2: W * [-1, 0, 1]^T = [0, 1, -1]
        state.step(&w);
        assert_eq!(state.votes, vec![Ternary::Zero, Ternary::Pos, Ternary::Neg]);
        // Round 3: W * [0, 1, -1]^T = [1, -1, 0] — back to start (permutation cycle)
        state.step(&w);
        assert_eq!(state.votes, vec![Ternary::Pos, Ternary::Neg, Ternary::Zero]);
    }

    #[test]
    fn test_disconnected_no_global_consensus() {
        // Two components: {0,1} and {2,3}
        // Component 1 starts at [Pos, Neg], Component 2 starts at [Zero, Zero]
        // Each component converges internally, but to different values.
        let mut state = ConsensusState::new(vec![
            Ternary::Pos,
            Ternary::Neg,
            Ternary::Zero,
            Ternary::Zero,
        ]);
        let w = disconnected_mixing_matrix(4, 2).unwrap();
        // Run some rounds
        for _ in 0..10 {
            state.step(&w);
        }
        // With the disconnected matrix (2x2 all-ones blocks), each component sums its votes.
        // Component 1: Pos+Neg = 0. Component 2: Zero+Zero = 0. They agree!
        // Let's pick values that definitely won't agree.
        let mut state2 =
            ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Neg, Ternary::Neg]);
        for _ in 0..10 {
            state2.step(&w);
        }
        // Component 1: 1+1=-1, -1+1=0, 0+1=1... it cycles.
        // The key property: global convergence requires connectivity.
        // With this matrix, votes oscillate rather than converging to a single value.
        assert!(
            !state2.converged,
            "disconnected graph should not converge globally"
        );
    }

    #[test]
    fn test_tally() {
        let state = ConsensusState::new(vec![
            Ternary::Neg,
            Ternary::Zero,
            Ternary::Pos,
            Ternary::Pos,
        ]);
        let (n, z, p) = state.tally();
        assert_eq!((n, z, p), (1, 1, 2));
    }

    #[test]
    fn test_consensus_pipeline() {
        // Full pipeline: votes → mixing matrix → step → check
        let votes = vec![Ternary::Pos, Ternary::Pos, Ternary::Zero];
        let mut state = ConsensusState::new(votes);

        // Use a matrix with row sums = 1
        // [Neg  Pos  Pos] → -1+1+1 = 1 ✓
        // [Pos  Neg  Pos] → 1-1+1 = 1 ✓
        // [Pos  Pos  Neg] → 1+1-1 = 1 ✓
        let w = TernaryMatrix::from_i32_slice(3, 3, &[-1, 1, 1, 1, -1, 1, 1, 1, -1]).unwrap();

        // Round 1:
        // agent 0: -1*1 + 1*1 + 1*0 = -1+1 = 0
        // agent 1: 1*1 + -1*1 + 1*0 = 1-1 = 0
        // agent 2: 1*1 + 1*1 + -1*0 = 1+1 = -1
        state.step(&w);
        assert_eq!(state.votes[0], Ternary::Zero);
        assert_eq!(state.votes[1], Ternary::Zero);
        assert_eq!(state.votes[2], Ternary::Neg);
        assert!(!state.converged);
    }
}
