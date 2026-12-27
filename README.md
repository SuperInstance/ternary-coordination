# ternary-coordination

**Formal {-1, 0, +1} coordination algebra with ternary matrices, consensus and balanced ternary.**

A Rust library that treats the three-valued domain {-1, 0, +1} as a first-class mathematical structure — the finite field **Z/3Z** — and builds a complete coordination framework on top of it: matrices, a linear consensus step, exhaustive axiom checks, spectral analysis, and balanced ternary arithmetic.

This is the mathematical backbone of the [ternary-MUD](https://github.com/SuperInstance) system.

---

## Why Ternary?

Most coordination systems use binary (agree/disagree) or continuous (0–1) values. Ternary adds a third option — **abstain** — that turns out to be remarkably powerful:

- **{-1, 0, +1} ≅ Z/3Z**, the field with three elements, with names that read as signs
- Balanced ternary is **self-documenting**: the sign of a number is the sign of its most significant trit
- The structure is **small enough to exhaustively verify** — all 3³ = 27 ternary triples can be checked

One thing it does **not** give you: arithmetic is modulo 3, so adding votes is not counting them. `1 + 1 = -1`. Use `ConsensusState::majority` when you want a majority.

### Historical Context

**Balanced ternary**, where digits run from -1 to +1 instead of 0 to 2, was the number system of the Soviet **Setun** computer built at Moscow State University in 1958. Donald Knuth wrote in *The Art of Computer Programming*:

> "Perhaps the prettiest number system of all is the balanced ternary notation."

---

## Install

```toml
[dependencies]
ternary-coordination = "0.2"
```

Published versions: see crates.io.

---

## Architecture

```text
ternary-coordination/
├── src/
│   ├── ternary.rs     // The Ternary type {-1, 0, +1} with Z/3Z arithmetic
│   ├── matrix.rs      // Ternary matrices: multiply, determinant, inverse, row reduction
│   ├── consensus.rs   // Ternary linear consensus step mod 3
│   ├── algebra.rs     // Algebraic structures: TernaryRing, TernaryGroup, TernaryModule
│   ├── spectrum.rs    // Eigenvalues and spectral radius over ℂ
│   └── balance.rs     // Balanced ternary representation (i32 ↔ {-1,0,+1}ᵏ)
```

---

## Quick Start

```rust
use ternary_coordination::{Ternary, TernaryMatrix, ConsensusState, BalancedTernary, TernaryRing};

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
let inv = a.inverse();     // Some(TernaryMatrix) — invertible since det ≠ 0

// Consensus
let mut state = ConsensusState::new(vec![Ternary::Pos, Ternary::Pos, Ternary::Zero]);
assert!(state.is_unanimous() == false);
let (negs, zeros, poss) = state.tally();

// Balanced ternary: every i32 has a unique {-1,0,+1} representation
let bt = BalancedTernary::from_i32(2);  // 2 = 1×3 + (-1) → "+-"
assert_eq!(bt.to_string_msb(), "+-");
assert_eq!(bt.to_i32(), Some(2)); // roundtrip

// Verify Z/3Z is a field
let (all_pass, failures) = TernaryRing::verify_all_axioms();
assert!(all_pass);
assert!(TernaryRing::is_field());
assert!(!TernaryRing::has_zero_divisors());
assert_eq!(TernaryRing::characteristic(), 3);
```

---

## Mathematical Foundations

### The Ternary Field Z/3Z

The set {-1, 0, +1} with addition and multiplication modulo 3 forms a **finite field**:

| ⊕ | -1 | 0 | +1 | | × | -1 | 0 | +1 |
|---|----|---|----|-|---|----|---|----|
| **-1** | +1 | -1 | 0 | | **-1** | +1 | 0 | -1 |
| **0** | -1 | 0 | +1 | | **0** | 0 | 0 | 0 |
| **+1** | 0 | +1 | -1 | | **+1** | -1 | 0 | +1 |

Key properties:
- **Characteristic 3**: 1 + 1 + 1 = 0
- **No zero divisors**: if a ≠ 0 and b ≠ 0, then a × b ≠ 0
- **Every nonzero element is invertible**: Pos⁻¹ = Pos, Neg⁻¹ = Neg
- This makes Z/3Z a field — the smallest field other than Z/2Z

### Ternary Matrices

Matrices over Z/3Z (at most 1024 rows and columns) support:
- **Multiplication**: standard matrix product, entries reduced mod 3
- **Determinant**: Gaussian elimination, result in {-1, 0, +1}
- **Inverse**: exists iff determinant ≠ 0, computed by Gauss-Jordan elimination
- **Row reduction**: Gaussian elimination over the ternary field

Z/3Z is a field, so elimination, rank and inverses work as they do over the reals. Results that depend on ordering, length or limits do not carry over.

### Ternary Consensus

*n* agents each hold a ternary value. At each round the votes are multiplied by a mixing matrix *W*:

```text
votes(t+1) = W · votes(t)   (mod 3)
```

This is a linear map on a finite set of states, so from any start it either reaches agreement or falls into a repeating pattern. A connected graph does **not** by itself guarantee agreement. Two facts you can rely on:

1. If every row of *W* sums to 1 mod 3, a unanimous vote stays unanimous.
2. If in addition all rows of *W* are equal, agreement is reached in one round. `fully_connected_mixing_matrix(n)` builds such a matrix; the value agreed on is a weighted sum mod 3, not the majority.

`run_to_convergence` returns `None` when the votes repeat without agreeing or the round limit is reached.

### Balanced Ternary

Every integer has a unique representation as:

$$n = \sum_{i=0}^{k} d_i \cdot 3^i, \quad d_i \in \{-1, 0, +1\}$$

Examples:
| Value | Balanced Ternary |
|-------|-----------------|
| 0 | `0` |
| 1 | `+` |
| -1 | `-` |
| 2 | `+-` (1×3 + (-1) = 2) |
| -2 | `-+` ((-1)×3 + 1 = -2) |
| 5 | `+--` (1×9 + (-1)×3 + (-1) = 5) |
| 14 | `+---` (27 - 9 - 3 - 1 = 14) |

### Spectral Analysis

For matrices up to 3 × 3 the entries can be read as the real numbers -1, 0 and 1 to get complex eigenvalues and the **spectral radius**. These describe the real matrix, not the mod-3 one: they say nothing about whether or how fast the consensus step agrees. Larger or non-square matrices give an error.

---

## Module Reference

### `ternary` — Core Ternary Type

```rust
# use ternary_coordination::{Ternary};
let x = Ternary::Pos;
let y = Ternary::Neg;
assert_eq!(x.add(y), Ternary::Zero);    // 1 + (-1) = 0
assert_eq!(x.mul(y), Ternary::Neg);     // 1 × (-1) = -1
assert_eq!(x.neg(), Ternary::Neg);      // -(+1) = -1
assert_eq!(Ternary::from_i32(5), Ternary::Neg); // 5 mod 3 = 2 ≡ -1
```

### `matrix` — Ternary Matrices

```rust
# use ternary_coordination::{Ternary, TernaryMatrix};
let m = TernaryMatrix::from_i32_slice(3, 3, &[
    1, -1, 0,
    0, 1, 1,
    -1, 0, 1,
]).unwrap();

let det = m.determinant();        // Some(Ternary::Neg)
assert_eq!(det, Some(Ternary::Neg));
let inv = m.inverse();            // Some(TernaryMatrix)
let (rref, rank) = m.row_echelon().unwrap();
let t = m.transpose().unwrap();
let product = m.mul(&inv.unwrap()); // = identity
```

### `consensus` — Consensus Protocol

```rust
# use ternary_coordination::{Ternary, TernaryMatrix, ConsensusState};
let mut state = ConsensusState::new(vec![
    Ternary::Pos, Ternary::Neg, Ternary::Zero,
]);

let mixing = TernaryMatrix::from_i32_slice(3, 3, &[
    -1, 1, 1,
     1, -1, 1,
     1, 1, -1,
]).unwrap();

state.step(&mixing);
println!("Round {}: {:?}", state.round, state.votes);
```

### `algebra` — Algebraic Structures

```rust
# use ternary_coordination::{Ternary, TernaryRing};
# use ternary_coordination::algebra::{AdditiveGroup, MultiplicativeGroup, TernaryGroup};
// Verify all ring axioms mechanically
let (pass, failures) = TernaryRing::verify_all_axioms();
assert!(pass); // no failures!

// Z/3Z is actually a field
assert!(TernaryRing::is_field());
assert_eq!(TernaryRing::characteristic(), 3);

// Group structures
let e = <AdditiveGroup as TernaryGroup>::identity(); // Ternary::Zero
let inv = <MultiplicativeGroup as TernaryGroup>::inv(&Ternary::Neg); // Some(Ternary::Neg)
```

### `spectrum` — Eigenvalue Analysis

```rust
use ternary_coordination::{spectrum, TernaryMatrix};

let m = TernaryMatrix::identity(2).unwrap();
let eigs = spectrum::eigenvalues(&m).unwrap();  // [1.0, 1.0]
let sr = spectrum::spectral_radius(&m).unwrap(); // 1.0
```

### `balance` — Balanced Ternary

```rust
# use ternary_coordination::{BalancedTernary};
let bt = BalancedTernary::from_i32(42);
println!("{}", bt);       // prints balanced ternary digits (MSB first)
assert_eq!(bt.to_i32(), Some(42)); // roundtrip

let a = BalancedTernary::from_i32(10);
let b = BalancedTernary::from_i32(-3);
let sum = a.add(&b);
assert_eq!(sum.to_i32(), Some(7));
```

---

## Testing

The tests cover:

- All 3×3 addition and multiplication combinations
- Negation as involution
- Additive/multiplicative identity and inverse
- Associativity, commutativity, distributivity (exhaustive)
- Matrix multiply, transpose, determinant, inverse
- Row reduction to echelon form
- Consensus convergence and non-convergence
- Balanced ternary roundtrips for small and large values
- Balanced ternary addition (exhaustive for [-20, 20])
- Ring/field axiom verification

```bash
cargo test
```

---

## Serde Support

`Ternary`, `TernaryMatrix`, `BalancedTernary` and `ConsensusState` derive or implement `Serialize` and `Deserialize`. A matrix whose shape does not match its data fails to load. With `serde_json` in your own project:

```rust,ignore
use ternary_coordination::Ternary;

let json = serde_json::to_string(&Ternary::Pos).unwrap();
let t: Ternary = serde_json::from_str(&json).unwrap();
assert_eq!(t, Ternary::Pos);
```

---

## Zero External Dependencies

The only dependency is `serde` for serialization. All math is implemented from scratch — no BLAS, no LAPACK, no number theory crates.

---

## Links

- API docs: https://docs.rs/ternary-coordination
- crates.io: https://crates.io/crates/ternary-coordination
- Sibling crate: [ternary-mud](https://crates.io/crates/ternary-mud)
- Sibling crate: [ternary-bayesian](https://crates.io/crates/ternary-bayesian)
- Sibling crate: [ternary-gauge-theory](https://crates.io/crates/ternary-gauge-theory)

## License

MIT

---

## Acknowledgments

- **Nikolai Brusentsov** and the Setun team at Moscow State University (1958)
- **Donald Knuth** for his advocacy of balanced ternary in *The Art of Computer Programming*
- The **Z/3Z** field, smallest gift that keeps on giving
