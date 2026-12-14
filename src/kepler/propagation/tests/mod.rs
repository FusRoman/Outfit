//! Tests of the universal-variable propagation.
//!
//! | Module | Content |
//! |---|---|
//! | `real_data` | Real heliocentric states against independent ground truth |
//! | `bit_exact` | Bit-for-bit regression of every output |
//! | `edge_cases` | One deterministic case per orbital regime and time gap |
//! | `invariants` | Property-based physical and algebraic invariants |

mod bit_exact;
mod edge_cases;
mod invariants;
mod real_data;
