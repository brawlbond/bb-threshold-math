//! # bb-threshold-math
//!
//! Pure-Rust math library for BrawlBond double-or-nothing threshold calculations.
//!
//! Implements the formulas from the BrawlBond gamepaper:
//! - `p = Φ(-θ/s)` — win probability for an UP bet
//! - `h = 1 - 2p` — house edge
//! - `θ* = s · Φ⁻¹((1+h)/2)` — threshold achieving target house edge
//!
//! No external dependencies. Suitable for compilation to WebAssembly.

pub mod normal;
pub mod simulation;
pub mod streak;
pub mod threshold;

// Re-export most-used functions at crate root for ergonomic use
pub use normal::{normal_cdf, normal_inv_cdf};
pub use threshold::*;
