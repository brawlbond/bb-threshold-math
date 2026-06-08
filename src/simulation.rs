//! Monte Carlo simulation for verifying threshold math empirically.

use core::f64::consts::PI;

/// Result of a Monte Carlo edge simulation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SimResult {
    /// Empirical house edge: fraction of total stake the house retains.
    pub realized_edge: f64,
    /// Fraction of rounds where the player won (price exceeded threshold).
    pub win_rate: f64,
    /// Number of simulated rounds.
    pub rounds: u64,
}

/// Simple 64-bit LCG (Linear Congruential Generator) — no external deps.
///
/// Parameters from Knuth / MMIX.
struct Lcg {
    state: u64,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        // Mix the seed to avoid bad initial states
        let state = seed.wrapping_add(1_442_695_040_888_963_407);
        Self { state }
    }

    /// Advance and return next raw u64.
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.state = self
            .state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.state
    }

    /// Return a uniform sample in [0, 1).
    #[inline]
    fn next_f64(&mut self) -> f64 {
        // Use upper 53 bits for mantissa precision. The probability of an exact zero
        // (requiring u64::MAX >> 11 == 0, i.e. the top 53 bits all zero) is 1/2^53 ≈ 1e-16;
        // this is safely handled by Box-Muller since ln(ε) for the smallest positive f64
        // is finite. Using | 1 to force non-zero biases the low bit on every sample.
        let bits = self.next_u64() >> 11;
        bits as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Return a pair of independent N(0,1) samples via Box-Muller transform.
    #[inline]
    fn next_normal_pair(&mut self) -> (f64, f64) {
        // Guard against the astronomically rare u1==0 case (probability 2^-53)
        // which would cause ln(0) = -infinity. Resample if it occurs.
        loop {
            let u1 = self.next_f64();
            if u1 == 0.0 {
                continue;
            }
            let u2 = self.next_f64();
            let r = (-2.0 * u1.ln()).sqrt();
            let theta = 2.0 * PI * u2;
            return (r * theta.cos(), r * theta.sin());
        }
    }
}

/// Runs N Monte Carlo rounds simulating log-returns r ~ N(0, s²) and checks r > θ (UP bet).
///
/// Returns empirical win rate and realized house edge.
///
/// # Arguments
/// * `theta`   - Price threshold for an UP bet to win
/// * `sigma`   - Annualized volatility
/// * `t_years` - Window duration in years
/// * `rounds`  - Number of simulated rounds
/// * `seed`    - RNG seed for reproducibility
pub fn monte_carlo_edge(
    theta: f64,
    sigma: f64,
    t_years: f64,
    rounds: u64,
    seed: u64,
) -> SimResult {
    let s = sigma * t_years.sqrt();
    let mut rng = Lcg::new(seed);
    let mut wins: u64 = 0;

    let mut remaining = rounds;
    while remaining >= 2 {
        let (z1, z2) = rng.next_normal_pair();
        let r1 = z1 * s;
        let r2 = z2 * s;
        if r1 > theta {
            wins += 1;
        }
        if r2 > theta {
            wins += 1;
        }
        remaining -= 2;
    }
    if remaining == 1 {
        let (z1, _) = rng.next_normal_pair();
        if z1 * s > theta {
            wins += 1;
        }
    }

    let win_rate = wins as f64 / rounds as f64;
    let realized_edge = 1.0 - 2.0 * win_rate;

    SimResult { realized_edge, win_rate, rounds }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::threshold::threshold_from_edge;

    #[test]
    fn lcg_basic_sanity() {
        let mut rng = Lcg::new(42);
        let vals: Vec<f64> = (0..1000).map(|_| rng.next_f64()).collect();
        let mean = vals.iter().sum::<f64>() / 1000.0;
        // Mean of uniform(0,1) ≈ 0.5
        assert!((mean - 0.5).abs() < 0.05, "mean={}", mean);
    }

    #[test]
    fn monte_carlo_large_sample_convergence() {
        let sigma = 0.60;
        let t = 1.0 / 8760.0;
        let theta = threshold_from_edge(sigma, t, 0.03);
        let result = monte_carlo_edge(theta, sigma, t, 500_000, 12345);
        // Should converge within 1% of target edge 3%
        assert!(
            (result.realized_edge - 0.03).abs() < 0.01,
            "realized_edge={}",
            result.realized_edge
        );
    }
}
