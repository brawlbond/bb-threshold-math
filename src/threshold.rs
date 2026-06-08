//! Core double-or-nothing threshold calculations from the BrawlBond gamepaper.

use crate::normal::{normal_cdf, normal_inv_cdf};

/// Returns the window standard deviation s = σ√T (scaled vol over time window T).
///
/// # Arguments
/// * `annualized_vol` - Annualized volatility σ (e.g. 0.60 for 60%)
/// * `t_years` - Window duration in years (e.g. 1.0/8760.0 for 1 hour)
pub fn window_stdev(annualized_vol: f64, t_years: f64) -> f64 {
    annualized_vol * t_years.sqrt()
}

/// Returns win probability p = Φ(-θ/s) for an UP bet with threshold θ.
///
/// # Arguments
/// * `theta`   - Price threshold (e.g. 0.005 = 0.5% move required)
/// * `sigma`   - Annualized volatility
/// * `t_years` - Window duration in years
pub fn win_probability(theta: f64, sigma: f64, t_years: f64) -> f64 {
    let s = window_stdev(sigma, t_years);
    if s == 0.0 {
        return 0.0;
    }
    normal_cdf(-theta / s)
}

/// Returns house edge h = 1 - 2p given win probability p.
///
/// A fair game has h = 0 (p = 0.5). Positive h favors the house.
pub fn house_edge(win_prob: f64) -> f64 {
    1.0 - 2.0 * win_prob
}

/// Returns the threshold θ* = s · Φ⁻¹((1 + h) / 2) that achieves a given house edge h.
///
/// # Arguments
/// * `sigma`       - Annualized volatility
/// * `t_years`     - Window duration in years
/// * `target_edge` - Desired house edge (e.g. 0.03 for 3%). Valid range is \[0, 1).
///   A value ≥ 1.0 means the player can never win, which would produce
///   an infinite threshold; values outside \[0, 1) are clamped.
pub fn threshold_from_edge(sigma: f64, t_years: f64, target_edge: f64) -> f64 {
    // Clamp edge to [0, 1) — a house edge ≥ 1.0 means the player can never win,
    // which produces an infinite threshold and corrupts downstream callers.
    let h = target_edge.clamp(0.0, 1.0 - f64::EPSILON);
    let s = window_stdev(sigma, t_years);
    s * normal_inv_cdf((1.0 + h) / 2.0)
}

/// Returns the threshold θ* = -s · Φ⁻¹(p) that achieves a target win probability p.
///
/// # Arguments
/// * `sigma`    - Annualized volatility
/// * `t_years`  - Window duration in years
/// * `win_prob` - Desired win probability (e.g. 0.485 for 48.5%)
pub fn threshold_from_win_prob(sigma: f64, t_years: f64, win_prob: f64) -> f64 {
    let s = window_stdev(sigma, t_years);
    -s * normal_inv_cdf(win_prob)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn window_stdev_one_hour_eth() {
        // σ = 60%, T = 1/8760 yr → s ≈ 0.006396
        let s = window_stdev(0.60, 1.0 / 8760.0);
        assert!((s - 0.006396).abs() < 0.0001, "s = {}", s);
    }

    #[test]
    fn win_prob_and_house_edge_consistency() {
        let theta = threshold_from_edge(0.60, 1.0 / 8760.0, 0.03);
        let p = win_probability(theta, 0.60, 1.0 / 8760.0);
        let h = house_edge(p);
        assert!((h - 0.03).abs() < 1e-6, "h = {}", h);
    }

    #[test]
    fn threshold_zero_edge_is_zero() {
        let theta = threshold_from_edge(0.60, 1.0 / 8760.0, 0.0);
        assert!(theta.abs() < 1e-10, "zero edge should give zero threshold, got {}", theta);
    }

    #[test]
    fn threshold_edge_clamped_at_one() {
        let theta = threshold_from_edge(0.60, 1.0 / 8760.0, 1.0);
        assert!(theta.is_finite(), "edge=1.0 should produce finite threshold after clamping, got {}", theta);
        assert!(theta > 0.0, "clamped threshold should be positive");
    }

    #[test]
    fn threshold_from_win_prob_matches_edge_path() {
        let sigma = 0.60;
        let t = 1.0 / 8760.0;
        let theta_edge = threshold_from_edge(sigma, t, 0.03);
        let theta_prob = threshold_from_win_prob(sigma, t, 0.485);
        // Both should be close (0.485 ≈ p* for h=3%)
        assert!((theta_edge - theta_prob).abs() < 5e-5, "edge={} prob={}", theta_edge, theta_prob);
    }
}
