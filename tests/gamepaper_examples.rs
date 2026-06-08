//! Integration tests verifying the BrawlBond gamepaper numerical examples.

use bb_threshold_math::{
    normal_cdf, normal_inv_cdf,
    threshold::{house_edge, threshold_from_edge, threshold_from_win_prob, win_probability, window_stdev},
    simulation::monte_carlo_edge,
};

/// Gamepaper example: h = 3% implies p* ≈ 48.5%
#[test]
fn house_edge_3pct_implies_win_prob_485() {
    // p* = (1 - h) / 2 = (1 - 0.03) / 2 = 0.485
    let p_star: f64 = (1.0 - 0.03) / 2.0;
    assert!(
        (p_star - 0.485).abs() < 0.001,
        "expected p* ≈ 0.485, got {}",
        p_star
    );
    // Verify via normal CDF: h = 1 - 2p, so inverse: p = (1-h)/2
    let h_recovered = house_edge(p_star);
    assert!(
        (h_recovered - 0.03).abs() < 0.001,
        "expected h ≈ 0.03, got {}",
        h_recovered
    );
}

/// Gamepaper example: ETH 1H (σ=60%, T=1/8760 yr) → s ≈ 0.64%
#[test]
fn eth_1h_window_stdev() {
    let s = window_stdev(0.60, 1.0 / 8760.0);
    // 0.60 / sqrt(8760) ≈ 0.006412
    assert!(
        (s - 0.0064).abs() < 0.0001,
        "expected s ≈ 0.0064, got {}",
        s
    );
}

/// Gamepaper example: threshold_from_edge(σ=60%, T=1H, h=3%) → θ* ≈ 0.00024
#[test]
fn threshold_from_edge_eth_1h_3pct() {
    let theta = threshold_from_edge(0.60, 1.0 / 8760.0, 0.03);
    assert!(
        (theta - 0.00024).abs() < 0.00005,
        "expected θ* ≈ 0.00024, got {}",
        theta
    );
}

/// Round-trip: win_probability(threshold_from_edge(...)) ≈ 0.485
#[test]
fn round_trip_win_probability() {
    let sigma = 0.60;
    let t = 1.0 / 8760.0;
    let theta = threshold_from_edge(sigma, t, 0.03);
    let p = win_probability(theta, sigma, t);
    assert!(
        (p - 0.485).abs() < 0.001,
        "expected p ≈ 0.485, got {}",
        p
    );
}

/// Monte Carlo: simulate 100_000 rounds — realized edge should be within 0.5% of target
#[test]
fn monte_carlo_edge_convergence_100k() {
    let sigma = 0.60;
    let t = 1.0 / 8760.0;
    let target_edge = 0.03;
    let theta = threshold_from_edge(sigma, t, target_edge);

    let result = monte_carlo_edge(theta, sigma, t, 100_000, 42);

    assert!(
        (result.realized_edge - target_edge).abs() < 0.005,
        "expected realized_edge ≈ 0.03, got {} (win_rate={})",
        result.realized_edge,
        result.win_rate
    );
    assert_eq!(result.rounds, 100_000);
}

/// Verify normal_inv_cdf is inverse of normal_cdf for representative values
#[test]
fn normal_roundtrip_integration() {
    for &x in &[-2.0_f64, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0] {
        let p = normal_cdf(x);
        let x2 = normal_inv_cdf(p);
        // Acklam approximation has ~1e-6 max error; allow 1e-5 for composed round-trip
        assert!((x - x2).abs() < 1e-5, "x={} p={} x2={}", x, p, x2);
    }
}

/// Verify threshold_from_win_prob is consistent with threshold_from_edge at h=3%
#[test]
fn threshold_from_win_prob_matches_edge_method() {
    let sigma = 0.60;
    let t = 1.0 / 8760.0;
    let theta_edge = threshold_from_edge(sigma, t, 0.03);
    // p* for h=3% is exactly 0.485
    let theta_prob = threshold_from_win_prob(sigma, t, 0.485);
    assert!(
        (theta_edge - theta_prob).abs() < 5e-5,
        "theta_edge={} theta_prob={}",
        theta_edge,
        theta_prob
    );
}
