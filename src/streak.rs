//! Streak-based payout math for consecutive-win bonus rounds.

/// Computes p^N safely, capping N at i32::MAX to avoid the silent wrap that
/// `u32 as i32` would cause for values above 2^31 − 1.
#[inline]
fn pow_win_prob(win_prob: f64, target_streak: u32) -> f64 {
    let n = target_streak.min(i32::MAX as u32) as i32;
    win_prob.powi(n)
}

/// Returns the probability of failing to achieve `target_streak` consecutive wins.
///
/// Simplified formula: ruin = 1 − p^N.
///
/// # Arguments
/// * `win_prob`      - Single-round win probability p ∈ (0, 1)
/// * `target_streak` - Required consecutive wins N
pub fn streak_ruin_probability(win_prob: f64, target_streak: u32) -> f64 {
    if win_prob <= 0.0 {
        return 1.0;
    }
    if win_prob >= 1.0 {
        return 0.0;
    }
    1.0 - pow_win_prob(win_prob, target_streak)
}

/// Returns the fair payout multiplier for achieving `target_streak` consecutive wins.
///
/// Fair multiplier = 1 / p^N — exactly offsets the probability of success.
///
/// # Arguments
/// * `win_prob`      - Single-round win probability p ∈ (0, 1)
/// * `target_streak` - Required consecutive wins N
pub fn streak_payout_multiplier(win_prob: f64, target_streak: u32) -> f64 {
    if win_prob <= 0.0 {
        return f64::INFINITY;
    }
    if win_prob >= 1.0 {
        return 1.0;
    }
    1.0 / pow_win_prob(win_prob, target_streak)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streak_1_is_single_round() {
        let p = 0.485;
        assert!((streak_ruin_probability(p, 1) - (1.0 - p)).abs() < 1e-12);
        assert!((streak_payout_multiplier(p, 1) - 1.0 / p).abs() < 1e-10);
    }

    #[test]
    fn streak_fair_payout_consistency() {
        let p = 0.5;
        let n = 5;
        let mult = streak_payout_multiplier(p, n);
        let p_success = 1.0 - streak_ruin_probability(p, n);
        // Fair game: p_success * mult == 1.0 (expected return on a unit stake equals stake)
        let expected_return = p_success * mult;
        assert!(
            (expected_return - 1.0).abs() < 1e-10,
            "expected_return={}",
            expected_return
        );
    }

    #[test]
    fn streak_edge_cases() {
        assert_eq!(streak_ruin_probability(0.0, 3), 1.0);
        assert_eq!(streak_ruin_probability(1.0, 3), 0.0);
        assert_eq!(streak_payout_multiplier(1.0, 5), 1.0);
        assert!(streak_payout_multiplier(0.0, 3).is_infinite());
    }

    #[test]
    fn streak_3_with_half_prob() {
        // p=0.5, N=3: ruin = 1 - 0.5^3 = 0.875, multiplier = 8
        assert!((streak_ruin_probability(0.5, 3) - 0.875).abs() < 1e-12);
        assert!((streak_payout_multiplier(0.5, 3) - 8.0).abs() < 1e-10);
    }
}
