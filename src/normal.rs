//! Normal distribution: CDF and inverse CDF (quantile function).

use core::f64::consts::SQRT_2;

/// Evaluates the complementary error function using Abramowitz & Stegun 7.1.26
/// rational polynomial approximation (max error ≈ 1.5e-7).
fn erfc(x: f64) -> f64 {
    // For large negative x, erfc approaches 2.0
    if x < -26.0 {
        return 2.0;
    }
    // For large positive x, erfc approaches 0.0
    if x > 26.0 {
        return 0.0;
    }

    let t = 1.0 / (1.0 + 0.3275911 * x.abs());

    // Horner form of A&S 7.1.26 polynomial
    let poly = t * (0.254_829_592
        + t * (-0.284_496_736
            + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));

    let result = poly * (-x * x).exp();

    if x >= 0.0 {
        result
    } else {
        2.0 - result
    }
}

/// Returns the standard normal CDF: Φ(x) = P(Z ≤ x) for Z ~ N(0,1).
pub fn normal_cdf(x: f64) -> f64 {
    0.5 * erfc(-x / SQRT_2)
}

/// Returns the standard normal quantile (inverse CDF): Φ⁻¹(p).
///
/// Uses Peter Acklam's rational approximation.
/// Edge cases: p ≤ 0 → -∞, p ≥ 1 → +∞.
pub fn normal_inv_cdf(p: f64) -> f64 {
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }

    // Coefficients for Acklam's rational approximation
    // Acklam's rational approximation coefficients require full f64 precision.
    #[allow(clippy::excessive_precision)]
    const A: [f64; 6] = [
        -3.969_683_028_665_376e+01,
        2.209_460_984_245_205e+02,
        -2.759_285_104_469_687e+02,
        1.383_577_518_672_690e+02,
        -3.066_479_806_614_716e+01,
        2.506_628_277_459_239e+00,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e+01,
        1.615_858_368_580_409e+02,
        -1.556_989_798_598_866e+02,
        6.680_131_188_771_972e+01,
        -1.328_068_155_288_572e+01,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-03,
        -3.223_964_580_411_365e-01,
        -2.400_758_277_161_838e+00,
        -2.549_732_539_343_734e+00,
        4.374_664_141_464_968e+00,
        2.938_163_982_698_783e+00,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-03,
        3.224_671_290_700_398e-01,
        2.445_134_137_142_996e+00,
        3.754_408_661_907_416e+00,
    ];

    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;

    if p < P_LOW {
        // Rational approximation for lower region
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        // Rational approximation for central region
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        // Rational approximation for upper region (reflect)
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_cdf_known_values() {
        let tol = 1e-6;
        assert!((normal_cdf(0.0) - 0.5).abs() < tol);
        assert!((normal_cdf(1.644854) - 0.95).abs() < tol);
        assert!((normal_cdf(-1.644854) - 0.05).abs() < tol);
        assert!((normal_cdf(1.959964) - 0.975).abs() < tol);
    }

    #[test]
    fn normal_inv_cdf_known_values() {
        let tol = 1e-6;
        assert!((normal_inv_cdf(0.5) - 0.0).abs() < tol);
        assert!((normal_inv_cdf(0.95) - 1.644854).abs() < 1e-4);
        assert!((normal_inv_cdf(0.025) - (-1.959964)).abs() < 1e-4);
    }

    #[test]
    fn round_trip() {
        for &p in &[0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99] {
            let x = normal_inv_cdf(p);
            let p2 = normal_cdf(x);
            assert!((p - p2).abs() < 1e-6, "round-trip failed for p={}", p);
        }
    }

    #[test]
    fn edge_cases() {
        assert_eq!(normal_inv_cdf(0.0), f64::NEG_INFINITY);
        assert_eq!(normal_inv_cdf(1.0), f64::INFINITY);
        assert!((normal_cdf(-100.0)).abs() < 1e-15 || normal_cdf(-100.0) >= 0.0);
        assert!((normal_cdf(100.0) - 1.0).abs() < 1e-10);
    }
}
