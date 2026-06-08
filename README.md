# bb-threshold-math

**Double-or-nothing threshold math for BrawlBond — open source**

Pure-Rust library implementing the probability and threshold formulas from the BrawlBond gamepaper. No external dependencies. Compiles to native and WebAssembly.

---

## The Math

All formulas are derived from a log-normal price model where the return over window T is distributed as r ~ N(0, s²) with s = σ√T.

### Window standard deviation

```
s = σ√T
```

where σ is annualized volatility and T is the window duration in years.

### Win probability (UP bet)

```
p = Φ(-θ / s)
```

where θ is the threshold (minimum required upward move) and Φ is the standard normal CDF.

### House edge

```
h = 1 - 2p
```

A fair game has h = 0 (p = 0.5). The house earns h · stake per round in expectation.

### Target threshold from desired house edge

```
θ* = s · Φ⁻¹((1 + h) / 2)
```

### Target threshold from desired win probability

```
θ* = -s · Φ⁻¹(p)
```

### Example (ETH 1-hour round, h = 3%)

| Parameter | Value |
|-----------|-------|
| σ (annualized vol) | 60% |
| T (window) | 1/8760 yr ≈ 1 hour |
| s (window vol) | ≈ 0.64% |
| θ* (threshold) | ≈ 0.024% |
| p* (win prob) | ≈ 48.5% |

---

## Quick Start

```toml
# Cargo.toml
[dependencies]
bb-threshold-math = "0.1.0"
```

```rust
use bb_threshold_math::{threshold_from_edge, win_probability, house_edge};

fn main() {
    let sigma = 0.60;          // 60% annualized vol (ETH)
    let t_hours = 1.0 / 8760.0; // 1-hour window in years

    // What threshold gives a 3% house edge?
    let theta = threshold_from_edge(sigma, t_hours, 0.03);
    println!("Threshold: {:.5} ({:.3}%)", theta, theta * 100.0);

    // Verify round-trip
    let p = win_probability(theta, sigma, t_hours);
    let h = house_edge(p);
    println!("Win probability: {:.4} ({:.2}%)", p, p * 100.0);
    println!("House edge: {:.4} ({:.2}%)", h, h * 100.0);
}
```

Output:
```
Threshold: 0.00024 (0.024%)
Win probability: 0.4850 (48.50%)
House edge: 0.0300 (3.00%)
```

---

## API

### `threshold` module

| Function | Description |
|----------|-------------|
| `window_stdev(sigma, t_years) -> f64` | Computes s = σ√T |
| `win_probability(theta, sigma, t_years) -> f64` | Computes p = Φ(-θ/s) |
| `house_edge(win_prob) -> f64` | Computes h = 1 - 2p |
| `threshold_from_edge(sigma, t_years, target_edge) -> f64` | θ* from target house edge |
| `threshold_from_win_prob(sigma, t_years, win_prob) -> f64` | θ* from target win probability |

### `normal` module

| Function | Description |
|----------|-------------|
| `normal_cdf(x) -> f64` | Standard normal CDF Φ(x) |
| `normal_inv_cdf(p) -> f64` | Quantile function Φ⁻¹(p) |

### `simulation` module

| Function / Type | Description |
|-----------------|-------------|
| `monte_carlo_edge(theta, sigma, t_years, rounds, seed) -> SimResult` | Empirical edge via Box-Muller simulation |
| `SimResult { realized_edge, win_rate, rounds }` | Output struct |

### `streak` module

| Function | Description |
|----------|-------------|
| `streak_ruin_probability(win_prob, target_streak) -> f64` | Probability of not hitting N consecutive wins |
| `streak_payout_multiplier(win_prob, target_streak) -> f64` | Fair multiplier for N-streak bonus = 1/p^N |

---

## Running Tests

```bash
cargo test
```

---

> Part of the BrawlBond open source ecosystem — [github.com/brawlbond](https://github.com/brawlbond)
