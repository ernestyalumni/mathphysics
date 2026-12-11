//! Error analysis for Monte Carlo time series: jackknife over contiguous bins and the integrated
//! autocorrelation time with the automatic window of Madras and Sokal (J. Stat. Phys. 50 (1988) 109).

pub fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}

/// Jackknife estimate and error of f(bin means) over `bins` contiguous bins of each series.
/// All series must have the same length; trailing samples that do not fill a bin are dropped.
pub fn jackknife<F: Fn(&[f64]) -> f64>(series: &[&[f64]], bins: usize, f: F) -> (f64, f64) {
    let n = series[0].len();
    let size = n / bins;
    assert!(bins >= 2 && size >= 1, "jackknife: too few samples");
    let used = size * bins;
    let totals: Vec<f64> = series.iter().map(|s| s[..used].iter().sum()).collect();
    let bin_sums: Vec<Vec<f64>> = series.iter().map(|s| (0..bins).map(|b| s[b * size..(b + 1) * size].iter().sum()).collect()).collect();
    let full: Vec<f64> = totals.iter().map(|t| t / used as f64).collect();
    let estimate = f(&full);
    let leave_out: Vec<f64> = (0..bins)
        .map(|b| {
            let means: Vec<f64> = totals.iter().zip(&bin_sums).map(|(t, bs)| (t - bs[b]) / (used - size) as f64).collect();
            f(&means)
        })
        .collect();
    let m = mean(&leave_out);
    let var = leave_out.iter().map(|v| (v - m) * (v - m)).sum::<f64>() * (bins as f64 - 1.0) / bins as f64;
    (estimate, var.sqrt())
}

/// Lag-t autocovariance about the mean m, normalized by the number of available pairs:
/// C(t) = (N - t)^{-1} sum_{i < N - t} (x_i - m)(x_{i+t} - m).
pub fn autocovariance(x: &[f64], m: f64, t: usize) -> f64 {
    let n = x.len();
    (0..n - t).map(|i| (x[i] - m) * (x[i + t] - m)).sum::<f64>() / (n - t) as f64
}

/// Integrated autocorrelation time tau_int = 1/2 + sum_{t=1}^{W} rho(t), with W the smallest
/// window such that W >= c tau_int(W).
pub fn tau_int(x: &[f64], c: f64) -> f64 {
    let m = mean(x);
    let c0 = autocovariance(x, m, 0);
    if c0 == 0.0 {
        return 0.5;
    }
    let mut tau = 0.5;
    for t in 1..x.len() / 2 {
        tau += autocovariance(x, m, t) / c0;
        if t as f64 >= c * tau {
            break;
        }
    }
    tau
}

/// Outcome of the paired-lag window of [`tau_int_paired`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PairedWindow {
    /// The window closed. `last_lag` is the largest lag included; `nonpositive_pair` tells
    /// whether it closed before a nonpositive pair (true) or on the condition on the upper lag.
    Closed { tau: f64, last_lag: usize, nonpositive_pair: bool },
    /// No stopping condition was met up to the largest lag searched.
    Unclosed { tau: f64 },
    /// The empirical variance is zero.
    ZeroVariance,
}

/// Integrated autocorrelation time from paired normalized lags: starting at 1/2, add the pairs
/// rho(2k-1) + rho(2k), k = 1, 2, ..., with rho(t) = C(t)/C(0) from [`autocovariance`]. The
/// window closes before the first nonpositive pair, or after a positive pair whose upper lag 2k
/// is at least c times the estimate; with `after_pair` the estimate includes that pair,
/// otherwise it is the estimate before the pair. Pairs with upper lag beyond `max_lag` are not
/// searched.
pub fn tau_int_paired(x: &[f64], c: f64, max_lag: usize, after_pair: bool) -> PairedWindow {
    let m = mean(x);
    let c0 = autocovariance(x, m, 0);
    if c0 == 0.0 {
        return PairedWindow::ZeroVariance;
    }
    let mut tau = 0.5;
    let mut upper = 2;
    while upper <= max_lag {
        let pair = (autocovariance(x, m, upper - 1) + autocovariance(x, m, upper)) / c0;
        if pair <= 0.0 {
            return PairedWindow::Closed { tau, last_lag: upper - 2, nonpositive_pair: true };
        }
        let before = tau;
        tau += pair;
        let reference = if after_pair { tau } else { before };
        if upper as f64 >= c * reference {
            return PairedWindow::Closed { tau, last_lag: upper, nonpositive_pair: false };
        }
        upper += 2;
    }
    PairedWindow::Unclosed { tau }
}

/// Means of the consecutive nonoverlapping blocks of `size` samples; a trailing partial block
/// is dropped.
pub fn block_means(x: &[f64], size: usize) -> Vec<f64> {
    x.chunks_exact(size).map(mean).collect()
}

/// Mean of the values and its standard error, sd / sqrt(n) with the n - 1 denominator.
pub fn mean_and_standard_error(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = mean(v);
    let var = v.iter().map(|a| (a - m) * (a - m)).sum::<f64>() / (n - 1.0);
    (m, (var / n).sqrt())
}
