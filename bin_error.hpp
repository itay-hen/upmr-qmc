#pragma once
#include <cmath>

// Time bins may still be correlated. For a smooth statistic, ordered
// leave-one-out estimates are proportional (after centering) to the bin
// influences. Estimate the variance multiplier with Geyer's initial monotone
// sequence of paired autocovariances. Keep the independent-bin floor and
// require a resolved positive first lag before inflating an error. Very few
// bins, or a chain stuck in one sector, still require independent runs.
inline double bin_error_factor(const double* x, int n) {
    if (n < 16) return 1.0;
    double mean = 0;
    for (int i = 0; i < n; ++i) mean += x[i] - x[0];
    mean = x[0] + mean / n;
    auto cov = [&](int lag) {
        double c = 0;
        for (int i = lag; i < n; ++i) c += (x[i] - mean) * (x[i-lag] - mean);
        return c;
    };
    const double c0 = cov(0), c1 = cov(1);
    if (!(c0 > 0 && c1 > 1.96 * c0 / std::sqrt(double(n)))) return 1.0;
    double pair = c0 + c1, sum = pair;
    for (int lag = 2; lag + 1 <= n / 4; lag += 2) {
        const double next = cov(lag) + cov(lag + 1);
        if (next <= 0) break;
        if (next < pair) pair = next;
        sum += pair;
    }
    return std::sqrt(2 * sum / c0 - 1);
}
