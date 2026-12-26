// edd.h -- log|f[E_0,...,E_L]| for f(x) = exp(-beta x), the exponential divided difference
// used as the UPMR kernel. The sign of f[E_0..E_L] is (-1)^L.
//
// Method: with y_i = beta*(max_j E_j - E_i) >= 0,
//   f[E_0..E_L] = (-beta)^L exp(-beta max E) * g[y_0..y_L],  g(y) = exp(y),
// and g[y_0..y_L] = [exp(A)]_{0L} for the Opitz matrix A = diag(y) + N (N = superdiagonal of ones).
// We use the balanced matrix A_s = diag(y) + s N, for which [exp(A_s)]_{0L} = s^L [exp(A)]_{0L},
// and sum the Taylor series of exp(A_s) e_L. All matrix entries are nonnegative, so every term is
// nonnegative (no cancellation), and repeated nodes need no special treatment.
//
// Numerics (ported from upmr-qmc/general/opitz.hpp):
//  * the iterate and the accumulated sum are kept on separate logarithmic scales. The earlier
//    version rescaled the sum together with the iterate, so a temporarily decaying iterate pushed
//    the sum to overflow and the run aborted once beta*(max E - min E) exceeded about 300-400;
//  * the series is stopped once k > max(L, max y + s) + 2 and the iterate is negligible against the
//    sum (beyond that point the iterate norm decreases monotonically); the earlier version waited
//    until k > 2(max y + s + 1), about twice as many terms;
//  * the balancing parameter is at least L/e, which keeps long walks (L >~ 550) accurate;
//  * no allocation per call (thread-local scratch).
#pragma once
#include <algorithm>
#include <cstring>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct OpitzScratch {
    std::vector<double> a, v, t;
    // Only the scalar survives a fresh Opitz call. The three scratch arrays
    // are initialized anew on every miss. No partial-list reuse is valid.
    std::vector<double> nodes;
    double scale = 0, value = 0;
};

static double fresh_log_dd(const double* E, int n1, double c, OpitzScratch& W) {
    const int L = n1 - 1;
    if (L == 0) return -c * E[0];
    double emin = E[0], emax = E[0];
    for (int i = 1; i <= L; i++) { emin = std::min(emin, E[i]); emax = std::max(emax, E[i]); }
    // Confluent limit: exp(-c E) c^L / L! in absolute value.
    if (emin == emax) return L * std::log(c) - c * emax - std::lgamma(L + 1.0);
    W.a.resize(L + 1); W.v.assign(L + 1, 0.0); W.t.assign(L + 1, 0.0);
    double* a = W.a.data(); double* v = W.v.data(); double* t = W.t.data();
    const double amax = c * (emax - emin);
    for (int i = 0; i <= L; i++) a[i] = c * (emax - E[i]);
    // s >= L/e keeps the entries of the Taylor iterate within ~e^(L/s) of each other; with only
    // s = max(1, amax) they spread like 2^k and underflow silently for L >~ 550 (book ch. 9, the
    // theta ~ (q+1)/e scaling of the squaring algorithm)
    const double s = std::max({1.0, amax, L / 2.718281828459045});
    const double kmin = std::max((double)L, amax + s) + 2;
    v[L] = 1.0;
    double lv = 0.0;                 // iterate = v * exp(lv)
    double Sv = 0.0, Sl = 0.0;       // sum     = Sv * exp(Sl)
    double fvs = 1.0;                // exp(lv - Sl), valid while |lv - Sl| <= 600
    auto setf = [&]() { double d = lv - Sl; fvs = d > 600 ? HUGE_VAL : (d < -700 ? 0.0 : std::exp(d)); };
    for (int k = 1;; k++) {
        const double ik = 1.0 / k; double mx = 0;
        // After k bidiagonal products the first L-k entries are still zero.
        for (int i = std::max(0, L-k); i < L; i++) { double x = (a[i] * v[i] + s * v[i + 1]) * ik; t[i] = x; mx = std::max(mx, x); }
        t[L] = a[L] * v[L] * ik; mx = std::max(mx, t[L]);
        std::swap(v, t);
        if (k >= L && v[0] > 0) {
            if (Sv == 0 || lv - Sl > 600) { Sv = (Sv == 0 ? 0.0 : Sv * std::exp(Sl - lv)) + v[0]; Sl = lv; fvs = 1.0; }
            else Sv += v[0] * fvs;
            if (Sv > 1e150) { Sl += std::log(Sv); Sv = 1.0; setf(); }
        }
        if (k > kmin && Sv > 0 && mx * fvs < 1e-18 * Sv) break;
        if (mx == 0) { if (k >= L) break; fprintf(stderr, "log_edd: iterate vanished (q=%d)\n", L); exit(2); }
        if (mx > 1e150 || mx < 1e-150) {
            const double r = 1.0 / mx; for (int i = 0; i <= L; i++) v[i] *= r;
            lv += std::log(mx); if (Sv > 0) setf();
        }
        if (k > 4000000) { fprintf(stderr, "log_edd: no convergence (q=%d)\n", L); exit(2); }
    }
    const double res = L * std::log(c) - c * emax + std::log(Sv) + Sl - L * std::log(s);
    if (!(Sv > 0) || !std::isfinite(res)) { fprintf(stderr, "log_edd: non-finite result (q=%d)\n", L); exit(2); }
    return res;
}

static double log_dd(const double* E, int n1, double c, OpitzScratch& W) {
#if !defined(PMR_NO_DD_CACHE) && !defined(PMR_REFERENCE_DD) && !defined(__FAST_MATH__)
    if (n1 >= 4 && size_t(n1) <= (16u << 20)/sizeof(double) &&
        std::fegetround() == FE_TONEAREST) {
        if (W.nodes.size() == size_t(n1) && !std::memcmp(&W.scale, &c, sizeof c) &&
            !std::memcmp(W.nodes.data(), E, n1*sizeof(double))) return W.value;
        const double result = fresh_log_dd(E, n1, c, W);
        W.nodes.assign(E, E+n1);
        W.scale = c;
        W.value = result;
        return result;
    }
#endif
    return fresh_log_dd(E, n1, c, W);
}

static double log_edd(const std::vector<double>& E, double beta) {
    static thread_local OpitzScratch W;
    return log_dd(E.data(), (int)E.size(), beta, W);
}
