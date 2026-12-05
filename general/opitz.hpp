// opitz.hpp -- log|f[E_0..E_L]| for f(x) = exp(-c x) in double precision (sign (-1)^L).
//
// Method of upmr_bench/edd.h: with y_i = c (max E - E_i) >= 0, f[E] = (-c)^L e^{-c max E} g[y], g(y) = e^y, and
// g[y_0..y_L] = s^{-L} [exp(A_s)]_{0L} for the balanced Opitz matrix A_s = diag(y) + s N, s = max(1, max y).
// The Taylor series of exp(A_s) e_L has nonnegative terms only. Changes with respect to edd.h:
//  * the accumulated sum is kept on its own logarithmic scale; edd.h rescaled it together with the iterate, so a
//    temporarily decaying iterate (possible while k < max y + s) could push the sum to overflow for c * spread of a
//    few hundred;
//  * stop once k > max(L, max y + s) and the iterate is negligible against the sum (after that point the iterate
//    norm decreases monotonically);
//  * no allocation per call (caller-owned scratch).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct OpitzScratch { std::vector<double> a, v, t; };

static double log_dd(const double* E, int n1, double c, OpitzScratch& W) {
    const int L = n1 - 1;
    if (L == 0) return -c * E[0];
    double emin = E[0], emax = E[0];
    for (int i = 1; i <= L; i++) { emin = std::min(emin, E[i]); emax = std::max(emax, E[i]); }
    W.a.resize(L + 1); W.v.assign(L + 1, 0.0); W.t.resize(L + 1);
    double* a = W.a.data(); double* v = W.v.data(); double* t = W.t.data();
    const double amax = c * (emax - emin);
    for (int i = 0; i <= L; i++) a[i] = c * (emax - E[i]);
    const double s = std::max(1.0, amax);
    const double kmin = std::max((double)L, amax + s) + 2;
    v[L] = 1.0;
    double lv = 0.0;                 // iterate = v * exp(lv)
    double Sv = 0.0, Sl = 0.0;       // sum     = Sv * exp(Sl)
    double fvs = 1.0;                // exp(lv - Sl), valid while |lv - Sl| <= 600
    auto setf = [&]() { double d = lv - Sl; fvs = d > 600 ? HUGE_VAL : (d < -700 ? 0.0 : std::exp(d)); };
    for (int k = 1;; k++) {
        const double ik = 1.0 / k; double mx = 0;
        for (int i = 0; i < L; i++) { double x = (a[i] * v[i] + s * v[i + 1]) * ik; t[i] = x; mx = std::max(mx, x); }
        t[L] = a[L] * v[L] * ik; mx = std::max(mx, t[L]);
        std::swap(v, t);
        if (k >= L && v[0] > 0) {
            if (Sv == 0 || lv - Sl > 600) { Sv = (Sv == 0 ? 0.0 : Sv * std::exp(Sl - lv)) + v[0]; Sl = lv; fvs = 1.0; }
            else Sv += v[0] * fvs;
            if (Sv > 1e150) { Sl += std::log(Sv); Sv = 1.0; setf(); }
        }
        if (k > kmin && Sv > 0 && mx * fvs < 1e-18 * Sv) break;
        if (mx == 0) { if (k >= L) break; fprintf(stderr, "log_dd: iterate vanished (L=%d)\n", L); exit(2); }
        if (mx > 1e150 || mx < 1e-150) {
            const double r = 1.0 / mx; for (int i = 0; i <= L; i++) v[i] *= r;
            lv += std::log(mx); if (Sv > 0) setf();
        }
        if (k > 4000000) { fprintf(stderr, "log_dd: no convergence (L=%d)\n", L); exit(2); }
    }
    const double res = L * std::log(c) - c * emax + std::log(Sv) + Sl - L * std::log(s);
    if (!(Sv > 0) || !std::isfinite(res)) { fprintf(stderr, "log_dd: non-finite result (L=%d)\n", L); exit(2); }
    return res;
}
