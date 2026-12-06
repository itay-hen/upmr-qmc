// ddstate.hpp -- exponential divided differences kept as a Taylor state that is updated by adding and removing nodes
// (I. Hen, "Divided Differences", Sec. 9.4, Prop. 9.9 and Listing 9.4).
//
// For nodes x_0..x_q >= sigma (here x = -beta E), the state is
//     w_m = q! h_m(x_0 - sigma, ..., x_q - sigma) / (m + q)!,   m = 0..M,
// with h_m the complete homogeneous symmetric polynomial, so that
//     e[x_0..x_q] = e^sigma / q! * sum_m w_m.
// Adding a node y = x - sigma:   w'_m = ((q+1) w_m + y w'_{m-1}) / (m + q + 1)    (nonnegative terms: stable)
// Removing a node:               w''_m = ((m + Q) w_m - y w_{m-1}) / Q,  Q = order before removal   (unstable)
// Each update costs O(M), independent of q. Truncation at M >= e s + ln(1/eps), s = max x - sigma, is exact for the
// retained terms and has relative error below eps / (e - 1) (Lemma 9.1). A running first-order error bound e_m is
// carried with every w_m; callers rebuild from the node list when sum e > tol * sum w (removals are what grow it).
// Range: sum w <= e^s, so the state is usable for s <= SMAX; callers fall back to the Opitz kernel beyond that.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

struct DDState {
    static constexpr double U = 1.1102230246251565e-16, SMAX = 600.0;
    std::vector<double> w, e;     // state and error bound, m = 0..M
    int ord = -1, M = 0;          // order q (number of nodes - 1), truncation
    double sig = 0, xmax_ok = 0;  // lower bound of the nodes; largest node the truncation M covers
    bool valid = false;

    static std::vector<double>& inv() { static std::vector<double> t(1, 0.0); return t; }
    static void need_inv(int n) { auto& t = inv(); while ((int)t.size() <= n) t.push_back(1.0 / t.size()); }

    // Empty state with lower bound sg covering nodes up to xhi (pad leaves room for nodes added later).
    void reset(double sg, double xhi, double pad) {
        sig = sg; double s = std::max(0.0, xhi - sg) + pad;
        M = (int)std::ceil(std::exp(1.0) * s + 40.0); xmax_ok = sg + (M - 40.0) / std::exp(1.0);
        w.assign(M + 1, 0.0); e.assign(M + 1, 0.0); w[0] = 1.0; ord = -1; valid = true;
    }
    // Build from a node list; sigma = min x, room for nodes up to (max x + pad)
    bool build(const double* x, int n, double pad) {
        double lo = x[0], hi = x[0]; for (int i = 1; i < n; i++) { lo = std::min(lo, x[i]); hi = std::max(hi, x[i]); }
        if (hi - lo + pad > SMAX) { valid = false; return false; }
        reset(lo, hi, pad); add_many(x, n); seal(); return true;
    }
    // Add n nodes without error tracking (call seal() afterwards). One addition is a sequential chain in m, so blocks
    // of up to 8 nodes are added along a wavefront: at step t the j-th node of the block updates m = t - j, which
    // only needs entries finished at step t - 1. The chains then run in parallel; the arithmetic is unchanged.
    std::vector<double> rows;
    void add_many(const double* x, int n) {
        int i = 0; if (ord < 0 && n > 0) add_fast(x[i++]);
        const int stride = M + 1; rows.resize((size_t)8 * stride);
        while (i < n) {
            const int nb = std::min(8, n - i), q0 = ord; need_inv(M + q0 + nb + 1); const double* iv = inv().data();
            double y[8]; int qj[8]; double* R[9]; R[0] = w.data();
            for (int j = 1; j <= nb; j++) { y[j - 1] = x[i + j - 1] - sig; qj[j - 1] = q0 + j; R[j] = &rows[(size_t)(j - 1) * stride]; R[j][0] = 1.0; }
            for (int t = 1; t <= M + nb - 1; t++) {
                const int jlo = std::max(1, t - M + 1), jhi = std::min(nb, t);
                for (int j = jlo; j <= jhi; j++) {
                    const int m = t - j + 1, q = qj[j - 1];
                    R[j][m] = (q * R[j - 1][m] + y[j - 1] * R[j][m - 1]) * iv[m + q];
                }
            }
            std::copy(R[nb], R[nb] + stride, w.begin()); ord += nb; i += nb;
        }
    }
    bool covers(double x) const { return valid && x >= sig && x <= xmax_ok; }

    void add(double x) {
        const double y = x - sig; ord++; const int q = ord;
        double* W = w.data(); double* Er = e.data();
        if (q == 0) { W[0] = 1; Er[0] = 0; for (int m = 1; m <= M; m++) { W[m] = y * W[m - 1] / m; Er[m] = y * Er[m - 1] / m + 2 * U * W[m]; } return; }
        need_inv(M + q + 1); const double* iv = inv().data();
        double pw = W[0], pe = Er[0];
        for (int m = 1; m <= M; m++) {
            pw = (q * W[m] + y * pw) * iv[m + q];
            pe = (q * Er[m] + y * pe) * iv[m + q] + 3 * U * pw;
            W[m] = pw; Er[m] = pe;
        }
    }
    // Add without tracking the error bound (builds: additions only, which are stable). Call seal() afterwards.
    void add_fast(double x) {
        const double y = x - sig; ord++; const int q = ord; double* W = w.data();
        if (q == 0) { W[0] = 1; for (int m = 1; m <= M; m++) W[m] = y * W[m - 1] / m; return; }
        need_inv(M + q + 1); const double* iv = inv().data(); double pw = W[0];
        for (int m = 1; m <= M; m++) { pw = (q * W[m] + y * pw) * iv[m + q]; W[m] = pw; }
    }
    // Error bound after a build by additions: each addition adds at most three roundings to every entry and does not
    // amplify earlier relative errors (nonnegative terms), so |dw_m| <= (3 ord + 2) u w_m to first order.
    void seal() { const double r = (3.0 * ord + 2.0) * U; for (int m = 0; m <= M; m++) e[m] = r * w[m]; }
    void remove(double x) {
        const double y = x - sig; const int Q = ord; ord--;
        if (Q == 0) { reset(sig, xmax_ok, 0.0); return; }   // (not reached by the samplers: lists never become empty)
        double* W = w.data(); double* Er = e.data(); const double iQ = 1.0 / Q;
        for (int m = M; m >= 1; m--) {
            const double a = (m + Q) * W[m], b = y * W[m - 1];
            W[m] = (a - b) * iQ;
            Er[m] = ((m + Q) * Er[m] + y * Er[m - 1] + 3 * U * (a + b)) * iQ;
            if (W[m] < 0) W[m] = 0;                          // rounding below the error bound
        }
    }
    double sum() const { double s = 0; for (int m = 0; m <= M; m++) s += w[m]; return s; }
    double err() const { double s = 0; for (int m = 0; m <= M; m++) s += e[m]; return s; }
    bool accurate(double tol) const { return valid && err() <= tol * sum(); }
    // log e[x_0..x_q]
    double log_value() const { return sig - std::lgamma(ord + 1.0) + std::log(sum()); }
    // log e[x_0..x_q, x] for each of the n nodes xs (all >= sigma), without changing the state.
    // Eight independent recurrences are interleaved: each is a sequential chain in m.
    void add_logs(const double* xs, int n, double* out) const {
        const int q1 = ord + 1; need_inv(M + q1); const double* iv = inv().data(); const double* W = w.data();
        const double lc = sig - std::lgamma(q1 + 1.0);
        for (int b = 0; b < n; b += 8) {
            const int nb = std::min(8, n - b); double pw[8], S[8], y[8];
            for (int j = 0; j < 8; j++) { y[j] = j < nb ? xs[b + j] - sig : 0.0; pw[j] = 1.0; S[j] = 1.0; }
            for (int m = 1; m <= M; m++) {
                const double a = q1 * W[m], t = iv[m + q1];
                for (int j = 0; j < 8; j++) { pw[j] = (a + y[j] * pw[j]) * t; S[j] += pw[j]; }
            }
            for (int j = 0; j < nb; j++) out[b + j] = lc + std::log(S[j]);
        }
    }
    // As add_logs, and also log e[x_0..x_q, x, x] (x added twice) = log d/dx e[x_0..x_q, x]. The derivative of the
    // trial addition, d pw_m = (pw_{m-1} + y d pw_{m-1}) / (m + q1), has nonnegative terms like the addition itself.
    void add_logs2(const double* xs, int n, double* out1, double* out2) const {
        const int q1 = ord + 1; need_inv(M + q1); const double* iv = inv().data(); const double* W = w.data();
        const double lc = sig - std::lgamma(q1 + 1.0);
        for (int b = 0; b < n; b += 8) {
            const int nb = std::min(8, n - b); double pw[8], S[8], dp[8], D[8], y[8];
            for (int j = 0; j < 8; j++) { y[j] = j < nb ? xs[b + j] - sig : 0.0; pw[j] = 1.0; S[j] = 1.0; dp[j] = 0.0; D[j] = 0.0; }
            for (int m = 1; m <= M; m++) {
                const double a = q1 * W[m], t = iv[m + q1];
                for (int j = 0; j < 8; j++) { dp[j] = (pw[j] + y[j] * dp[j]) * t; pw[j] = (a + y[j] * pw[j]) * t; S[j] += pw[j]; D[j] += dp[j]; }
            }
            for (int j = 0; j < nb; j++) { out1[b + j] = lc + std::log(S[j]); out2[b + j] = lc + std::log(D[j]); }
        }
    }
    // Copy only what add_fast / add_logs / log_value use (no error bound, no scratch).
    void copy_core(const DDState& o) { w.assign(o.w.begin(), o.w.end()); ord = o.ord; M = o.M; sig = o.sig; xmax_ok = o.xmax_ok; valid = o.valid; }
};
