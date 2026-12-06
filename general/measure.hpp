// measure.hpp -- configuration estimators (v25 Sec. measurements, generalized).
//
// For a closed configuration with nodes E_0..E_q (E_q = E_0) and phase s, every estimator X_C satisfies
// sum_C w_C X_C = Tr[X e^{-beta H}]; the Monte Carlo average is <s X_C>/<s>. Notation: f_c[...] is the divided
// difference of exp(-c x) over the listed node energies; F = f_beta.
//
//   energy        H_C   = E_a + F[X\a]/F[X]                        (any node a; X = all nodes)
//   H^2           H2_C  = E_a^2 + (E_a+E_b) F[X\a]/F[X] + F[X\{a,b}]/F[X]
//   diagonal A    A_C   = sum_k omega_k A(z_k),  omega_k = -F[X+E_k]/(beta F[X])   (and the root form A(z_0))
//   off-diagonal  A = sum_g P_g Lambda_g; each displacement class g is matched to a multiset T_g of Hamiltonian
//                 labels (the "tail"). If the first |T_g| labels of the word are an ordering of T_g,
//                   A_C += lambda_g(z_0) / prod(tail amplitudes) * F[E_l..E_q]/F[X] / N_g(z_0),
//                 N_g(y) = number of orderings of T_g supported from y; likewise for the last |T_g| labels.
//   C_AB(tau)  = Tr[e^{-(beta-tau)H} A e^{-tau H} B]/Z:  B replaces the first l_B hops, A replaces hop k+1 (l_A = 1)
//                or sits at node k (l_A = 0):  sum_k b a_k f_tau[E_lB..E_k] f_{beta-tau}[E_{k+lA}..E_q] / F[X]
//   int_0^beta C_AB dtau:   f_tau f_{beta-tau} -> -F[union of the two node sets]
//   int_0^{beta/2} tau C_AB dtau (fidelity susceptibility):  with h = beta/2,
//        int_0^h tau f_tau[X] f_{beta-tau}[Y] = sum_j f_h[Y_j..Y_n] sum_{i in X} f_h[X + x_i + Y_0..Y_j]
//   (identities: tau f_tau[X] = -sum_i f_tau[X + x_i];  int_0^h f_tau[A] f_{h-tau}[B] dtau = -f_h[A + B];
//    Leibniz rule for f_{beta-tau} = f_{h-tau} * f_h).
#pragma once
#include "sampler.hpp"

struct Measure {
    const Model& m; Sampler& s; double beta;
    std::vector<std::string> names;
    std::vector<int> obs_ids;                       // observables measured (all)
    std::vector<std::pair<int, int>> corr; std::vector<double> taus;
    std::vector<std::pair<int, int>> sus; std::vector<int> fid;
    bool need_omega = false, need_P = false, need_S = false; int maxl_all = 0;
    int i_sign, i_sign_im, i_E, i_E2, i_q, i_Ediag, i_tag0, i_obs0, i_corr0, i_sus0, i_fid0;
    divdiff *D1, *D2;
    // per-configuration scratch
    std::map<double, double> omega;                 // u -> omega
    std::vector<double> lgP, lgS;                   // log|F[0..j]|, log|F[j..q]|
    double logF = 0;
    DDState DM; std::vector<double> mx, mlog, mu_, mout; // node-state scratch for the measurement
    std::vector<double> om;                              // omega of node k (filled once per measurement)
    // Diagonal observables along the walk: z_{k+1} differs from z_k only on the components that hop k displaces, so
    // A(z_{k+1}) = A(z_k) + sum over the terms touching those components of [term(z_{k+1}) - term(z_k)].
    // dtouch[o][t] lists those terms of observable o for label t (flagged -1 when it is most of them: full evaluation).
    std::vector<std::vector<std::vector<int>>> dtouch; std::map<int, std::vector<cplx>> dcache;
    cplx term(int i, const int* z) const {
        const CStr& c = m.os[i];
        if (!c.local_diag) return m.act(c, z);
        double a = 1.0; for (const LOp& o : c.ops) { int v = z[o.c]; if (o.nv[v] < 0) return 0.0; a *= o.fac[v].real(); }
        return c.coef * a;
    }
    cplx diag_full(const Obs& O, const int* z) const { cplx a = 0; for (int i : O.diag) a += term(i, z); return a; }
    const std::vector<cplx>& diag_vals(int o) {
        auto it = dcache.find(o); if (it != dcache.end()) return it->second;
        const Obs& O = m.obs[o]; const int q = s.q(); std::vector<cplx>& v = dcache[o]; v.resize(q + 1);
        v[0] = diag_full(O, s.st(0));
        for (int k = 1; k <= q; k++) {
            const std::vector<int>& L = dtouch[o][s.word[k - 1]];
            if (!L.empty() && L[0] < 0) { v[k] = diag_full(O, s.st(k)); continue; }
            cplx a = v[k - 1]; const int *z1 = s.st(k), *z0 = s.st(k - 1);
            for (int i : L) a += term(i, z1) - term(i, z0);
            v[k] = a;
        }
        return v;
    }
    void make_dtouch() {
        dtouch.assign(m.obs.size(), {});
        for (size_t o = 0; o < m.obs.size(); o++) {
            const Obs& O = m.obs[o]; dtouch[o].assign(m.labels.size(), {});
            for (size_t t = 0; t < m.labels.size(); t++) {
                std::vector<int>& L = dtouch[o][t];
                for (int i : O.diag) {
                    bool hit = false;
                    for (auto& d : m.labels[t].disp) { for (auto& op : m.os[i].ops) if (op.c == d.first) hit = true; for (int j : m.os[i].jw) if (j == d.first) hit = true; }
                    if (hit) L.push_back(i);
                }
                if (2 * L.size() > O.diag.size()) L.assign(1, -1);
            }
        }
    }
    void fill_om() { const int q = s.q(); om.resize(q + 1); for (int k = 0; k <= q; k++) om[k] = omega[-beta * s.En[k]]; }

    // Equal-time quantities from two node-state builds (Sec. 9.4 of the divided-differences book): adding nodes is
    // stable, so the prefix lists E_0..E_n are read off during one forward build, the suffix lists E_L..E_q during
    // one backward build, and every omega_k = F[X+E_k]/(beta F[X]) is one trial addition to the full state:
    // O(q M) in all, instead of one O(q^2) divided difference per distinct node. Returns false (caller uses the
    // Opitz kernel) when beta times the energy spread exceeds DDState::SMAX.
    // The sampler's Taylor state holds the current node multiset; refresh_kernel() rebuilds it just before every
    // measurement, so it is as accurate as a fresh build. Then logF is free, the prefix lists E_0..E_n (n >= q+1-need)
    // and the suffix lists E_L..E_q (L <= maxl) are a few node removals from copies, and the omega_k are trial
    // additions to it. Removals are checked against the carried error bound; any failure falls back to the builds.
    long ds_reused = 0, ds_tried = 0; bool allow_reuse = true;
    bool state_usable(int q) const { return allow_reuse && s.use_dds && !s.dstale && s.DS.valid && s.DS.ord == q && s.DS.accurate(1e-12); }
    bool from_sampler_state(int q, int need, double& H, double& H2) {
        if (!state_usable(q)) return false;
        ds_tried++;
        const DDState& F = s.DS; const std::vector<double>& E = s.En; const double lb = s.lbeta, tol = 1e-12;
        mlog.assign(q + 2, -INFINITY); logF = mlog[q + 1] = F.log_value() + q * lb;
        DM.copy_core(F); DM.e = F.e;
        for (int i = q; i >= std::max(1, q + 1 - need); i--) {          // remove E_q, E_{q-1}, ...: nodes 0..i-1 remain
            DM.remove(mx[i]); if (!DM.accurate(tol)) return false; mlog[i] = DM.log_value() + (i - 1) * lb;
        }
        if (need_P) {
            lgP.assign(q + 1, -INFINITY); lgS.assign(q + 1, -INFINITY); lgP[q] = lgS[0] = logF;
            for (int L = 1; L <= maxl_all && L <= q; L++) lgP[q - L] = mlog[q - L + 1];
            DM.copy_core(F); DM.e = F.e;
            for (int L = 1; L <= maxl_all && L <= q; L++) {             // remove E_0..E_{L-1}: nodes L..q remain
                DM.remove(mx[L - 1]); if (!DM.accurate(tol)) return false; lgS[L] = DM.log_value() + (q - L) * lb;
            }
        }
        H = E[q]; H2 = E[q] * E[q];
        if (q >= 1) {
            double r1 = -std::exp(mlog[q] - logF); H += r1; H2 += (E[q] + E[q - 1]) * r1;
            if (q >= 2) H2 += std::exp(mlog[q - 1] - logF);
        }
        mu_.assign(mx.begin(), mx.end()); std::sort(mu_.begin(), mu_.end()); mu_.erase(std::unique(mu_.begin(), mu_.end()), mu_.end());
        mout.resize(mu_.size()); F.add_logs(mu_.data(), mu_.size(), mout.data());
        omega.clear();
        for (size_t i = 0; i < mu_.size(); i++) omega[mu_[i]] = std::exp(mout[i] + (q + 1) * lb - logF) / beta;
        return true;
    }
    bool dds_scalars(int q, double& H, double& H2) {
        const std::vector<double>& E = s.En; mx.resize(q + 1); double lo = 0, hi = 0;
        for (int i = 0; i <= q; i++) { mx[i] = -beta * E[i]; if (!i || mx[i] < lo) lo = mx[i]; if (!i || mx[i] > hi) hi = mx[i]; }
        if (hi - lo > DDState::SMAX) return false;
        const double lb = s.lbeta; const int need = std::max(2, need_P ? maxl_all : 0);
        if (from_sampler_state(q, need, H, H2)) { ds_reused++; return true; }
        // forward: mlog[n] = log|F[E_0..E_{n-1}]| for n >= q+1-need
        mlog.assign(q + 2, -INFINITY); DM.reset(lo, hi, 0.0);
        { int n0 = std::max(0, q + 1 - need - 1); DM.add_many(mx.data(), n0);
          for (int i = n0; i <= q; i++) { DM.add_fast(mx[i]); int n = i + 1; if (n >= q + 1 - need) mlog[n] = DM.log_value() + i * lb; } }
        logF = mlog[q + 1];
        H = E[q]; H2 = E[q] * E[q];
        if (q >= 1) {
            double r1 = -std::exp(mlog[q] - logF); H += r1; H2 += (E[q] + E[q - 1]) * r1;
            if (q >= 2) H2 += std::exp(mlog[q - 1] - logF);
        }
        // omega for the distinct nodes
        mu_.assign(mx.begin(), mx.end()); std::sort(mu_.begin(), mu_.end()); mu_.erase(std::unique(mu_.begin(), mu_.end()), mu_.end());
        mout.resize(mu_.size()); DM.add_logs(mu_.data(), mu_.size(), mout.data());
        omega.clear();
        for (size_t i = 0; i < mu_.size(); i++) omega[mu_[i]] = std::exp(mout[i] + (q + 1) * lb - logF) / beta;
        if (need_P) {
            lgP.assign(q + 1, -INFINITY); lgS.assign(q + 1, -INFINITY); lgP[q] = lgS[0] = logF;
            for (int L = 1; L <= maxl_all && L <= q; L++) lgP[q - L] = mlog[q - L + 1];
            DM.reset(lo, hi, 0.0);
            for (int i = q; i >= 1; i--) { DM.add_fast(mx[i]); int L = i; if (L <= maxl_all) lgS[L] = DM.log_value() + (q - L) * lb; }
        }
        return true;
    }

    Measure(const Model& mm, Sampler& ss) : m(mm), s(ss), beta(ss.beta) { D1 = new divdiff(64, 8); D2 = new divdiff(64, 8); }
    ~Measure() { delete D1; delete D2; }
    int find_obs(const std::string& n) const { for (size_t i = 0; i < m.obs.size(); i++) if (m.obs[i].name == n) return i; die("unknown observable " + n); return -1; }
    void setup() {
        names = {"sign", "sign_im", "E", "E2", "q", "Ediag"};
        i_sign = 0; i_sign_im = 1; i_E = 2; i_E2 = 3; i_q = 4; i_Ediag = 5; need_omega = true;
        i_tag0 = names.size(); for (auto& t : m.tags) names.push_back("H_" + t);
        i_obs0 = names.size();
        for (size_t o = 0; o < m.obs.size(); o++) {
            obs_ids.push_back(o); names.push_back(m.obs[o].name); names.push_back(m.obs[o].name + "_root");
            if (!m.obs[o].groups.empty()) { need_P = true; if (m.obs[o].maxl > 1) need_S = true; maxl_all = std::max(maxl_all, m.obs[o].maxl); }
        }
        i_corr0 = names.size();
        for (auto& c : corr) for (double t : taus) {
            char b[256]; snprintf(b, sizeof b, "C[%s,%s](%g)", m.obs[c.first].name.c_str(), m.obs[c.second].name.c_str(), t); names.push_back(b);
        }
        i_sus0 = names.size();
        for (auto& c : sus) names.push_back("chi[" + m.obs[c.first].name + "," + m.obs[c.second].name + "]");
        i_fid0 = names.size();
        for (int a : fid) names.push_back("J[" + m.obs[a].name + "]");
        auto chk = [&](int o) { if (!m.obs[o].single) die("--chi/--fidsus need observables whose off-diagonal terms are reached through one Hamiltonian label each: " + m.obs[o].name); };
        for (auto& c : sus) { chk(c.first); chk(c.second); }
        for (int a : fid) chk(a);
        for (double t : taus) if (t < 0 || t > beta) die("tau must lie in [0, beta]");
        make_dtouch();
    }
    int size() const { return names.size(); }

    // log|f_c[vals_0..vals_j]| for j = 0..n-1 (sign (-1)^j)
    void prefix(divdiff* D, const std::vector<double>& E, double c, std::vector<double>& lg) {
        int n = E.size(); lg.assign(n, -INFINITY);
        if (c <= 0) { lg[0] = 0; return; }
        std::vector<double> u(n); for (int i = 0; i < n; i++) u[i] = -c * E[i];
        D->Build(&u[0], n); double lc = std::log(c);
        for (int j = 0; j < n; j++) lg[j] = D->divdiffs[j].logabs() - std::lgamma(j + 1.0) + j * lc;
    }
    // Same as prefix() from one node-state build (additions only, one snapshot per node): O(n M) instead of the
    // extended-range O(n^2) build. Returns false when c times the spread exceeds DDState::SMAX.
    DDState DC, DF, DT; std::vector<double> cx;
    bool dprefix(const double* E, int n, double c, std::vector<double>& lg) {
        lg.assign(n, -INFINITY);
        if (c <= 0) { lg[0] = 0; return true; }
        cx.resize(n); double lo = 0, hi = 0;
        for (int i = 0; i < n; i++) { cx[i] = -c * E[i]; if (!i || cx[i] < lo) lo = cx[i]; if (!i || cx[i] > hi) hi = cx[i]; }
        if (hi - lo > DDState::SMAX) return false;
        DC.reset(lo, hi, 0.0); const double lc = std::log(c);
        for (int j = 0; j < n; j++) { DC.add_fast(cx[j]); lg[j] = DC.log_value() + j * lc; }
        return true;
    }
    void pre(divdiff* D, const std::vector<double>& E, double c, std::vector<double>& lg) {
        if (!(s.use_dds && dprefix(E.data(), E.size(), c, lg))) prefix(D, E, c, lg);
    }
    static double sgn(int nnodes) { return (nnodes - 1) & 1 ? -1.0 : 1.0; }
    // ratio f(numerator nodes)/F[X] as a signed double, given log magnitudes and node counts
    double ratio(double lgnum, int nnum) const { int q = s.q(); return sgn(nnum) * sgn(q + 1) * std::exp(lgnum - logF); }

    void compute_omega() {
        omega.clear(); divdiff* K = s.K; int n = K->CurrentLength - 1;
        for (int k = 0; k <= s.q(); k++) {
            double u = -beta * s.En[k]; if (omega.count(u)) continue;
            K->AddElement(u); omega[u] = (K->divdiffs[n + 1] / K->divdiffs[n]).get_double() / (n + 1); K->RemoveElement();
        }
    }
    bool match(int j0, const std::vector<int>& T) const {
        int L = T.size(); if (L == 1) return s.word[j0] == T[0];
        int w[4]; for (int k = 0; k < L; k++) w[k] = s.word[j0 + k]; std::sort(w, w + L); return std::equal(w, w + L, T.begin());
    }
    cplx offdiag_equal_time(const Obs& O, bool both) {
        int q = s.q(); cplx v = 0;
        for (auto& G : O.groups) for (auto& T : G.tails) {
            int L = T.size(); if (q < L) continue;
            if (match(0, T)) {
                cplx den = 1; for (int k = 0; k < L; k++) den *= s.A[k];
                int N = G.norm ? m.n_valid(G, s.st(0)) : 1;
                v += m.obs_group(G, s.st(0)) / den * ratio(lgS[L], q - L + 1) / (double)N * (both ? 0.5 : 1.0);
            }
            if (both && match(q - L, T)) {
                cplx den = 1; for (int k = q - L; k < q; k++) den *= s.A[k];
                int N = G.norm ? m.n_valid(G, s.st(q - L)) : 1;
                v += m.obs_group(G, s.st(q - L)) / den * ratio(lgP[q - L], q - L + 1) / (double)N * 0.5;
            }
        }
        return v;
    }
    // coefficient arrays for correlators: a[l][k] = (observable replacing hops k+1..k+l, or diagonal at node k for l = 0)
    void coefs(const Obs& O, std::vector<std::vector<cplx>>& a) {
        int q = s.q(); a.assign(O.maxl + 1, std::vector<cplx>());
        a[0].assign(q + 1, 0.0); for (int l = 1; l <= O.maxl; l++) a[l].assign(std::max(0, q - l + 1), 0.0);
        if (!O.diag.empty()) { const std::vector<cplx>& dv = diag_vals(&O - &m.obs[0]); for (int k = 0; k <= q; k++) a[0][k] = dv[k]; }
        if (O.groups.empty()) return;
        if (O.single) { for (int k = 0; k < q; k++) { int g = O.g1[s.word[k]]; if (g >= 0) a[1][k] = m.obs_group(O.groups[g], s.st(k)) / s.A[k]; } return; }
        for (auto& G : O.groups) for (auto& T : G.tails) {
            int L = T.size();
            for (int k = 0; k + L <= q; k++) if (match(k, T)) {
                cplx den = 1; for (int j = k; j < k + L; j++) den *= s.A[j];
                a[L][k] += m.obs_group(G, s.st(k)) / den / (double)(G.norm ? m.n_valid(G, s.st(k)) : 1);
            }
        }
    }
    void measure(std::vector<double>& v) {
        v.assign(size(), 0.0); dcache.clear();
        int q = s.q(); cplx ph = s.phase(); double p = ph.real();
        v[i_sign] = p; v[i_sign_im] = ph.imag(); v[i_q] = p * q;
        for (int t : s.word) v[i_tag0 + m.labels[t].tag] += -p / beta;
        double H, H2;
        if (s.use_dds && dds_scalars(q, H, H2)) {
        } else if (s.use_opitz) {
            // every quantity below is one full divided difference in double precision (opitz.hpp)
            const std::vector<double>& E = s.En; OpitzScratch& W = s.OW;
            auto ld = [&](const double* x, int n) { return log_dd(x, n, beta, W); };
            logF = ld(&E[0], q + 1);
            H = E[q]; H2 = E[q] * E[q];                              // node a = q, node b = q-1
            if (q >= 1) {
                double r1 = -std::exp(ld(&E[0], q) - logF); H += r1; H2 += (E[q] + E[q - 1]) * r1;
                if (q >= 2) H2 += std::exp(ld(&E[0], q - 1) - logF);
            }
            omega.clear(); std::vector<double> x(E.begin(), E.end()); x.push_back(0.0);
            for (int k = 0; k <= q; k++) {
                double u = -beta * E[k]; if (omega.count(u)) continue;
                x[q + 1] = E[k]; omega[u] = std::exp(ld(&x[0], q + 2) - logF) / beta;
            }
            if (need_P) {
                lgP.assign(q + 1, -INFINITY); lgS.assign(q + 1, -INFINITY); lgP[q] = lgS[0] = logF;
                for (int L = 1; L <= maxl_all && L <= q; L++) { lgP[q - L] = ld(&E[0], q - L + 1); lgS[L] = ld(&E[L], q - L + 1); }
            }
        } else {
            divdiff* K = s.K; int n = K->CurrentLength - 1;
            logF = logG_of(s.K) + q * s.lbeta;
            double Ea = -K->z[n] / beta; H = Ea; H2 = Ea * Ea;
            if (n >= 1) {
                double Eb = -K->z[n - 1] / beta, r1 = (K->divdiffs[n - 1] / K->divdiffs[n]).get_double() * n / (-beta);
                H += r1; H2 += (Ea + Eb) * r1;
                if (n >= 2) H2 += (K->divdiffs[n - 2] / K->divdiffs[n]).get_double() * n * (n - 1.0) / (beta * beta);
            }
            compute_omega();
            if (need_P) { std::vector<double> E0(s.En.begin(), s.En.end()); prefix(D1, E0, beta, lgP);
                if (need_S) { std::vector<double> Er(s.En.rbegin(), s.En.rend()), t; prefix(D1, Er, beta, t); lgS.assign(q + 1, 0); for (int j = 0; j <= q; j++) lgS[j] = t[q - j]; }
                else { lgS.assign(q + 1, -INFINITY); lgS[0] = lgP[q]; if (q >= 1) lgS[1] = lgP[q - 1]; } }
        }
        v[i_E] = p * H; v[i_E2] = p * H2;
        fill_om();
        double ed = 0; for (int k = 0; k <= q; k++) ed += om[k] * s.En[k];
        v[i_Ediag] = p * ed;
        for (size_t oi = 0; oi < obs_ids.size(); oi++) {
            const Obs& O = m.obs[obs_ids[oi]];
            cplx dw = 0, dr = 0;
            if (!O.diag.empty()) { const std::vector<cplx>& dv = diag_vals(obs_ids[oi]); for (int k = 0; k <= q; k++) dw += om[k] * dv[k]; dr = dv[0]; }
            cplx off = O.groups.empty() ? cplx(0) : offdiag_equal_time(O, true), offr = O.groups.empty() ? cplx(0) : offdiag_equal_time(O, false);
            v[i_obs0 + 2 * oi] = (ph * (dw + off)).real(); v[i_obs0 + 2 * oi + 1] = (ph * (dr + offr)).real();
        }
        if (!corr.empty() || !sus.empty() || !fid.empty()) correlators(v, ph);
    }

    void correlators(std::vector<double>& v, cplx ph) {
        int q = s.q(); const std::vector<double>& E = s.En;
        std::map<int, std::vector<std::vector<cplx>>> cf;
        auto get = [&](int o) -> std::vector<std::vector<cplx>>& {
            auto it = cf.find(o); if (it != cf.end()) return it->second;
            auto& r = cf[o]; coefs(m.obs[o], r); return r;
        };
        auto bcoef = [&](int o, cplx& b0, cplx& b1) {
            auto& r = get(o); b0 = r[0][0]; b1 = (r.size() > 1 && q > 0) ? r[1][0] : cplx(0);
        };
        // ---- C(tau): B replaces the first lB hops (or acts at the root), A replaces hops k+1..k+lA
        if (!corr.empty()) {
            int lBmax = 0; for (auto& c : corr) lBmax = std::max(lBmax, m.obs[c.second].maxl);
            std::vector<double> Er(E.rbegin(), E.rend());
            for (size_t ti = 0; ti < taus.size(); ti++) {
                double tau = taus[ti]; std::vector<std::vector<double>> P(lBmax + 1); std::vector<double> St, Sx;
                for (int lB = 0; lB <= lBmax && lB <= q; lB++) { std::vector<double> El(E.begin() + lB, E.end()); pre(D1, El, tau, P[lB]); }
                pre(D2, Er, beta - tau, Sx); St.assign(q + 1, 0); for (int j = 0; j <= q; j++) St[j] = Sx[q - j];
                for (size_t ci = 0; ci < corr.size(); ci++) {
                    auto& a = get(corr[ci].first); auto& bb = get(corr[ci].second);
                    cplx c = 0;
                    for (int lB = 0; lB < (int)bb.size() && lB <= q; lB++) {
                        if (bb[lB].empty()) continue; cplx b = bb[lB][0]; if (b == 0.0) continue;
                        for (int lA = 0; lA < (int)a.size(); lA++)
                            for (int k = lB; k + lA <= q; k++) {
                                cplx ak = a[lA][k]; if (ak == 0.0) continue;
                                double lp = P[lB][k - lB], ls = St[k + lA]; if (!std::isfinite(lp) || !std::isfinite(ls)) continue;
                                // f_tau[np nodes] f_{beta-tau}[ns nodes] / F[X], each with sign (-1)^(nodes-1)
                                int np = k - lB + 1, ns = q - k - lA + 1;
                                c += b * ak * (sgn(np) * sgn(ns) * sgn(q + 1) * std::exp(lp + ls - logF));
                            }
                    }
                    v[i_corr0 + ci * taus.size() + ti] = (ph * c).real();
                }
            }
        }
        // ---- int_0^beta C dtau
        if (!sus.empty()) {
            std::map<double, double> lg1;           // log|F[nodes 1..q + E]|
            double lgF1 = 0;
            bool done = false;
            if (q > 0 && s.use_dds) {                  // one node-state build over nodes 1..q, one trial addition per distinct node
                std::vector<double> u(q); double lo = 0, hi = 0;
                for (int i = 0; i < q; i++) { u[i] = -beta * E[i + 1]; if (!i || u[i] < lo) lo = u[i]; if (!i || u[i] > hi) hi = u[i]; }
                if (hi - lo <= DDState::SMAX) {
                    bool reuse = false;                     // nodes 1..q = the sampler's state minus node 0
                    if (state_usable(q)) { DC.copy_core(s.DS); DC.e = s.DS.e; DC.remove(-beta * E[0]); reuse = DC.accurate(1e-12); }
                    if (!reuse) { DC.reset(lo, hi, 0.0); DC.add_many(u.data(), q); }
                    lgF1 = DC.log_value() + (q - 1) * s.lbeta;
                    std::vector<double> ud(u); std::sort(ud.begin(), ud.end()); ud.erase(std::unique(ud.begin(), ud.end()), ud.end());
                    std::vector<double> o(ud.size()); DC.add_logs(ud.data(), ud.size(), o.data());
                    for (size_t i = 0; i < ud.size(); i++) lg1[ud[i]] = o[i] + q * s.lbeta;
                    done = true;
                }
            }
            if (q > 0 && !done) {
                std::vector<double> u(q); for (int i = 0; i < q; i++) u[i] = -beta * E[i + 1];
                D1->Build(&u[0], q); int nn = q - 1; lgF1 = D1->divdiffs[nn].logabs() - std::lgamma(nn + 1.0) + nn * s.lbeta;
                for (int k = 1; k <= q; k++) { double uk = -beta * E[k]; if (lg1.count(uk)) continue;
                    D1->AddElement(uk); lg1[uk] = D1->divdiffs[nn + 1].logabs() - std::lgamma(nn + 2.0) + (nn + 1) * s.lbeta; D1->RemoveElement(); }
            }
            for (size_t ci = 0; ci < sus.size(); ci++) {
                auto& aa = get(sus[ci].first); cplx b0, b1; bcoef(sus[ci].second, b0, b1); cplx c = 0;
                std::vector<cplx> z0; auto& a0 = aa[0]; auto& a1 = aa.size() > 1 ? aa[1] : z0; struct { std::vector<cplx>& first; std::vector<cplx>& second; } a{a0, a1};
                if (b0 != 0.0) {
                    for (int k = 0; k <= q; k++) if (a.first[k] != 0.0) c += b0 * a.first[k] * beta * om[k];
                    for (int k = 0; k < (int)a.second.size(); k++) if (a.second[k] != 0.0) c += -b0 * a.second[k];
                }
                if (b1 != 0.0 && q > 0) {
                    for (int k = 1; k <= q; k++) if (a.first[k] != 0.0) c += -b1 * a.first[k] * ratio(lg1[-beta * E[k]], q + 1);
                    for (int k = 1; k < (int)a.second.size(); k++) if (a.second[k] != 0.0) c += -b1 * a.second[k] * ratio(lgF1, q);
                }
                v[i_sus0 + ci] = (ph * c).real();
            }
        }
        // ---- int_0^{beta/2} tau C_AA dtau
        if (!fid.empty()) {
            double h = beta / 2, lh = std::log(h);
            std::vector<double> Er(E.rbegin(), E.rend()), Rx, R(q + 1);
            pre(D2, Er, h, Rx); for (int j = 0; j <= q; j++) R[j] = Rx[q - j];   // log|f_h[nodes j..q]|, q-j+1 nodes
            for (size_t fi = 0; fi < fid.size(); fi++) {
                auto& aa = get(fid[fi]); cplx b0, b1; bcoef(fid[fi], b0, b1); cplx c = 0;
                std::vector<cplx> z0; auto& a0 = aa[0]; auto& a1 = aa.size() > 1 ? aa[1] : z0; struct { std::vector<cplx>& first; std::vector<cplx>& second; } a{a0, a1};
                bool any0 = false, any1 = false; for (auto& x : a.first) if (x != 0.0) any0 = true; for (auto& x : a.second) if (x != 0.0) any1 = true;
                for (int lB = 0; lB <= 1; lB++) {
                    cplx b = lB ? b1 : b0; if (b == 0.0 || (lB && q == 0)) continue;
                    std::vector<cplx> J0(q + 1, 0.0), J1(q + 1, 0.0);
                    // T_p = nodes lB..p is kept as a node state (one addition per p); every f_h[T_p + v] is a trial
                    // addition and f_h[T_p + v + v] its derivative (add_logs2), so a step costs O(nd M) instead of
                    // O(nd q) extended-range additions/removals. Close distinct pairs use one extra state copy.
                    bool dd = s.use_dds;
                    if (dd) {
                        double lo = 0, hi = 0;
                        for (int p = lB; p <= q; p++) { double x = -h * E[p]; if (p == lB || x < lo) lo = x; if (p == lB || x > hi) hi = x; }
                        if (hi - lo > DDState::SMAX) dd = false; else DF.reset(lo, hi, 0.0);
                    }
                    if (!dd) D1->CurrentLength = 0;
                    std::vector<double> dv, xv;                // distinct node energies in nodes lB..p (and -h E)
                    std::vector<int> id(q + 1, -1);            // node k -> index in dv
                    std::vector<double> lg1, lg2, g1, g2, yv, xs, os; std::vector<int> js;
                    for (int p = lB; p <= q; p++) {
                        if (dd) DF.add_fast(-h * E[p]); else D1->AddElement(-h * E[p]);
                        { int i = (int)(std::find(dv.begin(), dv.end(), E[p]) - dv.begin());
                          if (i == (int)dv.size()) { dv.push_back(E[p]); xv.push_back(-h * E[p]); } id[p] = i; }
                        const int len = p - lB + 1;              // nodes in T_p
                        const int nd = dv.size(); lg1.resize(nd); lg2.resize(nd);
                        if (dd) {
                            if (any0) DF.add_logs2(xv.data(), nd, lg1.data(), lg2.data()); else DF.add_logs(xv.data(), nd, lg1.data());
                            for (int i = 0; i < nd; i++) { lg1[i] += len * lh; lg2[i] += (len + 1) * lh; }
                        } else
                            for (int i = 0; i < nd; i++) {
                                D1->AddElement(-h * dv[i]); lg1[i] = D1->divdiffs[len].logabs() - std::lgamma(len + 1.0) + len * lh; D1->RemoveElement();
                            }
                        double sc = -INFINITY; for (double x : lg1) sc = std::max(sc, x);
                        g1.resize(nd); for (int i = 0; i < nd; i++) g1[i] = sgn(len + 1) * std::exp(lg1[i] - sc);
                        double wR = std::exp(R[p] + sc - logF) * sgn(q - p + 1) * sgn(q + 1);   // R_p * exp(sc) / F[X]
                        if (any1 && p > lB) {
                            double cum = 0;
                            for (int k = lB; k < p && k < q; k++) { cum += g1[id[k]]; J1[k] += wR * cum; }
                        }
                        if (any0) {
                            g2.resize((size_t)nd * nd);
                            for (int i = 0; i < nd; i++) {
                                js.clear();
                                for (int j = i; j < nd; j++) {
                                    double val;
                                    if (i != j && h * std::fabs(dv[i] - dv[j]) >= 0.1) val = (g1[i] - g1[j]) / (dv[i] - dv[j]);
                                    else if (dd && i == j) val = sgn(len + 2) * std::exp(lg2[i] - sc);
                                    else if (dd) { js.push_back(j); continue; }
                                    else {
                                        D1->AddElement(-h * dv[i]); D1->AddElement(-h * dv[j]);
                                        double lg = D1->divdiffs[len + 1].logabs() - std::lgamma(len + 2.0) + (len + 1) * lh;
                                        D1->RemoveElement(); D1->RemoveElement();
                                        val = sgn(len + 2) * std::exp(lg - sc);
                                    }
                                    g2[(size_t)i * nd + j] = g2[(size_t)j * nd + i] = val;
                                }
                                if (!js.empty()) {                // close distinct pairs (h |dE| < 0.1): T_p + v_i, then trial additions
                                    DT.copy_core(DF); DT.add_fast(xv[i]);
                                    xs.resize(js.size()); os.resize(js.size()); for (size_t t = 0; t < js.size(); t++) xs[t] = xv[js[t]];
                                    DT.add_logs(xs.data(), xs.size(), os.data());
                                    for (size_t t = 0; t < js.size(); t++)
                                        g2[(size_t)i * nd + js[t]] = g2[(size_t)js[t] * nd + i] = sgn(len + 2) * std::exp(os[t] + (len + 1) * lh - sc);
                                }
                            }
                            // J0[k] += wR sum_{i=lB..k} g2[k, i]: directly, or by a running column sum when nd is small
                            long direct = 0; for (int k = lB; k <= p; k++) if (a.first[k] != 0.0) direct += k - lB + 1;
                            if ((long)nd * len < direct) {
                                yv.assign(nd, 0.0);
                                for (int k = lB; k <= p; k++) {
                                    const double* col = &g2[(size_t)id[k] * nd]; for (int j = 0; j < nd; j++) yv[j] += col[j];
                                    if (a.first[k] != 0.0) J0[k] += wR * yv[id[k]];
                                }
                            } else
                                for (int k = lB; k <= p; k++) {
                                    if (a.first[k] == 0.0) continue;
                                    const double* row = &g2[(size_t)id[k] * nd]; double Q = 0;
                                    for (int i = lB; i <= k; i++) Q += row[id[i]];
                                    J0[k] += wR * Q;
                                }
                        }
                    }
                    for (int k = lB; k <= q; k++) c += b * a.first[k] * J0[k];
                    for (int k = lB; k < (int)a.second.size(); k++) c += b * a.second[k] * J1[k];
                }
                v[i_fid0 + fi] = (ph * c).real();
            }
        }
    }
};
