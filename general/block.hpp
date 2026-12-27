// block.hpp -- discrete block-history Gibbs update (opt-in move "block").
//
// A block B is a small set of components with joint values x = 0..d-1; the exterior y is everything else. With the
// exterior history held fixed, the update redraws the root value of the block and its complete history, changing the
// expansion order freely. No imaginary times are drawn and there is no Metropolis step.
//
//  1. Reference energy C(y) >= max_x E(x, y) for every exterior state of the walk; lambda_r = C(y_r) - E_r >= 0.
//  2. Null counts k_r at the q + 1 occurrences, from the law
//         P(k | walk) = F(C_0^[1+k_0], ..., C_q^[1+k_q]) prod_r lambda_r^{k_r} / F(E_0, ..., E_q),
//     F = e^{-beta[.]} the positive divided difference. Sampler: N ~ Poisson(beta Lambda), Lambda = max_r lambda_r;
//     each candidate is allocated to an occurrence with probability (1 + b_r) F(D_b, E_r) / (beta F(D_b)), D_b the
//     old nodes with multiplicities 1 + b_r; after all N are placed, k_r ~ Binomial(b_r, lambda_r / Lambda).
//  3. With k_r null steps inserted at occurrence r, every block history on the retained list of exterior states has
//     the same divided difference F(C...). Its conditional law is a product of d x d nonnegative transfers: for a
//     slot with unchanged exterior, diagonal C(y) - E(x, y) and off-diagonal |H| between block values; for an
//     exterior change, |H| between every pair of block values (diagonal included).
//  4. Root and closed bridge by forward products and backward sampling; steps that leave the full state unchanged
//     are deleted and labels are read off the displacements.
// Exterior changes whose label neither acts on the block nor has a partner label that does are proportional to the
// identity and are skipped; if they also leave the block's neighbourhood unchanged, the slot transfer is reused.
#pragma once
#include "sampler.hpp"

struct BlockUpdate {
    Sampler& s; const Model& m;
    struct Blk {
        std::vector<int> comps, vals;        // vals[x * comps.size() + i] = value of comps[i] in block state x
        int d = 1;
        std::vector<int> dterms;             // diagonal strings that involve the block
        std::vector<int> tint;               // d*d: block-only label x -> x' (-1: none)
        std::vector<std::vector<int>> alt;   // per label t (exterior-changing): d*d partner labels with t's exterior part
        std::vector<char> ext, far, inb;     // per label: changes the exterior; identity transfer and same slot matrix; component in block
    };
    std::vector<Blk> blocks;
    double eta = 0.0; bool rankone = true, fast_dd = true, verify = false; int direct_max = 8;   // (tests) 0 forces the rejection form
    // statistics
    long n_att = 0, n_open = 0, n_changed = 0, n_root = 0, n_order = 0, n_cand = 0, n_kept = 0, n_slots = 0, n_dd = 0, n_slow = 0, n_seg = 0, n_rej = 0;
    double sum_dq = 0, max_norm_dev = 0; long max_L = 0;
    bool profile = false; double tstage[5] = {0, 0, 0, 0, 0};   // segments, counts, transfers + products, bridge + labels, install
    using Clk = std::chrono::steady_clock; Clk::time_point tp;
    void lap(int i) { if (!profile) return; auto t = Clk::now(); tstage[i] += std::chrono::duration<double>(t - tp).count(); tp = t; }

    BlockUpdate(Sampler& ss) : s(ss), m(ss.m) {}

    int xof(const Blk& B, const int* z) const {
        for (int x = 0; x < B.d; x++) { bool ok = true; for (size_t i = 0; i < B.comps.size(); i++) if (B.vals[x * B.comps.size() + i] != z[B.comps[i]]) { ok = false; break; } if (ok) return x; }
        die("block: state outside the block domain"); return -1;
    }
    void setx(const Blk& B, int x, int* z) const { for (size_t i = 0; i < B.comps.size(); i++) z[B.comps[i]] = B.vals[x * B.comps.size() + i]; }

    void add_block(const std::vector<int>& comps) {
        Blk B; B.comps = comps; const int nb = comps.size(), M = m.labels.size();
        for (int c : comps) { if (c < 0 || c >= m.nc) die("block: component out of range"); B.d *= m.comps[c].nval(); }
        if (B.d > 64) die("block: more than 64 block states");
        B.vals.resize((size_t)B.d * nb);
        for (int x = 0; x < B.d; x++) { int r = x; for (int i = nb - 1; i >= 0; i--) { int n = m.comps[comps[i]].nval(); B.vals[x * nb + i] = r % n; r /= n; } }
        B.inb.assign(m.nc, 0); for (int c : comps) B.inb[c] = 1;
        for (int c : comps) for (int i : s.comp_diag[c]) if (std::find(B.dterms.begin(), B.dterms.end(), i) == B.dterms.end()) B.dterms.push_back(i);
        auto bdisp = [&](int x, int x2, std::map<int, int>& acc) { for (int i = 0; i < nb; i++) acc[comps[i]] += B.vals[x2 * nb + i] - B.vals[x * nb + i]; };
        auto find = [&](const std::map<int, int>& acc) { auto it = m.lab_of.find(m.dnorm(acc)); return it == m.lab_of.end() ? -1 : it->second; };
        B.tint.assign(B.d * B.d, -1);
        for (int x = 0; x < B.d; x++) for (int x2 = 0; x2 < B.d; x2++) if (x != x2) { std::map<int, int> acc; bdisp(x, x2, acc); B.tint[x * B.d + x2] = find(acc); }
        // neighbourhood: components the local energies and the block-only amplitudes depend on
        std::vector<char> nbr(m.nc, 0);
        auto mark = [&](const CStr& cs) { for (auto& o : cs.ops) nbr[o.c] = 1; for (int j : cs.jw) nbr[j] = 1; };
        for (int i : B.dterms) mark(m.hs[i]);
        for (int t : B.tint) if (t >= 0) for (int i : m.labels[t].strs) mark(m.hs[i]);
        B.ext.assign(M, 0); B.far.assign(M, 0); B.alt.assign(M, {});
        for (int t = 0; t < M; t++) {
            std::map<int, int> e; for (auto& dd : m.labels[t].disp) if (!B.inb[dd.first]) e[dd.first] = dd.second;
            if (e.empty()) continue;
            B.ext[t] = 1; B.alt[t].assign(B.d * B.d, -1); bool ident = true;
            for (int x = 0; x < B.d; x++) for (int x2 = 0; x2 < B.d; x2++) {
                std::map<int, int> acc = e; bdisp(x, x2, acc); int u = find(acc); B.alt[t][x * B.d + x2] = u;
                if (x != x2 && u >= 0) ident = false;
                if (x == x2 && u >= 0) for (int c : comps) if (s.lab_touch[u][c]) ident = false;
            }
            bool nb_touch = false; for (auto& dd : m.labels[t].disp) if (nbr[dd.first]) nb_touch = true;
            B.far[t] = ident && !nb_touch;
        }
        blocks.push_back(B);
    }
    void make_blocks(const std::string& kind) {
        blocks.clear();
        if (kind == "sites") { for (int c = 0; c < m.nc; c++) add_block({c}); }
        else if (kind == "bonds") {      // pairs of components moved together by some label
            std::set<std::pair<int, int>> P;
            for (auto& L : m.labels) for (size_t i = 0; i < L.disp.size(); i++) for (size_t j = i + 1; j < L.disp.size(); j++) P.insert({L.disp[i].first, L.disp[j].first});
            for (auto& p : P) add_block({p.first, p.second});
            if (blocks.empty()) die("--blocks bonds: no label moves two components");
        } else {                         // explicit: "0,1;2,3"
            std::string cur; std::vector<int> v; auto flush = [&]() { if (!cur.empty()) { v.push_back(std::stoi(cur)); cur.clear(); } };
            for (char ch : kind + ";") { if (ch == ',') flush(); else if (ch == ';') { flush(); if (!v.empty()) add_block(v); v.clear(); } else cur += ch; }
            if (blocks.empty()) die("--blocks sites|bonds|c,c;c,c;...");
        }
    }

    // ---- scratch
    struct Seg { std::vector<double> T, lam; };            // slot transfer (d*d, departure rows) and null weights
    std::vector<Seg> segs; std::vector<int> seg_of, xo, kcnt, bcnt, cls, zt;
    std::vector<double> lamr, clsx, clsM, out, wgt, conf, Pm, Tx;
    std::vector<std::vector<int>> members; DDState D; std::vector<int> nodeocc; std::vector<double> lane;
    struct Slot { char type; int a, b; };                   // 0: unchanged exterior (a = segment); 1: exterior change (a = Tx offset, b = old label); 2: identity (b = label)
    std::vector<Slot> slots; std::vector<int> xs, word2, root2;

    void seg_build(const Blk& B, const int* z, Seg& g) {
        const int d = B.d; g.T.assign(d * d, 0.0); g.lam.assign(d, 0.0); zt.assign(z, z + m.nc);
        std::vector<double> e(d); double emax = -INFINITY;
        for (int x = 0; x < d; x++) { setx(B, x, zt.data()); double v = 0; for (int i : B.dterms) v += m.diagval(m.hs[i], zt.data()); e[x] = v; emax = std::max(emax, v);
            for (int x2 = 0; x2 < d; x2++) { int t = B.tint[x * d + x2]; if (x2 != x && t >= 0) g.T[x * d + x2] = std::abs(m.amp(t, zt.data())); } }
        double c = emax + eta;
        if (rankone && d == 2 && g.T[1] > 0.0) {             // (c - e0)(c - e1) = r^2: the slot transfer has rank one
            const double r = g.T[1], h = 0.5 * (e[0] - e[1]), root = std::hypot(h, r);
            const double big = std::fabs(h) + root, small = r * (r / big);
            g.lam[0] = h > 0 ? small : big; g.lam[1] = h > 0 ? big : small;
        } else for (int x = 0; x < d; x++) g.lam[x] = c - e[x];
        for (int x = 0; x < d; x++) g.T[x * d + x] = g.lam[x];
    }
    // null counts: Poisson candidates allocated by confluent divided-difference ratios, then thinned
    void draw_counts(double Lam) {
        const int n = s.q() + 1; kcnt.assign(n, 0);
        if (!(Lam > 0)) return;
        const int N = std::poisson_distribution<int>(s.beta * Lam)(s.rng); n_cand += N;
        if (!N) return;
        bcnt.assign(n, 0);
        // exact energy classes
        std::vector<int> ord(n); for (int i = 0; i < n; i++) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return s.En[a] < s.En[b]; });
        cls.assign(n, 0); clsx.clear(); clsM.clear(); members.clear();
        for (int i = 0; i < n; i++) {
            if (!i || s.En[ord[i]] != s.En[ord[i - 1]]) { clsx.push_back(-s.beta * s.En[ord[i]]); clsM.push_back(0); members.emplace_back(); }
            cls[ord[i]] = clsx.size() - 1; clsM.back() += 1; members.back().push_back(ord[i]);
        }
        const int nd = clsx.size(); out.resize(nd); wgt.resize(nd);
        if (fast_dd && s.dds_build(D, s.En)) {
            // One pass of eight interleaved recurrences gives the Taylor states after adding each of up to eight trial
            // nodes; the chosen one is installed as the new state, so a candidate costs a single chain of length M.
            nodeocc.resize(n); for (int i = 0; i < n; i++) nodeocc[i] = i;
            int lc[8]; double g[8];
            auto pass = [&](int nl) {
                const int q1 = D.ord + 1, M = D.M; DDState::need_inv(M + q1); const double* iv = DDState::inv().data(); const double* W = D.w.data();
                lane.resize((size_t)(M + 1) * 8); double y[8], pw[8], S[8];
                for (int j = 0; j < 8; j++) { y[j] = j < nl ? clsx[lc[j]] - D.sig : 0.0; pw[j] = 1.0; S[j] = 1.0; lane[j] = 1.0; }
                for (int mm = 1; mm <= M; mm++) {
                    const double a = q1 * W[mm], t = iv[mm + q1]; double* Lm = &lane[(size_t)mm * 8];
                    for (int j = 0; j < 8; j++) { pw[j] = (a + y[j] * pw[j]) * t; S[j] += pw[j]; Lm[j] = pw[j]; }
                }
                for (int j = 0; j < nl; j++) g[j] = S[j];
                n_dd++;
            };
            auto install = [&](int j) { double* W = D.w.data(); for (int mm = 0; mm <= D.M; mm++) W[mm] = lane[(size_t)mm * 8 + j]; D.ord++; };
            for (int t = 0; t < N; t++) {
                int r = -1, j = 0;
                if (nd <= direct_max) {                          // every class in one pass: direct draw
                    for (int c = 0; c < nd; c++) lc[c] = c;
                    pass(nd); double tot = 0; for (int c = 0; c < nd; c++) { wgt[c] = clsM[c] * g[c]; tot += wgt[c]; }
                    double u = s.U() * tot; for (; j + 1 < nd; j++) { u -= wgt[j]; if (u < 0) break; }
                    double v = s.U() * clsM[j]; r = members[j].back(); for (int o : members[j]) { v -= 1 + bcnt[o]; if (v < 0) { r = o; break; } }
                    clsM[j] += 1;
                } else {
                    // Rejection form of the same law. A uniformly chosen node of the current multiset has class e with
                    // probability M_e / sum M and occurrence r within it with probability (1 + b_r) / M_e; it is accepted
                    // with probability g_e / g_max. F(D, x) increases with x = -beta e, so g_max belongs to class 0.
                    while (r < 0) {
                        int occ[8]; lc[0] = 0; for (int i = 1; i < 8; i++) { occ[i] = nodeocc[s.Ri(nodeocc.size())]; lc[i] = cls[occ[i]]; }
                        pass(8);
                        for (int i = 1; i < 8; i++) {
                            if (g[i] > g[0] * (1 + 1e-9)) die("block: insertion weight is not monotone in the node");
                            if (s.U() * g[0] < g[i]) { r = occ[i]; j = i; break; }
                            n_rej++;
                        }
                    }
                }
                bcnt[r]++; nodeocc.push_back(r); install(j);
            }
        } else {
            // reference path: every class probability from full divided differences; they must sum to one
            conf.assign(s.En.begin(), s.En.end()); n_slow++;
            for (int t = 0; t < N; t++) {
                const double base = log_dd(conf.data(), conf.size(), s.beta, s.OW) + s.lbeta;
                for (int c = 0; c < nd; c++) { conf.push_back(-clsx[c] / s.beta); out[c] = log_dd(conf.data(), conf.size(), s.beta, s.OW); conf.pop_back(); }
                n_dd += nd;
                double tot = 0; for (int c = 0; c < nd; c++) { wgt[c] = clsM[c] * std::exp(out[c] - base); tot += wgt[c]; }
                max_norm_dev = std::max(max_norm_dev, std::fabs(tot - 1.0));
                if (!(std::fabs(tot - 1.0) < 1e-6)) die("block: allocation probabilities do not sum to one");
                double u = s.U() * tot; int c = 0; for (; c + 1 < nd; c++) { u -= wgt[c]; if (u < 0) break; }
                double v = s.U() * clsM[c]; int r = members[c].back(); for (int j : members[c]) { v -= 1 + bcnt[j]; if (v < 0) { r = j; break; } }
                bcnt[r]++; clsM[c] += 1; conf.push_back(s.En[r]);
            }
        }
        for (int r = 0; r < n; r++) if (bcnt[r]) {
            const double p = lamr[r] / Lam;
            kcnt[r] = p >= 1.0 ? bcnt[r] : std::binomial_distribution<int>(bcnt[r], p)(s.rng); n_kept += kcnt[r];
        }
    }
    void move() { update(s.Ri(blocks.size())); }
    void update(int bi) {
        n_att++; s.att[MV_BLOCK]++;
        if (!s.closed) { n_open++; return; }
        const Blk& B = blocks[bi]; const int d = B.d, qq = s.q(), nc = m.nc;
        if (profile) tp = Clk::now();
        // segments (maximal runs of occurrences with the same slot transfer) and null weights of the old walk
        segs.clear(); seg_of.assign(qq + 1, 0); xo.resize(qq + 1); lamr.resize(qq + 1);
        segs.emplace_back(); seg_build(B, s.st(0), segs.back());
        double Lam = 0;
        for (int r = 0; r <= qq; r++) {
            if (r) { const int t = s.word[r - 1]; if (B.ext[t] && !B.far[t]) { segs.emplace_back(); seg_build(B, s.st(r), segs.back()); } }
            seg_of[r] = segs.size() - 1; xo[r] = xof(B, s.st(r)); lamr[r] = segs.back().lam[xo[r]]; Lam = std::max(Lam, lamr[r]);
        }
        n_seg += segs.size(); lap(0);
        draw_counts(Lam); lap(1);
        // slots of the retained exterior list
        slots.clear(); Tx.clear();
        for (int r = 0; r <= qq; r++) {
            if (r) {
                const int t = s.word[r - 1];
                if (!B.ext[t]) slots.push_back({0, seg_of[r], 0});
                else if (B.far[t]) slots.push_back({2, 0, t});
                else {
                    const int off = Tx.size(); Tx.resize(off + d * d, 0.0); zt.assign(s.st(r - 1), s.st(r - 1) + nc);
                    for (int x = 0; x < d; x++) { setx(B, x, zt.data()); for (int x2 = 0; x2 < d; x2++) { int u = B.alt[t][x * d + x2]; if (u >= 0) Tx[off + x * d + x2] = std::abs(m.amp(u, zt.data())); } }
                    slots.push_back({1, off, t});
                }
            }
            for (int j = 0; j < kcnt[r]; j++) slots.push_back({0, seg_of[r], 0});
        }
        const int L = slots.size(); n_slots += L; if (L > max_L) max_L = L;
        // forward products P_j = T_1 ... T_j (rescaled by common scalars); identity slots copy
        Pm.resize((size_t)(L + 1) * d * d); std::fill(Pm.begin(), Pm.begin() + d * d, 0.0); for (int x = 0; x < d; x++) Pm[x * d + x] = 1.0;
        for (int j = 1; j <= L; j++) {
            const double* P = &Pm[(size_t)(j - 1) * d * d]; double* Q = &Pm[(size_t)j * d * d]; const Slot& sl = slots[j - 1];
            if (sl.type == 2) { std::copy(P, P + d * d, Q); continue; }
            const double* T = sl.type == 0 ? segs[sl.a].T.data() : &Tx[sl.a]; double mx = 0;
            for (int a = 0; a < d; a++) for (int c = 0; c < d; c++) { double v = 0; for (int b = 0; b < d; b++) v += P[a * d + b] * T[b * d + c]; Q[a * d + c] = v; if (v > mx) mx = v; }
            if (!(mx > 0)) die("block: zero forward product (the old history should have positive weight)");
            const double sc = 1.0 / mx; for (int i = 0; i < d * d; i++) Q[i] *= sc;
        }
        lap(2);
        // root, then the bridge backward
        std::vector<double> w(d); double tot = 0; zt.assign(s.st(0), s.st(0) + nc);
        for (int a = 0; a < d; a++) { setx(B, a, zt.data()); w[a] = (m.in_domain(zt.data()) && m.same_sector(zt.data())) ? Pm[(size_t)L * d * d + a * d + a] : 0.0; tot += w[a]; }
        if (!(tot > 0)) die("block: zero normalizer");
        auto pick = [&](double t) { double u = s.U() * t; int a = 0; for (; a + 1 < d; a++) { u -= w[a]; if (u < 0) break; } while (w[a] == 0.0 && a > 0) a--; return a; };
        const int a0 = pick(tot); xs.resize(L + 1); xs[L] = a0;
        for (int j = L; j >= 1; j--) {
            const Slot& sl = slots[j - 1];
            if (sl.type == 2) { xs[j - 1] = xs[j]; continue; }
            const double* P = &Pm[(size_t)(j - 1) * d * d + a0 * d]; const double* T = sl.type == 0 ? segs[sl.a].T.data() : &Tx[sl.a];
            double t2 = 0; for (int b = 0; b < d; b++) { w[b] = P[b] * T[b * d + xs[j]]; t2 += w[b]; }
            if (!(t2 > 0)) die("block: dead end in the backward draw");
            xs[j - 1] = pick(t2);
        }
        if (xs[0] != a0) die("block: bridge did not close");
        // collapse and read off the labels
        word2.clear(); word2.reserve(L);
        for (int j = 1; j <= L; j++) {
            const Slot& sl = slots[j - 1];
            if (sl.type == 2) word2.push_back(sl.b);
            else if (sl.type == 1) word2.push_back(B.alt[sl.b][xs[j - 1] * d + xs[j]]);
            else if (xs[j - 1] != xs[j]) word2.push_back(B.tint[xs[j - 1] * d + xs[j]]);
        }
        root2 = s.root; setx(B, a0, root2.data());
        const bool same = root2 == s.root && word2 == s.word; lap(3);
        if (!same) {
            std::vector<int> oldS; if (verify) oldS = s.S;
            const int q0 = qq; const bool rootch = root2 != s.root;
            s.root = root2; s.word = word2;
            if (!s.trace(s.root, s.word, s.S, s.En, s.A)) die("block: outcome has zero weight");
            s.closed = s.closed_of(s.S, s.q()); s.dft = 0; if (!s.closed) die("block: outcome is not closed");
            s.refresh_kernel(); s.kmode = 0; s.s_mode = 0; s.amp_ready = false; if (s.q() > s.qmax) s.qmax = s.q();
            n_changed++; s.acc[MV_BLOCK]++; n_root += rootch; n_order += s.q() != q0; sum_dq += std::abs(s.q() - q0);
            if (verify) check_exterior(B, oldS, q0);
        }
        lap(4);
    }
    // (debug) the exterior skeleton -- initial exterior state and the ordered exterior changes -- must be unchanged
    void check_exterior(const Blk& B, const std::vector<int>& oldS, int q0) const {
        auto skel = [&](const std::vector<int>& S, int qq) {
            std::vector<std::vector<int>> Y;
            for (int k = 0; k <= qq; k++) { std::vector<int> y; for (int c = 0; c < m.nc; c++) if (!B.inb[c]) y.push_back(S[(size_t)k * m.nc + c]); if (Y.empty() || Y.back() != y) Y.push_back(y); }
            return Y;
        };
        if (skel(oldS, q0) != skel(s.S, s.q())) die("block: exterior skeleton changed");
    }
    void print_stats() const {
        if (!n_att) return;
        const double a = n_att - n_open;
        printf("# block: attempts=%ld open_skipped=%ld changed=%.4f root_changed=%.4f order_changed=%.4f mean|dq|=%.3f\n", n_att, n_open, n_changed / a, n_root / a, n_order / a, sum_dq / a);
        printf("# block: candidates/move=%.3f retained/move=%.3f slots/move=%.1f max_slots=%ld segments/move=%.1f dd_evals/move=%.1f rejections/candidate=%.2f slow_dd=%ld norm_dev=%.2e\n",
               n_cand / a, n_kept / a, n_slots / a, max_L, n_seg / a, n_dd / a, n_cand ? (double)n_rej / n_cand : 0.0, n_slow, max_norm_dev);
        if (profile) printf("# block: microseconds/move  segments %.2f  counts %.2f  transfers %.2f  bridge %.2f  install %.2f\n",
                            1e6 * tstage[0] / a, 1e6 * tstage[1] / a, 1e6 * tstage[2] / a, 1e6 * tstage[3] / a, 1e6 * tstage[4] / a);
    }
};
