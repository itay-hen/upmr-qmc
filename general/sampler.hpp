// sampler.hpp -- closed-walk UPMR sampler with incremental weights and the v37 word moves.
//
// Configuration C = (z_0, i_1..i_q): root state and word of labels. Weight
//     w_C = prod_k d_{i_k}(z_{k-1}) * e^{-beta[E_{z_0},...,E_{z_q}]}         (mu^{open} for worm configurations)
// The divided difference is kept in an incremental object K (Gupta-Barash-Hen algorithm, divdiff.hpp) holding
// u_k = -beta E_{z_k}; K->divdiffs[n] = n! * d_u[u_0..u_n] and e^{-beta[E]} = (-beta)^q d_u[...]. Because the
// divided difference is symmetric, K holds the node multiset in any order; moves add, remove or replace a few values.
#pragma once
#include "divdiff.hpp"
#include "model.hpp"
#include "opitz.hpp"
#include "ddstate.hpp"
#include <chrono>
#include <set>

enum MoveId { MV_BASIS, MV_BASISLAB, MV_SWAP, MV_PAIR_INS, MV_PAIR_DEL, MV_SEP_INS, MV_SEP_DEL, MV_SUB, MV_REROOT, MV_REROOT_HB,
              MV_REV, MV_EXCH_EQ, MV_EXCH_OPP, MV_WORM_APP, MV_WORM_RET, MV_ROT_ADV, MV_ROT_RET, MV_REFRESH, MV_BLOCK, MV_N };
static const char* MOVE_NAMES[MV_N] = {"basis", "basis_lab", "swap", "pair_ins", "pair_del", "sep_ins", "sep_del", "subcycle",
    "reroot", "reroot_hb", "reversal", "exch_eq", "exch_opp", "worm_app", "worm_ret", "rot_adv", "rot_ret", "refresh", "block"};

struct MoveSet {
    bool basis = true, basislab = true, swap = true, pair = true, sep = true, sub = false, reroot = true, reroot_hb = false,
         rev = false, exch = false, worm = false, rot = false, refresh = false, block = false;
    static MoveSet none() {
        MoveSet r;
        r.basis = r.basislab = r.swap = r.pair = r.sep = r.reroot = false;
        return r;
    }
    static MoveSet words() {
        MoveSet r;
        r.sub = r.reroot_hb = r.rev = r.exch = r.worm = r.rot = r.refresh = true;
        return r;
    }
};

static inline double logG_of(divdiff* D) { int n = D->CurrentLength - 1; return D->divdiffs[n].logabs() - std::lgamma(n + 1.0); }

struct Sampler {
    const Model& m; double beta, lbeta; std::mt19937_64 rng; int nc; MoveSet mv; double mu = 1.0, lmu = 0.0, lkap = 0.0;   // open weight factor mu * kappa^|D|, lkap = log kappa
    // current configuration
    std::vector<int> root, word, S; std::vector<double> En; std::vector<cplx> A;
    double logAmp = 0, logG = 0, logW = 0; cplx phAmp = 1; bool closed = true; int dft = 0;   // dft = |D|, defect of an open word (0 when closed)
    divdiff *K, *K2;
    // candidate
    std::vector<int> word2, S2; std::vector<double> En2; std::vector<cplx> A2;
    double logAmp2 = 0; cplx phAmp2 = 1; bool closed2 = true; int dft2 = 0;
    // amp_ready: logAmp2/phAmp2 were set incrementally by the move (only the changed amplitudes), so finish() need
    // not sum log|d| over the whole word. Recomputed from scratch at every refresh_kernel().
    bool amp_ready = false;
    // How finish() installs the candidate states: 0 = swap with S2 (S2 holds every state); 1 = window: Wst holds the
    // new states a+1..bnew, which replace the old states a+1..bold; 2 = append the state in Wst; 3 = drop the last
    // state; 4 = rotate the closed walk by sk. Modes 1-4 avoid copying all (q+1) nc entries of S for every proposal.
    int s_mode = 0, sa = 0, sbold = 0, sbnew = 0, sk = 0; std::vector<int> Wst;
    void install_states() {
        if (s_mode == 0) { S.swap(S2); return; }
        if (s_mode == 1) {
            const size_t p = (size_t)(sa + 1) * nc, on = (size_t)(sbold - sa) * nc, nn = (size_t)(sbnew - sa) * nc;
            if (nn <= on) { std::copy(Wst.begin(), Wst.begin() + nn, S.begin() + p); if (nn < on) S.erase(S.begin() + p + nn, S.begin() + p + on); }
            else { std::copy(Wst.begin(), Wst.begin() + on, S.begin() + p); S.insert(S.begin() + p + on, Wst.begin() + on, Wst.begin() + nn); }
        } else if (s_mode == 2) S.insert(S.end(), Wst.begin(), Wst.begin() + nc);
        else if (s_mode == 3) S.resize(S.size() - nc);
        else if (s_mode == 4) {
            const int qq = (int)(S.size() / nc) - 1;
            std::rotate(S.begin(), S.begin() + (size_t)sk * nc, S.begin() + (size_t)qq * nc);
            std::copy(S.begin(), S.begin() + nc, S.begin() + (size_t)qq * nc);
        }
    }
    // kernel proposal state. With use_opitz (default) every proposal is evaluated from scratch with the
    // double-precision balanced Opitz kernel, and the incremental object K is rebuilt only when a measurement
    // needs it; otherwise K is updated incrementally (add / remove / replace one value).
    bool use_opitz = true, kstale = false; OpitzScratch OW;
    // use_dds (default): the current node multiset is also held as a Taylor state (ddstate.hpp) that local moves
    // update by adding and removing nodes in O(M) operations, M ~ e beta (E_max - E_min) + 40, independent of q.
    // A running error bound decides when a proposal is rebuilt from its node list; spreads beyond DDState::SMAX
    // fall back to the Opitz kernel.
    bool fast_root = true; bool use_dds = true, dstale = true; DDState DS, DS2; std::vector<double> dx, rrem, radd;
    double dds_tol = 1e-10; long dds_upd = 0, dds_rebuild = 0, dds_fallback = 0, dds_shift = 0, root_same = 0;
    bool dds_build(DDState& D, const std::vector<double>& Ex) {
        int n = Ex.size(); dx.resize(n); double lo = 0, hi = 0;
        for (int i = 0; i < n; i++) { dx[i] = -beta * Ex[i]; if (!i || dx[i] < lo) lo = dx[i]; if (!i || dx[i] > hi) hi = dx[i]; }
        double sp = hi - lo;
        if (sp + 0.15 * sp + 4 > DDState::SMAX) { D.valid = false; return false; }
        D.reset(lo - 0.05 * sp - 1, hi, 0.15 * sp + 4);
        D.add_many(dx.data(), n);
        D.seal(); return true;
    }
    int kmode = 0, kn = 0; double kx = 0, ky = 0; std::vector<double> krem, kadd;
    // templates
    std::vector<Templ> templ; std::vector<int> tinv;
    // statistics
    long att[MV_N] = {0}, acc[MV_N] = {0}; long qmax = 0;

    Sampler(const Model& mm, double b, unsigned long seed) : m(mm), beta(b), lbeta(std::log(b)), rng(seed), nc(mm.nc) {
        K = new divdiff(64, 8); K2 = new divdiff(64, 8);
        root = m.root0; word.clear(); full_rebuild();
        // components each diagonal term and each label depends on (operators and Jordan-Wigner strings)
        auto touches = [&](const CStr& cs, int c) { for (auto& o : cs.ops) if (o.c == c) return true; for (int j : cs.jw) if (j == c) return true; return false; };
        comp_diag.assign(nc, {}); lab_touch.assign(m.labels.size(), std::vector<char>(nc, 0));
        for (int c = 0; c < nc; c++) {
            for (int i : m.diag) if (touches(m.hs[i], c)) comp_diag[c].push_back(i);
            for (size_t t = 0; t < m.labels.size(); t++) for (int i : m.labels[t].strs) if (touches(m.hs[i], c)) lab_touch[t][c] = 1;
        }
    }
    std::vector<std::vector<int>> comp_diag; std::vector<std::vector<char>> lab_touch; std::vector<int> tcomp, tterm;
    // Trace for a root that differs from the current one by a displacement on a few components. Hops are fixed
    // displacements, so every state of the walk moves by the same displacement; only the diagonal terms and hop
    // amplitudes that involve the changed components are re-evaluated.
    bool trace_shifted(const std::vector<int>& r2) {
        const int qq = q(); tcomp.clear();
        for (int c = 0; c < nc; c++) if (r2[c] != root[c]) tcomp.push_back(c);
        tterm.clear(); for (int c : tcomp) for (int i : comp_diag[c]) if (std::find(tterm.begin(), tterm.end(), i) == tterm.end()) tterm.push_back(i);
        S2.resize(S.size()); A2.resize(qq); En2.resize(qq + 1); word2 = word;
        double la = logAmp; cplx ph = phAmp;
        // one pass in walk order, so that a zero amplitude stops the trace as early as in trace()
        for (int k = 0; k <= qq; k++) {
            int* z2 = &S2[(size_t)k * nc]; const int* z = &S[(size_t)k * nc];
            std::copy(z, z + nc, z2);
            for (int c : tcomp) {
                int v = m.norm(c, z[c] + (r2[c] - root[c]));
                if (m.comps[c].kind == 'B' && (v < 0 || v > m.comps[c].nmax)) return false;   // a hop into it has zero amplitude
                z2[c] = v;
            }
            if (k < qq) {
                const auto& lt = lab_touch[word[k]]; bool t = false; for (int c : tcomp) if (lt[c]) { t = true; break; }
                if (t) {
                    cplx d = m.amp(word[k], z2); double ad = std::abs(d); if (ad == 0.0) return false; A2[k] = d;
                    if (d != A[k]) { double ao = std::abs(A[k]); la += std::log(ad) - std::log(ao); ph *= (d / ad) * (std::conj(A[k]) / ao); }
                } else A2[k] = A[k];
            }
            // Cancelling local changes can still alter rounding in the energy.
            // Reuse only if every changed summand is individually identical.
            En2[k] = En[k];
            for (int i : tterm) if (m.diagval(m.hs[i],z2) != m.diagval(m.hs[i],z)) {
                En2[k] = ordered_energy(z2);      // full evaluation when it changes: bit-identical to trace()
                break;
            }
        }
        logAmp2 = la; phAmp2 = ph; amp_ready = true;
        return true;
    }
    ~Sampler() { delete K; delete K2; }
    double U() { return std::uniform_real_distribution<double>(0, 1)(rng); }
    int Ri(int n) { return std::uniform_int_distribution<int>(0, n - 1)(rng); }
    int q() const { return word.size(); }
    const int* st(int k) const { return &S[(size_t)k * nc]; }
    bool same_state(int a, int b) const { return std::equal(&S[(size_t)a * nc], &S[(size_t)a * nc] + nc, &S[(size_t)b * nc]); }

    // ------------------------------------------------------------ full evaluation (from scratch)
    // One cursor per sampler, distinct from the current accepted root.
    // comp_diag already includes dependencies through Jordan-Wigner signs.
    mutable std::vector<int> last_state, diag_index;
    mutable std::vector<double> diag_terms, diag_prefix;
    double ordered_energy(const int* state) const {
#if !defined(PMR_NO_DIAGONAL) && !defined(PMR_LEGACY_WALK) && !defined(__FAST_MATH__)
        const int count = int(m.diag.size());
        if (count >= 16 && count <= 1048576 && m.hs.size() <= 8388608 &&
            int(comp_diag.size()) == nc) {
            int first = count, last = -1;
            if (last_state.empty()) {
                diag_index.resize(m.hs.size());
                diag_terms.resize(count);
                diag_prefix.resize(count+1);
                for (int i = 0; i < count; ++i) {
                    diag_index[m.diag[i]] = i;
                    diag_terms[i] = m.diagval(m.hs[m.diag[i]], state);
                }
                first = 0;
                last = count-1;
            } else {
                for (int c = 0; c < nc; ++c) if (last_state[c] != state[c]) {
                    for (int id : comp_diag[c]) {
                        const int i = diag_index[id];
                        diag_terms[i] = m.diagval(m.hs[id], state);
                        first = std::min(first, i);
                        last = std::max(last, i);
                    }
                }
            }
            last_state.assign(state, state+nc);
            for (int i = first; i < count; ++i) {
                const double next = diag_prefix[i] + diag_terms[i];
                if (i >= last && !std::memcmp(&next, &diag_prefix[i+1], sizeof next)) break;
                diag_prefix[i+1] = next;
            }
            return diag_prefix.back();
        }
#endif
        return m.E(state);
    }

    bool trace(const std::vector<int>& r, const std::vector<int>& w, std::vector<int>& Sx, std::vector<double>& Ex, std::vector<cplx>& Ax) const {
        int qq = w.size(); Sx.resize((size_t)(qq + 1) * nc); Ex.resize(qq + 1); Ax.resize(qq);
        if(m.spin) return m.spin_trace(r,w,Sx.data(),Ex.data(),Ax.data());
        std::copy(r.begin(), r.end(), Sx.begin()); Ex[0] = ordered_energy(&Sx[0]);
        for (int k = 0; k < qq; k++) {
            int* cur = &Sx[(size_t)k * nc]; int* nxt = cur + nc;
            cplx d = m.amp(w[k], cur); if (std::abs(d) == 0.0) return false;
            Ax[k] = d; std::copy(cur, cur + nc, nxt); m.apply(w[k], nxt); Ex[k + 1] = ordered_energy(nxt);
        }
        return true;
    }
    static void amp_sums(const std::vector<cplx>& Ax, double& la, cplx& ph) {
        la = 0; ph = 1; for (auto& d : Ax) { double ad = std::abs(d); la += std::log(ad); ph *= d / ad; }
    }
    // candidate amplitude sums from the current ones: old amplitudes o[0..no) replaced by n[0..nn)
    void amp_delta(const cplx* o, int no, const cplx* n, int nn) {
        double la = logAmp; cplx ph = phAmp;
        for (int i = 0; i < no; i++) { double a = std::abs(o[i]); la -= std::log(a); ph *= std::conj(o[i]) / a; }
        for (int i = 0; i < nn; i++) { double a = std::abs(n[i]); la += std::log(a); ph *= n[i] / a; }
        logAmp2 = la; phAmp2 = ph; amp_ready = true;
    }
    bool closed_of(const std::vector<int>& Sx, int qq) const { return std::equal(&Sx[0], &Sx[0] + nc, &Sx[(size_t)qq * nc]); }
    bool closed_rows(const int* a, const int* b) const { return std::equal(a, a + nc, b); }
    void kbuild(divdiff* D, const std::vector<double>& Ex) const {
        std::vector<double> u(Ex.size()); for (size_t i = 0; i < Ex.size(); i++) u[i] = -beta * Ex[i];
        D->Build(&u[0], u.size());
    }
    // Defect of an open word: |D| = sum_c dist(z_q[c], z_0[c]) (|dz| for bosons and fermions, min(|dz|, d - |dz|) for
    // d-level components). Open words carry mu * kappa^|D|: the number of defects of size |D| grows like
    // (2 nc)^|D| / |D|!, so without kappa < 1 the worm head performs a random walk over all defects and returns to
    // D = 0 only after ~2^nc steps (TFIM ring N = 16). kappa ~ 1/nc bounds the open-sector entropy; closed weights,
    // and hence every estimator, are unchanged.
    int defect_of(const std::vector<int>& Sx, int qq) const { return defect_rows(&Sx[0], &Sx[(size_t)qq * nc]); }
    int defect_rows(const int* a, const int* b) const {
        int t = 0;
        for (int c = 0; c < nc; c++) { int d = std::abs(b[c] - a[c]); if (d && m.comps[c].kind == 'S') d = std::min(d, m.comps[c].d - d); t += d; }
        return t;
    }
    void cl2(int qq) { closed2 = closed_of(S2, qq); dft2 = closed2 ? 0 : defect_of(S2, qq); }
    void cl2_rows(const int* a, const int* b) { closed2 = closed_rows(a, b); dft2 = closed2 ? 0 : defect_rows(a, b); }
    double logW_of(double la, double lg, int qq, bool cl, int df) const { return la + qq * lbeta + lg + (cl ? 0.0 : lmu + lkap * df); }
    void full_rebuild() {
        if (!trace(root, word, S, En, A)) die("initial configuration has zero weight");
        amp_sums(A, logAmp, phAmp); closed = closed_of(S, q()); dft = closed ? 0 : defect_of(S, q());
        kbuild(K, En); kstale = false; dstale = true; logG = use_opitz ? logG_opitz(En) : logG_of(K); logW = logW_of(logAmp, logG, q(), closed, dft);
    }
    double logG_opitz(const std::vector<double>& Ex) { return log_dd(&Ex[0], Ex.size(), beta, OW) - (Ex.size() - 1) * lbeta; }
    void refresh_kernel() {
        amp_sums(A, logAmp, phAmp);
        if (use_dds && dds_build(DS, En)) { dstale = false; logG = DS.log_value(); kstale = true; }
        else if (use_opitz) { logG = logG_opitz(En); kstale = true; dstale = true; }
        else { kbuild(K, En); logG = logG_of(K); }
        logW = logW_of(logAmp, logG, q(), closed, dft);
    }
    void ensure_K() { if (kstale) { kbuild(K, En); kstale = false; } }
    cplx phase() const { return (q() & 1) ? -phAmp : phAmp; }

    // ------------------------------------------------------------ kernel proposals
    // Returns log d_u of the proposed node multiset (old minus rem plus add, energies in E units).
    // shift != 0 (Opitz-based kernels only): every old node is first shifted by +shift in energy, and rem lists the
    // shifted values. By the shift identity e[x + a] = e^a e[x] this costs nothing: the value moves by -beta*shift,
    // and the Taylor state, which depends only on x - sigma, is reused with sigma moved by -beta*shift.
    double kprop(const std::vector<double>& rem, const std::vector<double>& add, const std::vector<double>& fullnew, double shift = 0.0) {
        kmode = 0;
        const double dl = -beta * shift;
        if (rem.empty() && add.empty() && shift == 0.0) return logG;
        if (rem.size() == 1 && add.size() == 1 && rem[0] == add[0] && shift == 0.0) return logG;
        if (use_dds) {
            if (dstale) { dstale = false; if (!dds_build(DS, En)) dds_fallback++; }
            if (DS.valid) {
                bool ok = (int)(rem.size() + add.size()) <= std::max(4, q() / 8);
                for (double e : add) if (!(-beta * e >= DS.sig + dl && -beta * e <= DS.xmax_ok + dl)) ok = false;
                if (ok) {
                    DS2.w = DS.w; DS2.e = DS.e; DS2.ord = DS.ord; DS2.M = DS.M; DS2.sig = DS.sig + dl; DS2.xmax_ok = DS.xmax_ok + dl; DS2.valid = true;
                    if (rem.empty() && add.empty()) { dds_shift++; kmode = 6; return logG + dl; }
                    for (double e : add) DS2.add(-beta * e);
                    for (double e : rem) DS2.remove(-beta * e);
                    if (DS2.accurate(dds_tol)) { dds_upd++; kmode = 6; return DS2.log_value(); }
                }
            }
            // the move changes many nodes, or the update was not accurate enough: value the proposal with the
            // (vectorized) Opitz kernel and rebuild the state only if the proposal is accepted
            dds_rebuild++; kmode = 5; return logG_opitz(fullnew);
        }
        if (use_opitz) { kmode = 5; return (rem.empty() && add.empty()) ? logG + dl : logG_opitz(fullnew); }
        if (shift != 0.0) die("kernel: shifted proposals need an Opitz-based kernel");
        if (rem.empty() && add.size() <= 4) {
            for (double e : add) K->AddElement(-beta * e);
            kmode = 1; kn = add.size(); return logG_of(K);
        }
        if (rem.size() == 1 && add.size() == 1) {
            double ux = -beta * rem[0], uy = -beta * add[0];
            if (ux == uy) return logG;
            // d[R,y] = d[R,x] + (y - x) d[R,x,y]: one extra node instead of a removal
            K->AddElement(uy); int n = K->CurrentLength - 1;
            double r = (uy - ux) * (K->divdiffs[n] / K->divdiffs[n - 1]).get_double() / n;
            K->RemoveElement();
            double rho = 1.0 + r;
            if (rho > 1e-6) { kmode = 2; kx = ux; ky = uy; return logG + std::log(rho); }
        }
        if (rem.size() + add.size() <= 6) {
            for (double e : rem) if (!K->RemoveValue(-beta * e)) die("kernel: value to remove not found");
            for (double e : add) K->AddElement(-beta * e);
            kmode = 3; krem = rem; kadd = add; return logG_of(K);
        }
        kbuild(K2, fullnew); kmode = 4; return logG_of(K2);
    }
    void kcommit() {
        if (kmode == 2) { if (!K->RemoveValue(kx)) die("kernel: commit value not found"); K->AddElement(ky); }
        else if (kmode == 4) std::swap(K, K2);
        else if (kmode == 5) { kstale = true; dstale = true; }
        else if (kmode == 6) { std::swap(DS, DS2); kstale = true; }
        kmode = 0;
    }
    void krollback() {
        if (kmode == 1) for (int i = 0; i < kn; i++) K->RemoveElement();
        else if (kmode == 3) {
            for (double e : kadd) if (!K->RemoveValue(-beta * e)) die("kernel: rollback value not found");
            for (double e : krem) K->AddElement(-beta * e);
        }
        kmode = 0;
    }
    // Metropolis-Hastings step for the candidate (word2, root2, S2, En2, A2 filled); logR = log proposal ratio
    bool finish(const std::vector<int>& root2, double lg2, double logR, int id, bool rootchange) {
        if (rootchange && !m.same_sector(root2.data())) {
            krollback(); amp_ready = false; s_mode = 0; return false;
        }
        if (!amp_ready) amp_sums(A2, logAmp2, phAmp2);
        amp_ready = false;
        int q2 = word2.size(); double lw2 = logW_of(logAmp2, lg2, q2, closed2, dft2);
        double a = lw2 - logW + logR;
        if (a >= 0 || U() < std::exp(a)) {
            int km = kmode; kcommit();
            word.swap(word2); install_states(); En.swap(En2); A.swap(A2); s_mode = 0;
            if (rootchange) root = root2;
            logAmp = logAmp2; phAmp = phAmp2; closed = closed2; dft = dft2;
            logG = (km == 5 || km == 6 || (km == 0 && use_opitz)) ? lg2 : logG_of(K); logW = logW_of(logAmp, logG, q(), closed, dft);
            acc[id]++; if (q() > qmax) qmax = q();
            return true;
        }
        krollback(); s_mode = 0; return false;
    }
    // Candidate with the same root that differs from the current word in a window: old hops a..bold-1 are replaced
    // by new hops a..bnew-1 (word2 already set). States at and after the window are unchanged (closure preserved).
    bool propose_window(int a, int bold, int bnew, double logR, int id) {
        att[id]++;
        int q1 = q(), q2 = word2.size();
        En2.resize(q2 + 1); A2.resize(q2);
        std::copy(En.begin(), En.begin() + a + 1, En2.begin());
        std::copy(A.begin(), A.begin() + a, A2.begin());
        Wst.resize((size_t)(bnew - a) * nc);                 // new states a+1..bnew (the last must equal old state bold)
        const int* cur = &S[(size_t)a * nc];
        for (int k = a; k < bnew; k++) {
            int* nxt = &Wst[(size_t)(k - a) * nc];
            cplx d = m.amp(word2[k], cur); if (std::abs(d) == 0.0) return false;
            A2[k] = d; std::copy(cur, cur + nc, nxt); m.apply(word2[k], nxt);
            if (k + 1 < bnew) En2[k + 1] = ordered_energy(nxt);
            cur = nxt;
        }
        if (!std::equal(cur, cur + nc, &S[(size_t)bold * nc])) die("window move broke closure");
        En2[bnew] = En[bold];
        if (q2 > bnew) std::copy(En.begin() + bold + 1, En.end(), En2.begin() + bnew + 1);
        if (q1 > bold) std::copy(A.begin() + bold, A.end(), A2.begin() + bnew);
        s_mode = 1; sa = a; sbold = bold; sbnew = bnew;
        closed2 = closed; dft2 = dft;
        std::vector<double> rem(En.begin() + a + 1, En.begin() + std::max(a + 1, bold)), add(En2.begin() + a + 1, En2.begin() + std::max(a + 1, bnew));
        if (bold == a && bnew != a) add.push_back(En[a]);
        if (bnew == a && bold != a) rem.push_back(En[a]);
        if (rem.size() == add.size() && !rem.empty()) {     // same multiset (reversal, exchange): no kernel work
            std::vector<double> r1 = rem, a1 = add; std::sort(r1.begin(), r1.end()); std::sort(a1.begin(), a1.end());
            if (r1 == a1) { rem.clear(); add.clear(); }
        }
        amp_delta(A.data() + a, bold - a, A2.data() + a, bnew - a);
        double lg2 = kprop(rem, add, En2);
        return finish(root, lg2, logR, id, false);
    }

    // ------------------------------------------------------------ moves
    void basis_comp() {
        std::vector<int> r2 = root; int c = Ri(nc); r2[c] = m.norm(c, r2[c] + (U() < 0.5 ? 1 : -1));
        att[MV_BASIS]++;
        if (!m.in_domain(&r2[0]) || !m.same_sector(&r2[0])) return;
        propose_root(r2, MV_BASIS);
    }
    void basis_label() {
        if (m.labels.empty()) return;
        std::vector<int> r2 = root; m.apply(Ri(m.labels.size()), &r2[0]);
        att[MV_BASISLAB]++;
        if (!m.in_domain(&r2[0]) || !m.same_sector(&r2[0])) return;
        propose_root(r2, MV_BASISLAB);
    }
    void propose_root(const std::vector<int>& r2, int id) {     // same word, new root: every node changes
        if (fast_root) { if (!trace_shifted(r2)) return; closed2 = closed; dft2 = dft; }
        else { word2 = word; if (!trace(r2, word2, S2, En2, A2)) return; cl2(q()); }
        double lg2;
        if (use_opitz) {
            // A basis move often changes every energy by the same amount (a component that enters the diagonal only
            // through its own on-site term) or leaves most energies unchanged. Take the more common of the two
            // candidate shifts (0 and the change at the root), shift every node by it (free, shift identity), and
            // update the remaining nodes one by one.
            const int qq = q(); const double d0 = En2[0] - En[0];
            // Tiny energy differences can have order-one beta times energy.
            auto same = [](double a, double b) { return a == b; };
            int n0 = 0, nd = 0; for (int k = 0; k <= qq; k++) { double d = En2[k] - En[k]; n0 += same(d, 0.0); nd += same(d, d0); }
            const double sh = nd > n0 ? d0 : 0.0;
            rrem.clear(); radd.clear();
            for (int k = 0; k <= qq; k++) if (!same(En2[k] - En[k], sh)) { rrem.push_back(En[k] + sh); radd.push_back(En2[k]); }
            if (rrem.empty() && sh == 0.0) root_same++;
            lg2 = kprop(rrem, radd, En2, sh);
        } else lg2 = kprop(En, En2, En2);
        finish(r2, lg2, 0.0, id, true);
    }
    void swap_move() {
        int qq = q(); if (qq < 2) return;
        int j = Ri(qq - 1); if (word[j] == word[j + 1]) return;
        word2 = word; std::swap(word2[j], word2[j + 1]);
        propose_window(j, j + 2, j + 2, 0.0, MV_SWAP);
    }
    void pair_move() {
        const double pdel = 0.5; int M = m.labels.size(), qq = q(); if (!M) return;
        if (U() < 1 - pdel) {
            int t = Ri(M), g = Ri(qq + 1); word2 = word; word2.insert(word2.begin() + g, {t, m.labels[t].inv});
            propose_window(g, g, g + 2, std::log(pdel / (1 - pdel) * M), MV_PAIR_INS);
        } else {
            if (qq < 2) { att[MV_PAIR_DEL]++; return; }
            int j = Ri(qq - 1); if (word[j + 1] != m.labels[word[j]].inv) { att[MV_PAIR_DEL]++; return; }
            word2 = word; word2.erase(word2.begin() + j, word2.begin() + j + 2);
            propose_window(j, j + 2, j, std::log((1 - pdel) / pdel / M), MV_PAIR_DEL);
        }
    }
    // Separated pair (v25 Sec. separated_pairs): c and cbar at positions j < k of the new word, uniform over the
    // C(q+2,2) position pairs; deletion picks j < k uniformly among C(q,2) and requires (i_j, i_k) = (t, tbar).
    void sep_pair_move() {
        const double pdel = 0.5; int M = m.labels.size(), qq = q(); if (!M) return;
        if (U() < 1 - pdel) {
            int j = Ri(qq + 2), k = Ri(qq + 1); if (k >= j) k++; else std::swap(j, k);
            int c = Ri(M); word2.clear(); word2.reserve(qq + 2);
            word2.insert(word2.end(), word.begin(), word.begin() + j); word2.push_back(c);
            word2.insert(word2.end(), word.begin() + j, word.begin() + (k - 1)); word2.push_back(m.labels[c].inv);
            word2.insert(word2.end(), word.begin() + (k - 1), word.end());
            propose_window(j, k - 1, k + 1, std::log(pdel / (1 - pdel) * M), MV_SEP_INS);
        } else {
            if (qq < 2) { att[MV_SEP_DEL]++; return; }
            int j = Ri(qq), k = Ri(qq - 1); if (k >= j) k++; else std::swap(j, k);
            if (word[k] != m.labels[word[j]].inv) { att[MV_SEP_DEL]++; return; }
            word2 = word; word2.erase(word2.begin() + k); word2.erase(word2.begin() + j);
            propose_window(j, k + 1, k - 1, std::log((1 - pdel) / pdel / M), MV_SEP_DEL);
        }
    }
    // subcycle replacement (v25 Sec. subcycle_replacement, Appendix template_completion)
    static double log_norderings(const std::vector<int>& cnt) {
        int s = 0; double l = 0; for (int c : cnt) { s += c; l -= std::lgamma(c + 1.0); } return l + std::lgamma(s + 1.0);
    }
    int tcount(const Templ& T, int t) const { for (auto& p : T.e) if (p.first == t) return p.second; return 0; }
    int count_windows(const std::vector<int>& w, int r, const Templ& T, std::vector<int>* pos) const {
        int qq = w.size(), N = 0;
        if (r == 0) { if (pos) for (int g = 0; g <= qq; g++) pos->push_back(g); return qq + 1; }
        std::vector<int> lab(r), cnt(r);
        for (int j = 0; j + r <= qq; j++) {
            int nl = 0; bool ok = true;
            for (int k = 0; k < r && ok; k++) {
                int t = w[j + k], i = 0; for (; i < nl; i++) if (lab[i] == t) break;
                if (i == nl) { lab[nl] = t; cnt[nl] = 0; nl++; }
                if (++cnt[i] > tcount(T, t)) ok = false;
            }
            if (ok) { N++; if (pos) pos->push_back(j); }
        }
        return N;
    }
    bool draw_subcycle(const std::vector<int>& src, std::vector<int>& dst, int& j, int& r, int& ell, double& logR) {
        if (templ.empty()) return false;
        int a = Ri(templ.size()); const Templ& T = templ[a]; const Templ& Ti = templ[tinv[a]];
        ell = T.len; r = Ri(ell + 1);
        std::vector<int> pos; int N = count_windows(src, r, T, &pos);
        if (N == 0) return false;
        j = pos[Ri(N)];
        std::vector<int> wc(T.e.size(), 0), ins, Tbar;
        for (int k = 0; k < r; k++) for (size_t e = 0; e < T.e.size(); e++) if (T.e[e].first == src[j + k]) { wc[e]++; break; }
        for (size_t e = 0; e < T.e.size(); e++) { int n = T.e[e].second - wc[e]; Tbar.push_back(n); for (int k = 0; k < n; k++) ins.push_back(m.labels[T.e[e].first].inv); }
        std::shuffle(ins.begin(), ins.end(), rng);
        dst.assign(src.begin(), src.begin() + j); dst.insert(dst.end(), ins.begin(), ins.end());
        dst.insert(dst.end(), src.begin() + j + r, src.end());
        int N2 = count_windows(dst, ell - r, Ti, nullptr);
        logR = std::log((double)N) + log_norderings(Tbar) - std::log((double)N2) - log_norderings(wc);
        return true;
    }
    void subcycle_move() {
        if (templ.empty()) return;
        int j,r,ell;
        double logR;
        if (!draw_subcycle(word,word2,j,r,ell,logR)) { att[MV_SUB]++; return; }
        propose_window(j, j + r, j + ell - r, logR, MV_SUB);
    }
    // cycle re-rooting (block swap of the spin-1/2 code): root -> z_k, word rotated by k; one kernel node changes
    void rerooted(int k, bool fillS = true) {   // fill candidate for rotation by k (closed word)
        int qq = q(); word2.resize(qq); En2.resize(qq + 1); A2.resize(qq);
        for (int i = 0; i < qq; i++) { word2[i] = word[(i + k) % qq]; A2[i] = A[(i + k) % qq]; }
        for (int i = 0; i <= qq; i++) En2[i] = En[(i + k) % qq];
        if (fillS) { S2.resize(S.size()); for (int i = 0; i <= qq; i++) { int o = (i + k) % qq; std::copy(&S[(size_t)o * nc], &S[(size_t)o * nc] + nc, &S2[(size_t)i * nc]); } }
        closed2 = true; dft2 = 0;
    }
    void reroot_move() {
        int qq = q(); if (qq < 2) return;
        int k = 1 + Ri(qq - 1); att[MV_REROOT]++;
        rerooted(k, false); std::vector<int> r2(st(k), st(k) + nc); s_mode = 4; sk = k;
        logAmp2 = logAmp; phAmp2 = phAmp; amp_ready = true;   // the amplitudes are only permuted
        double lg2 = kprop({En[0]}, {En[k]}, En2);
        finish(r2, lg2, 0.0, MV_REROOT, true);
    }
    // heat-bath re-rooting: new root k in 0..q-1 with probability proportional to d[R, u_k] (R = nodes 0..q-1)
    void reroot_hb_move() {
        int qq = q(); if (qq < 2) return; att[MV_REROOT_HB]++;
        double u0 = -beta * En[0]; std::map<double, double> val;
        if (use_opitz) {        // weight of root k: e^{-beta[E_0..E_{q-1}, E_k]}, relative to the current one
            std::vector<double> Ex(En.begin(), En.end());
            for (int k = 0; k < qq; k++) {
                double uk = -beta * En[k]; if (val.count(uk)) continue;
                if (uk == u0) { val[uk] = 1.0; continue; }
                Ex[qq] = En[k]; val[uk] = std::exp(logG_opitz(Ex) - logG);
            }
        } else {
        ensure_K(); int n = K->CurrentLength - 1;
        for (int k = 0; k < qq; k++) {
            double uk = -beta * En[k]; if (val.count(uk)) continue;
            if (uk == u0) { val[uk] = 1.0; continue; }
            K->AddElement(uk); double r = (uk - u0) * (K->divdiffs[n + 1] / K->divdiffs[n]).get_double() / (n + 1); K->RemoveElement();
            val[uk] = std::max(0.0, 1.0 + r);
        }
        }
        std::vector<double> p(qq); double tot = 0; for (int k = 0; k < qq; k++) { p[k] = m.same_sector(st(k)) ? val[-beta * En[k]] : 0.; tot += p[k]; }
        double x = U() * tot; int k = 0; for (; k < qq - 1; k++) { x -= p[k]; if (x < 0) break; }
        if (k == 0 || p[k] == 0) { acc[MV_REROOT_HB]++; return; }
        rerooted(k); std::vector<int> r2(st(k), st(k) + nc);
        word.swap(word2); S.swap(S2); En.swap(En2); A.swap(A2); root = r2;
        if (use_opitz) { logG = logG_opitz(En); kstale = true; dstale = true; }
        else { if (!K->RemoveValue(u0)) die("reroot_hb: value not found"); K->AddElement(-beta * En[0]); logG = logG_of(K); }
        logW = logW_of(logAmp, logG, q(), closed, dft);
        acc[MV_REROOT_HB]++;
    }
    // inner-loop reversal (targeted proposal): exact for |w|, changes the phase
    void reversal_move() {
        int qq = q(); if (qq < 2) return;
        int a = Ri(qq + 1); std::vector<int> P;
        for (int k = 0; k <= qq; k++) if (k != a && same_state(a, k)) P.push_back(k);
        if (P.empty()) { att[MV_REV]++; return; }
        int b = P[Ri(P.size())]; if (a > b) std::swap(a, b);
        if (b - a < 2) { att[MV_REV]++; return; }
        word2 = word; for (int k = 0; k < b - a; k++) word2[a + k] = m.labels[word[b - 1 - k]].inv;
        propose_window(a, b, b, 0.0, MV_REV);
    }
    // segment exchange (equal- or opposite-oriented): exact for |w|
    void exchange_move() {
        int qq = q(); if (qq < 2) return;
        std::vector<int> slots(qq + 2); for (int i = 0; i < qq + 2; i++) slots[i] = i;
        for (int i = 0; i < 4; i++) std::swap(slots[i], slots[i + Ri(qq + 2 - i)]);
        std::vector<int> bars(slots.begin(), slots.begin() + 4); std::sort(bars.begin(), bars.end());
        int pA = bars[0], pS1 = bars[1] - bars[0], pB = bars[2] - bars[1] - 1, pS2 = bars[3] - bars[2];
        int s1a = pA, s1b = pA + pS1, s2a = s1b + pB, s2b = s2a + pS2;
        bool opp = U() < 0.5; int id = opp ? MV_EXCH_OPP : MV_EXCH_EQ;
        std::vector<int> Aw(word.begin(), word.begin() + s1a), S1(word.begin() + s1a, word.begin() + s1b),
            Bm(word.begin() + s1b, word.begin() + s2a), S2s(word.begin() + s2a, word.begin() + s2b), Cc(word.begin() + s2b, word.end());
        if (!opp) {
            if (!(same_state(s1a, s2a) && same_state(s1b, s2b)) || S1 == S2s) { att[id]++; return; }
        } else {
            if (!(same_state(s1a, s2b) && same_state(s1b, s2a))) { att[id]++; return; }
            auto inv = [&](const std::vector<int>& X) { std::vector<int> R; for (int k = (int)X.size() - 1; k >= 0; k--) R.push_back(m.labels[X[k]].inv); return R; };
            std::vector<int> a1 = inv(S2s), a2 = inv(S1); S2s = a1; S1 = a2;
        }
        word2 = Aw; word2.insert(word2.end(), S2s.begin(), S2s.end()); word2.insert(word2.end(), Bm.begin(), Bm.end());
        word2.insert(word2.end(), S1.begin(), S1.end()); word2.insert(word2.end(), Cc.begin(), Cc.end());
        if (s2b - s1a < 1) { att[id]++; return; }
        propose_window(s1a, s2b, s2b, 0.0, id);
    }
    // worm: append / retract at the head of the word; the open sector carries the factor mu
    bool supported_worm = false;
    // Return log p(t | z). A negative t requests a fresh draw.
    double head_probability(const int* z, int& t) {
        int M = m.labels.size();
        if (!supported_worm) {
            if (t < 0) t = Ri(M);
            return -std::log(double(M));
        }
        std::vector<double> w(M);
        double sum = 0;
        for (int i=0;i<M;++i) {
            double a = std::abs(m.amp(i,z));
            sum += w[i] = a;
        }
        if (!sum) return -INFINITY;
        if (t < 0) t = std::discrete_distribution<int>(w.begin(),w.end())(rng);
        return std::log(w[t]/sum);
    }
    void worm_move() {
        int M = m.labels.size(), qq = q(); if (!M) return;
        if (U() < 0.5) {
            att[MV_WORM_APP]++;
            int t = -1; const int* zq = st(qq);
            double lp = head_probability(zq,t);
            if (t < 0) return;
            cplx d = m.amp(t, zq); if (std::abs(d) == 0.0) return;
            word2 = word; word2.push_back(t);
            Wst.resize(nc); int* nx = Wst.data(); std::copy(zq, zq + nc, nx); m.apply(t, nx);
            En2 = En; En2.push_back(ordered_energy(nx)); A2 = A; A2.push_back(d); cl2_rows(st(0), nx); s_mode = 2;
            amp_delta(nullptr, 0, &d, 1);
            double lg2 = kprop({}, {En2.back()}, En2);
            finish(root, lg2, -lp, MV_WORM_APP, false);
        } else {
            att[MV_WORM_RET]++; if (qq == 0) return;
            word2 = word; word2.pop_back(); En2.assign(En.begin(), En.end() - 1);
            A2.assign(A.begin(), A.end() - 1); cl2_rows(st(0), st(qq - 1)); s_mode = 3;
            amp_delta(&A[qq - 1], 1, nullptr, 0);
            double lg2 = kprop({En.back()}, {}, En2);
            int t = word.back();
            finish(root, lg2, head_probability(st(qq-1),t), MV_WORM_RET, false);
        }
    }
    // open-word rotation (v25 Sec. open_rotation); a null step on closed words
    void rotate_move() {
        int qq = q(); if (qq < 1 || closed) return;
        if (U() < 0.5) {
            att[MV_ROT_ADV]++;
            int t = word[0]; const int* zq = st(qq); cplx d = m.amp(t, zq); if (std::abs(d) == 0.0) return;
            word2.assign(word.begin() + 1, word.end()); word2.push_back(t);
            S2.assign(S.begin() + nc, S.end()); S2.resize((size_t)(qq + 1) * nc); int* nx = &S2[(size_t)qq * nc];
            std::copy(zq, zq + nc, nx); m.apply(t, nx);
            En2.assign(En.begin() + 1, En.end()); En2.push_back(ordered_energy(nx));
            A2.assign(A.begin() + 1, A.end()); A2.push_back(d); cl2(qq);
            std::vector<int> r2(st(1), st(1) + nc);
            amp_delta(&A[0], 1, &d, 1);
            double lg2 = kprop({En[0]}, {En2.back()}, En2);
            finish(r2, lg2, 0.0, MV_ROT_ADV, true);
        } else {
            att[MV_ROT_RET]++;
            int t = word[qq - 1]; std::vector<int> r2 = root; m.apply(m.labels[t].inv, &r2[0]);
            if (!m.in_domain(&r2[0])) return;
            cplx d = m.amp(t, &r2[0]); if (std::abs(d) == 0.0) return;
            word2.clear(); word2.push_back(t); word2.insert(word2.end(), word.begin(), word.end() - 1);
            S2.resize((size_t)(qq + 1) * nc); std::copy(r2.begin(), r2.end(), S2.begin()); std::copy(S.begin(), S.end() - nc, S2.begin() + nc);
            En2.resize(qq + 1); En2[0] = ordered_energy(&r2[0]); std::copy(En.begin(), En.end() - 1, En2.begin() + 1);
            A2.resize(qq); A2[0] = d; std::copy(A.begin(), A.end() - 1, A2.begin() + 1); cl2(qq);
            amp_delta(&A[qq - 1], 1, &d, 1);
            double lg2 = kprop({En[qq]}, {En2[0]}, En2);
            finish(r2, lg2, 0.0, MV_ROT_RET, true);
        }
    }

    // ------------------------------------------------------------ relation-group refresh
    // Labels are partitioned into groups (closed under inversion); --groups relations uses overlapping blocks instead. One move deletes every occurrence of the labels of
    // a group g from the word, draws new counts N'_i ~ Poisson(beta c_i) conditioned on sum_i N'_i v_i = d_g (the
    // group's current net displacement, so closure is preserved for any partition), orders them uniformly at random
    // and interleaves them into the remaining word s. Interleaving: 0 = uniform over positions; 1 = confluent, the
    // law of uniformly placed events under the imaginary-time law of s, which is time-free:
    //   P(gap counts k) = K! |F[nodes of s, node j repeated k_j + 1 times]| / (beta^K |F[nodes of s]|).
    std::vector<std::vector<int>> groups; std::vector<int> group_of; std::vector<double> cref; int refresh_mode = 1;
    long refresh_fail = 0;
    // Relation blocks (--groups relations). Blocks may overlap: one per label (with its inverse), one per fundamental
    // GF(2) circuit of the parity-type labels, one per short relation template. Each move picks a block with a fixed
    // probability, so overlap does not affect detailed balance.
    // Exact draw: in a block whose displacements are all of order two, the old parity vector solves the closure
    // constraint, and every solution is that vector plus a null vector of the block. A solution p has probability
    // proportional to prod_i tanh(lambda_i)^{p_i}; the counts are then Poisson conditioned on their parities.
    // Blocks with other displacements, or with nullity above MAXNULL, use the capped rejection draw. The choice
    // depends on the block only, which both directions share.
    static constexpr int MAXNULL = 12;
    using Bits = std::vector<char>;
    std::vector<std::vector<Bits>> gnull; std::vector<char> gexact, in_group;
    bool order_two(int t) const {
        for (auto& e : m.labels[t].disp) { const Comp& c = m.comps[e.first]; if (!(c.kind == 'F' || (c.kind == 'S' && c.nval() == 2))) return false; }
        return true;
    }
    std::vector<Bits> nullspace(const std::vector<int>& lab) const {     // null vectors over GF(2), one per dependent column
        const int n = lab.size(); std::vector<std::pair<Bits, Bits>> piv(m.nc); std::vector<Bits> out;
        for (int i = 0; i < n; i++) {
            Bits d(m.nc, 0), w(n, 0); w[i] = 1; for (auto& e : m.labels[lab[i]].disp) d[e.first] = 1;
            bool indep = false;
            for (int c = 0; c < m.nc && !indep; c++) if (d[c]) {
                if (piv[c].first.empty()) { piv[c] = {d, w}; indep = true; }
                else { for (int x = 0; x < m.nc; x++) d[x] ^= piv[c].first[x]; for (int x = 0; x < n; x++) w[x] ^= piv[c].second[x]; }
            }
            if (!indep) out.push_back(w);
        }
        return out;
    }
    int poisson_parity(double l, int par) {                              // Poisson(l) conditioned on n = par (mod 2)
        if (l > 20) { std::poisson_distribution<int> P(l); int n; do n = P(rng); while ((n & 1) != par); return n; }
        const double Z = par ? std::sinh(l) : std::cosh(l); double u = U() * Z, t = par ? l : 1.0; int k = par;
        for (;; k += 2) { u -= t; if (u < 0) return k; t *= l * l / ((k + 1.0) * (k + 2.0)); if (t < 1e-18 * Z && k > l) return k; }
    }
    void exact_counts(int g, const std::vector<int>& N, std::vector<int>& N2) {
        const auto& G = groups[g]; const auto& Nv = gnull[g]; const size_t n = G.size(), nsol = size_t(1) << Nv.size();
        std::vector<double> lt(n), w(nsol); for (size_t i = 0; i < n; i++) lt[i] = std::log(std::tanh(beta * cref[G[i]]));
        Bits p(n); for (size_t i = 0; i < n; i++) p[i] = N[i] & 1;
        auto flip = [&](size_t j) { for (size_t i = 0; i < n; i++) p[i] ^= Nv[j][i]; };
        double mx = -INFINITY, tot = 0;                                  // solutions in Gray-code order
        for (size_t c = 0; c < nsol; c++) {
            if (c) flip(__builtin_ctzll(c));
            double l = 0; for (size_t i = 0; i < n; i++) if (p[i]) l += lt[i];
            w[c] = l; mx = std::max(mx, l);
        }
        for (double& x : w) { x = std::exp(x - mx); tot += x; }
        double u = U() * tot; size_t c = 0; for (; c + 1 < nsol; c++) { u -= w[c]; if (u < 0) break; }
        for (size_t i = 0; i < n; i++) p[i] = N[i] & 1;
        const size_t gray = c ^ (c >> 1); for (size_t j = 0; j < Nv.size(); j++) if (gray >> j & 1) flip(j);
        for (size_t i = 0; i < n; i++) N2[i] = poisson_parity(beta * cref[G[i]], p[i]);
    }
    void make_relation_blocks(int tmax) {
        const int M = m.labels.size(); std::set<std::vector<int>> B;
        auto add = [&](std::vector<int> v) {                             // close under inversion, sort, drop repeats
            for (size_t i = 0, n = v.size(); i < n; i++) v.push_back(m.labels[v[i]].inv);
            std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); B.insert(v);
        };
        for (int t = 0; t < M; t++) add({t});
        std::vector<int> two; for (int t = 0; t < M; t++) if (order_two(t)) two.push_back(t);
        for (auto& w : nullspace(two)) { std::vector<int> v; for (size_t i = 0; i < two.size(); i++) if (w[i]) v.push_back(two[i]); add(v); }
        std::vector<Templ> T; std::vector<int> Ti; m.make_templates(tmax, T, Ti);
        for (auto& x : T) { std::vector<int> v; for (auto& e : x.e) v.push_back(e.first); add(v); }
        groups.assign(B.begin(), B.end());
    }
    void init_draw(bool exact) {
        gnull.assign(groups.size(), {}); gexact.assign(groups.size(), 0); in_group.assign(m.labels.size(), 0);
        if (exact) for (size_t g = 0; g < groups.size(); g++) {
            bool two = true; for (int t : groups[g]) two = two && order_two(t);
            if (!two) continue;
            gnull[g] = nullspace(groups[g]); gexact[g] = (int)gnull[g].size() <= MAXNULL;
        }
    }
    void make_groups(const std::string& kind, int tmax) {
        pair_cache.clear();
        int M = m.labels.size(); std::vector<int> par(M); for (int i = 0; i < M; i++) par[i] = i;
        std::function<int(int)> f = [&](int x) { return par[x] == x ? x : par[x] = f(par[x]); };
        auto uni = [&](int a, int b) { par[f(a)] = f(b); };
        for (int t = 0; t < M; t++) uni(t, m.labels[t].inv);
        if (kind == "all") for (int t = 1; t < M; t++) uni(0, t);
        else if (kind == "templates") {
            std::vector<Templ> T; std::vector<int> Ti; m.make_templates(tmax, T, Ti);
            for (auto& x : T) for (auto& e : x.e) uni(x.e[0].first, e.first);
        } else if (kind != "labels" && kind != "relations") die("--groups labels|templates|all|relations");
        std::map<int, int> id; group_of.assign(M, -1);
        for (int t = 0; t < M; t++) { int r = f(t); if (!id.count(r)) { id[r] = groups.size(); groups.emplace_back(); } group_of[t] = id[r]; groups[id[r]].push_back(t); }
        // reference rates c_t: rms of |d_t(z)| over random states where it is nonzero (any positive value is valid)
        std::mt19937_64 r2(99); std::vector<int> z; cref.assign(M, 1.0);
        for (int t = 0; t < M; t++) { double s2 = 0; int n = 0;
            for (int k = 0; k < 400; k++) { m.random_state(r2, z); double a = std::abs(m.amp(t, &z[0])); if (a > 0.0) { s2 += a * a; n++; } }
            if (n) cref[t] = std::sqrt(s2 / n); }
        if (kind == "relations") make_relation_blocks(tmax);
        init_draw(false);
    }
    Disp gdisp(const std::vector<int>& lab, const std::vector<int>& cnt) const {
        std::map<int, int> acc; for (size_t i = 0; i < lab.size(); i++) for (auto& d : m.labels[lab[i]].disp) acc[d.first] += cnt[i] * d.second;
        return m.dnorm(acc);
    }
    // log|F_beta| over the nodes of s with node j repeated k_j + 1 times
    double lconf(const std::vector<double>& Es, const std::vector<int>& k) {
        std::vector<double> x; for (size_t j = 0; j < Es.size(); j++) for (int r = 0; r <= k[j]; r++) x.push_back(Es[j]);
        return log_dd(&x[0], x.size(), beta, OW);
    }
    // A large template component can have essentially zero global acceptance.
    // Refresh just two slots with the same total displacement. Choose the slots
    // independently of their contents. The reverse draw sees the same group,
    // slots and list of ordered pairs, so the proposal ratio is exactly one.
    bool local_refresh = false;
    std::map<std::pair<int,int>, std::vector<std::pair<int,int>>> pair_cache;
    const std::vector<std::pair<int,int>>& slot_choices(int g, int a, int b) {
        // Bound the cache even when there are many labels. Rebuilding a
        // list is deterministic and consumes no random numbers.
        if (pair_cache.size() >= 4096) pair_cache.clear();
        // Only disjoint template groups use this cache. Each label belongs to
        // one group, and the ordered pair uniquely identifies the candidate set.
        auto& choices = pair_cache[{a,b}];
        if (choices.empty()) {
            Disp d = m.dadd(m.labels[a].disp, m.labels[b].disp);
            for (int t : groups[g]) {
                auto u = m.lab_of.find(m.dadd(d, m.labels[t].disp, -1));
                if (u != m.lab_of.end() && group_of[u->second] == g)
                    choices.emplace_back(t, u->second);
            }
        }
        if (choices.empty()) die("missing reverse pair in refresh");
        return choices;
    }
    void refresh_slots(int g) {
        if (q() < 2) return;
        int i = Ri(q()), j = Ri(q() - 1);
        if (j >= i) ++j;
        int a = word[i], b = word[j];
        if (group_of[a] != g || group_of[b] != g) return;
        const auto& choices = slot_choices(g, a, b);
        auto pair = choices[Ri(choices.size())];
        if (pair.first == a && pair.second == b) return;
        word2 = word;
        word2[i] = pair.first;
        word2[j] = pair.second;
        if (!trace(root, word2, S2, En2, A2)) return;
        cl2(q());
        if (!closed2) die("slot refresh broke closure");
        finish(root, kprop(En, En2, En2), 0.0, MV_REFRESH, false);
    }
    void refresh_move() {
        att[MV_REFRESH]++;
        int g = Ri(groups.size()); const std::vector<int>& G = groups[g]; int qq = q();
        // Keep the full proposal for changes outside the reach of two slots.
        // Both mixture weight and rejection budget depend on the group alone.
        bool large = local_refresh && G.size() > 12;
        if (large && Ri(32) != 0) { refresh_slots(g); return; }
        std::fill(in_group.begin(), in_group.end(), 0); for (int t : G) in_group[t] = 1;
        std::vector<int> s, kold, N(G.size(), 0); s.reserve(qq);
        int cur = 0;   // gap counts of the old group events relative to s
        kold.assign(1, 0);
        for (int i = 0; i < qq; i++) {
            if (in_group[word[i]]) { kold.back()++; N[std::find(G.begin(), G.end(), word[i]) - G.begin()]++; }
            else { s.push_back(word[i]); kold.push_back(0); }
        }
        (void)cur;
        int qr = s.size(), K = qq - qr;
        Disp d = gdisp(G, N);
        // conditioned Poisson counts (capped rejection: a failed draw is a null move, and its probability depends only
        // on d, which both directions share, so detailed balance holds)
        std::vector<int> N2(G.size()); bool ok = false;
        if (gexact[g]) { exact_counts(g, N, N2); ok = true; }
        for (int tr = 0; tr < (large ? 8 : 2000) && !ok; tr++) {
            for (size_t i = 0; i < G.size(); i++) N2[i] = std::poisson_distribution<int>(beta * cref[G[i]])(rng);
            ok = gdisp(G, N2) == d;
        }
        if (!ok) { refresh_fail++; return; }
        std::vector<int> ev; for (size_t i = 0; i < G.size(); i++) for (int r = 0; r < N2[i]; r++) ev.push_back(G[i]);
        std::shuffle(ev.begin(), ev.end(), rng);
        int K2 = ev.size(), q2 = qr + K2;
        std::vector<int> knew(qr + 1, 0);
        double logq_f = 0, logq_r = 0;
        for (size_t i = 0; i < G.size(); i++) { double l = std::log(beta * cref[G[i]]); logq_f += N2[i] * l; logq_r += N[i] * l; }
        if (refresh_mode == 0) {
            std::vector<int> slots(q2); for (int i = 0; i < q2; i++) slots[i] = i;
            for (int i = 0; i < K2; i++) std::swap(slots[i], slots[i + Ri(q2 - i)]);
            std::vector<int> P(slots.begin(), slots.begin() + K2); std::sort(P.begin(), P.end());
            for (int t = 0; t < K2; t++) knew[P[t] - t]++;
            logq_f += -std::lgamma(q2 + 1.0); logq_r += -std::lgamma(qq + 1.0);
        } else {
            // energies of the nodes of s (states reached by applying the labels of s to the root)
            std::vector<double> Es(qr + 1); std::vector<int> z = root; Es[0] = ordered_energy(&z[0]);
            for (int j = 0; j < qr; j++) { m.apply(s[j], &z[0]); if (!m.in_domain(&z[0])) { refresh_fail++; return; } Es[j + 1] = ordered_energy(&z[0]); }
            std::vector<double> dv; for (double e : Es) if (std::find(dv.begin(), dv.end(), e) == dv.end()) dv.push_back(e);
            std::vector<double> conf(Es.begin(), Es.end());
            for (int t = 0; t < K2; t++) {
                std::vector<double> w(dv.size()); double mx = -INFINITY;
                for (size_t c = 0; c < dv.size(); c++) { conf.push_back(dv[c]); w[c] = log_dd(&conf[0], conf.size(), beta, OW); conf.pop_back(); mx = std::max(mx, w[c]); }
                double tot = 0;
                for (size_t c = 0; c < dv.size(); c++) { double mult = 0; for (int j = 0; j <= qr; j++) if (Es[j] == dv[c]) mult += knew[j] + 1; w[c] = mult * std::exp(w[c] - mx); tot += w[c]; }
                double x = U() * tot; size_t c = 0; for (; c + 1 < dv.size(); c++) { x -= w[c]; if (x < 0) break; }
                double y = 0; for (int j = 0; j <= qr; j++) if (Es[j] == dv[c]) y += knew[j] + 1;
                y *= U(); int j = 0; for (; j < qr; j++) if (Es[j] == dv[c]) { y -= knew[j] + 1; if (y < 0) break; }
                if (Es[j] != dv[c]) { j = qr; while (Es[j] != dv[c]) j--; }
                knew[j]++; conf.push_back(dv[c]);
            }
            logq_f += lconf(Es, knew) - K2 * lbeta; logq_r += lconf(Es, kold) - K * lbeta;
        }
        word2.clear(); word2.reserve(q2); int e = 0;
        for (int j = 0; j <= qr; j++) { for (int r = 0; r < knew[j]; r++) word2.push_back(ev[e++]); if (j < qr) word2.push_back(s[j]); }
        if (!trace(root, word2, S2, En2, A2)) return;
        cl2(q2); if (!closed2) die("refresh broke closure");
        double lg2 = kprop(En, En2, En2);
        finish(root, lg2, logq_r - logq_f, MV_REFRESH, false);
    }
    std::vector<int> menu; std::function<void()> block_hook;   // block-history update (block.hpp), opt-in
    void make_menu() {
        menu.clear();
        if (mv.basis && !m.canonical && m.cons.empty()) menu.push_back(0);   // single-component moves break most constraints
        if (mv.basislab) menu.push_back(1);
        if (mv.swap) menu.push_back(2);
        if (mv.pair) menu.push_back(3);
        if (mv.sep) menu.push_back(4);
        if (mv.sub && !templ.empty()) menu.push_back(5);
        if (mv.reroot) menu.push_back(6);
        if (mv.reroot_hb) menu.push_back(7);
        if (mv.rev) menu.push_back(8);
        if (mv.exch) menu.push_back(9);
        if (mv.worm) { menu.push_back(10); menu.push_back(10); }
        if (mv.rot) menu.push_back(11);
        if (mv.refresh && !groups.empty()) menu.push_back(12);
        if (mv.block && block_hook) menu.push_back(13);
        if (menu.empty()) die("no moves enabled");
    }
    void report_menu(FILE* out=stdout) const {
        static const char* names[] = {"basis","basislab","swap","pair","sep","sub","reroot",
            "reroot_hb","reversal","exchange","worm","rotate","refresh","block"};
        fprintf(out, "# menu");
        for (int x : menu) fprintf(out, " %s", names[x]);
        fprintf(out, "\n");
    }
    void step() {
        execute(menu[Ri(menu.size())]);
    }
    void execute(int x) {
        amp_ready = false; s_mode = 0;
        if (x == 11) { rotate_move(); return; }
        if (!closed && x != 10) return;
        switch (x) {
            case 0: basis_comp(); break; case 1: basis_label(); break; case 2: swap_move(); break; case 3: pair_move(); break;
            case 4: sep_pair_move(); break; case 5: subcycle_move(); break; case 6: reroot_move(); break; case 7: reroot_hb_move(); break;
            case 8: reversal_move(); break; case 9: exchange_move(); break; case 10: worm_move(); break; case 12: refresh_move(); break; case 13: block_hook(); break;
        }
    }
    // consistency check: recompute everything from scratch and compare with the incremental bookkeeping
    double check() {
        std::vector<int> Sx; std::vector<double> Ex; std::vector<cplx> Ax;
        if (!trace(root, word, Sx, Ex, Ax)) return 1e300;
        double la; cplx ph; amp_sums(Ax, la, ph);
        divdiff D(64, 8); kbuild(&D, Ex); double lg = logG_of(&D);
        double dev = std::fabs(la + lg - logAmp - logG) / std::max(1.0, std::fabs(la + lg));
        if (Sx != S || Ex.size() != En.size()) dev = std::max(dev, 1.0);
        else for (size_t i = 0; i < Ex.size(); i++)      // summation order may change the last bit of an energy
            if (std::fabs(Ex[i] - En[i]) > 1e-12 * (1.0 + std::fabs(Ex[i]))) dev = std::max(dev, 1.0);
        dev = std::max(dev, std::abs(ph - phAmp));
        if (closed != closed_of(Sx, q()) || dft != (closed ? 0 : defect_of(Sx, q()))) dev = std::max(dev, 1.0);
        return dev;
    }
};
