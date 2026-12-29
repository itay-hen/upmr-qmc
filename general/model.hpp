// model.hpp -- Hamiltonians of fermions, spins/qudits and bosons in the UPMR form of
// QMCofEverything (v25): H = D_0 + sum_t P_t D_t, with one label t per off-diagonal displacement class.
//
// Components:  F (fermion mode, Jordan-Wigner order = order of the F components)
//              S d (spin S = (d-1)/2, or a d-level qudit; local value v = 0..d-1, S^z = v - S)
//              B nmax (boson mode, n = 0..nmax)
// Elementary operators (an operator string acts right to left, like a product of matrices):
//   F: cd c n          S: Sp Sm Sz, K:a:b (= |a><b|); for d = 2 also the Pauli matrices X Y Z
//   B: bd b nb, K:a:b
// Everything else (labels, inverse labels, amplitudes d_t(z), diagonal energies, relation templates,
// observable decompositions) is derived here.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using cplx = std::complex<double>;
using Disp = std::vector<std::pair<int, int>>;   // sorted (component, displacement) pairs, normalized, nonzero

enum OpCode { O_CD, O_C, O_N, O_SP, O_SM, O_SZ, O_BD, O_B, O_NB, O_X, O_Y, O_Z, O_KET };
struct Elem { int op, c, a = 0, b = 0; };
struct RawStr { cplx coef; std::vector<Elem> ops; std::string tag; };
struct Comp { char kind; int d; int nmax; double S; int nval() const { return kind == 'B' ? nmax + 1 : d; } };

struct LOp { int c; std::vector<int> nv; std::vector<cplx> fac; };   // local action: v -> nv[v] (-1 = zero), factor fac[v]
struct CStr {
    // Optional Pauli character on the departure state, in sparse 64-bit lanes.
    std::vector<std::pair<int,std::uint64_t>> parity;
    cplx bitcoef{};
    cplx packed(const std::vector<std::uint64_t>& z) const {
        int odd=0;
        for(auto lane:parity) odd^=__builtin_parityll(z[lane.first]&lane.second);
        return odd ? -bitcoef : bitcoef;
    }                                                          // compiled operator string
    cplx coef; std::vector<LOp> ops;          // ops in application order
    std::vector<int> jw; int jwc = 0;         // JW sign = (-1)^(jwc + sum_{j in jw} n_j(z))
    bool local_diag = false; int tag = -1; Disp disp; std::string txt;
};
struct Label { Disp disp; std::vector<int> strs; int inv = -1; int tag = -1; };
// An off-diagonal observable class g is estimated through a family of "tails": multisets of Hamiltonian labels whose
// displacements add up to disp. Every ordering of every tail in the family is a valid replacement; the estimator is
// normalized by N_g(y), the number of such orderings supported from the state y on which the observable acts.
struct ObsGroup { Disp disp; std::vector<int> strs; std::vector<std::vector<int>> tails; bool norm = false; int maxl = 0; };
struct Obs {
    std::string name; std::vector<int> diag; std::vector<ObsGroup> groups;
    std::vector<int> g1;      // label -> group index for one-label tails (-1 if none)
    int maxl = 0;             // longest tail
    bool single = true;       // every group is reached through exactly one one-label tail
};
struct Templ { std::vector<std::pair<int, int>> e; int len = 0; };          // relation template: (label, count), sorted

static void die(const std::string& s) { fprintf(stderr, "error: %s\n", s.c_str()); exit(1); }

struct Model {
    std::vector<Comp> comps; int nc = 0; bool canonical = false; std::vector<int> root0;
    std::vector<int> fermions;
    std::vector<std::string> tags; std::vector<int> offtag;
    std::vector<RawStr> rawH; std::vector<std::pair<std::string, RawStr>> rawObs, rawCons;
    std::vector<CStr> hs, os, cs;               // compiled H strings, observable strings, conserved-quantity strings
    std::vector<int> diag;                      // diagonal H strings
    std::vector<Label> labels; std::map<Disp, int> lab_of;
    std::vector<Obs> obs; std::vector<std::string> cons_names; std::vector<std::vector<int>> cons;

    // ------------------------------------------------------------ parsing
    int tag_id(const std::string& s) {
        for (size_t i = 0; i < tags.size(); i++) if (tags[i] == s) return (int)i;
        tags.push_back(s); return (int)tags.size() - 1;
    }
    static Elem parse_op(const std::string& o, int c) {
        static const std::map<std::string, int> nm = {{"cd", O_CD}, {"c", O_C}, {"n", O_N}, {"Sp", O_SP}, {"Sm", O_SM}, {"Sz", O_SZ},
            {"bd", O_BD}, {"b", O_B}, {"nb", O_NB}, {"X", O_X}, {"Y", O_Y}, {"Z", O_Z}};
        Elem e; e.c = c;
        if (o.size() > 2 && o[0] == 'K' && o[1] == ':') {
            e.op = O_KET; if (sscanf(o.c_str(), "K:%d:%d", &e.a, &e.b) != 2) die("bad ket operator " + o);
            return e;
        }
        auto it = nm.find(o); if (it == nm.end()) die("unknown operator " + o);
        e.op = it->second; return e;
    }
    void add_comp(const std::string& k, std::istringstream& is) {
        Comp K{k[0], 2, 0, 0.5};
        if (k == "S" || k == "Q") { is >> K.d; K.kind = 'S'; K.S = (K.d - 1) / 2.0; if (K.d < 2) die("S/Q components need d >= 2"); }
        else if (k == "B") { is >> K.nmax; K.d = 0; if (K.nmax < 1) die("B components need nmax >= 1"); }
        else if (k != "F") die("unknown component kind " + k);
        comps.push_back(K);
    }
    // spec format (compatible with upmr_bench/upmr_gen):
    //   comp F | comp S d | comp B nmax ; canonical 0/1 ; root v0 v1 ...
    //   term TAG re im k  op c ...      (Hamiltonian)
    //   obs NAME re k op c ...  |  obsc NAME re im k op c ...      (observables, may be off-diagonal)
    //   conserve NAME re k op c ...   (diagonal quantity that root moves must preserve)
    void load_spec(const std::string& fn) {
        std::ifstream in(fn); if (!in) die("cannot open " + fn);
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream is(line); std::string kw; if (!(is >> kw) || kw[0] == '#') continue;
            if (kw == "comp") { std::string k; is >> k; add_comp(k, is); }
            else if (kw == "canonical") { int x; is >> x; canonical = x; }
            else if (kw == "root") { int x; root0.clear(); while (is >> x) root0.push_back(x); }
            else if (kw == "term" || kw == "obs" || kw == "obsc" || kw == "conserve") {
                std::string tg; double re, im = 0; int k; is >> tg >> re;
                if (kw == "term" || kw == "obsc") is >> im;
                is >> k; RawStr s; s.coef = cplx(re, im); s.tag = tg;
                for (int i = 0; i < k; i++) { std::string o; int c; is >> o >> c; s.ops.push_back(parse_op(o, c)); }
                if (!is) die("malformed line: " + line);
                if (kw == "term") rawH.push_back(s);
                else if (kw == "conserve") rawCons.push_back({tg, s});
                else rawObs.push_back({tg, s});
            } else die("unknown keyword " + kw);
        }
    }
    // Pauli-string format of the spin-1/2 PMR-QMC code: "coef  i P  j P ..." with 1-based qubit indices and P in X,Y,Z.
    static std::vector<RawStr> read_pauli(const std::string& fn, int& nq) {
        std::ifstream in(fn); if (!in) die("cannot open " + fn);
        std::vector<RawStr> out; std::string line;
        while (std::getline(in, line)) {
            std::istringstream is(line); std::string cs; if (!(is >> cs) || cs[0] == '#') continue;
            RawStr s; s.coef = std::stod(cs); if (s.coef == 0.0) continue;
            std::string si, P; std::string pat;
            while (is >> si >> P) {
                int i = std::stoi(si); if (i <= 0) die("qubit indices are 1-based in " + fn);
                Elem e; e.c = i - 1; e.op = (P == "X" || P == "x" || P == "1") ? O_X : (P == "Y" || P == "y" || P == "2") ? O_Y :
                    (P == "Z" || P == "z" || P == "3") ? O_Z : -1;
                if (e.op < 0) die("bad Pauli letter " + P);
                nq = std::max(nq, i); s.ops.push_back(e); pat += "XYZ"[e.op - O_X];
            }
            std::sort(pat.begin(), pat.end()); s.tag = pat.empty() ? "I" : pat;
            out.push_back(s);
        }
        return out;
    }
    void load_pauli(const std::string& fn) {
        int nq = 0; rawH = read_pauli(fn, nq);
        for (int i = 0; i < nq; i++) comps.push_back(Comp{'S', 2, 0, 0.5});
    }
    void add_pauli_obs(const std::string& name, const std::string& fn) {
        int nq = 0; auto v = read_pauli(fn, nq);
        if (nq > (int)comps.size()) die("observable " + name + " acts on more qubits than H");
        for (auto& s : v) { s.tag = name; rawObs.push_back({name, s}); }
    }

    // ------------------------------------------------------------ compilation
    int norm(int c, int x) const {
        const Comp& K = comps[c];
        if (K.kind == 'F') return ((x % 2) + 2) % 2;
        if (K.kind == 'S') return ((x % K.d) + K.d) % K.d;
        return x;
    }
    Disp dnorm(const std::map<int, int>& m) const {
        Disp r; for (auto& kv : m) { int x = norm(kv.first, kv.second); if (x) r.push_back({kv.first, x}); } return r;
    }
    Disp dadd(const Disp& a, const Disp& b, int sb = 1) const {
        std::map<int, int> m; for (auto& p : a) m[p.first] += p.second; for (auto& p : b) m[p.first] += sb * p.second; return dnorm(m);
    }
    Disp dneg(const Disp& a) const { return dadd(Disp(), a, -1); }
    CStr compile(const RawStr& r) const {
        CStr s; s.coef = r.coef; std::map<int, int> shift; std::vector<int> flips; bool ld = true;
        std::ostringstream txt; txt << r.coef.real(); if (r.coef.imag()) txt << (r.coef.imag() > 0 ? "+" : "") << r.coef.imag() << "i";
        for (auto& e : r.ops) txt << " " << e.op << ":" << e.c;
        s.txt = txt.str();
        for (int k = (int)r.ops.size() - 1; k >= 0; k--) {          // rightmost operator acts first
            const Elem& e = r.ops[k];
            if (e.c < 0 || e.c >= nc) die("component index out of range in: " + s.txt);
            const Comp& K = comps[e.c]; int n = K.nval(); LOp o; o.c = e.c; o.nv.assign(n, -1); o.fac.assign(n, 0.0);
            auto need = [&](bool ok, const char* what) { if (!ok) die(std::string(what) + " in: " + s.txt); };
            switch (e.op) {
                case O_CD: need(K.kind == 'F', "cd needs an F component"); o.nv[0] = 1; o.fac[0] = 1; flips.push_back(e.c); shift[e.c]++; ld = false; break;
                case O_C:  need(K.kind == 'F', "c needs an F component");  o.nv[1] = 0; o.fac[1] = 1; flips.push_back(e.c); shift[e.c]--; ld = false; break;
                case O_N:  need(K.kind == 'F', "n needs an F component");  o.nv[1] = 1; o.fac[1] = 1; break;
                case O_SP: need(K.kind == 'S', "Sp needs an S component");
                    for (int v = 0; v + 1 < n; v++) { double m = v - K.S; o.nv[v] = v + 1; o.fac[v] = std::sqrt(K.S * (K.S + 1) - m * (m + 1)); }
                    shift[e.c]++; ld = false; break;
                case O_SM: need(K.kind == 'S', "Sm needs an S component");
                    for (int v = 1; v < n; v++) { double m = v - K.S; o.nv[v] = v - 1; o.fac[v] = std::sqrt(K.S * (K.S + 1) - m * (m - 1)); }
                    shift[e.c]--; ld = false; break;
                case O_SZ: need(K.kind == 'S', "Sz needs an S component"); for (int v = 0; v < n; v++) { o.nv[v] = v; o.fac[v] = v - K.S; } break;
                case O_BD: need(K.kind == 'B', "bd needs a B component"); for (int v = 0; v + 1 < n; v++) { o.nv[v] = v + 1; o.fac[v] = std::sqrt(v + 1.0); } shift[e.c]++; ld = false; break;
                case O_B:  need(K.kind == 'B', "b needs a B component");  for (int v = 1; v < n; v++) { o.nv[v] = v - 1; o.fac[v] = std::sqrt((double)v); } shift[e.c]--; ld = false; break;
                case O_NB: need(K.kind == 'B', "nb needs a B component"); for (int v = 0; v < n; v++) { o.nv[v] = v; o.fac[v] = (double)v; } break;
                case O_X: need(K.kind == 'S' && K.d == 2, "X needs an S 2 component"); o.nv = {1, 0}; o.fac = {1.0, 1.0}; shift[e.c]++; ld = false; break;
                case O_Y: need(K.kind == 'S' && K.d == 2, "Y needs an S 2 component"); o.nv = {1, 0}; o.fac = {cplx(0, -1), cplx(0, 1)}; shift[e.c]++; ld = false; break;
                case O_Z: need(K.kind == 'S' && K.d == 2, "Z needs an S 2 component"); o.nv = {0, 1}; o.fac = {-1.0, 1.0}; break;
                case O_KET: need(K.kind != 'F', "K:a:b needs an S or B component"); need(e.a >= 0 && e.a < n && e.b >= 0 && e.b < n, "K:a:b out of range");
                    o.nv[e.b] = e.a; o.fac[e.b] = 1.0; shift[e.c] += e.a - e.b; if (e.a != e.b) ld = false; break;
            }
            s.ops.push_back(o);
        }
        // Jordan-Wigner sign: the k-th flip (in application order) at component c picks up (-1)^{# occupied F components < c}
        // in the current state. Summed over flips this is sum_j n_j(z) * #{flips at c > j} + (contributions of earlier flips).
        for (size_t f = 0; f < flips.size(); f++) for (size_t g = 0; g < f; g++) if (flips[g] < flips[f]) s.jwc++;
        for (int j : fermions) { int cnt = 0; for (int c : flips) if (c > j) cnt++; if (cnt & 1) s.jw.push_back(j); }
        s.jwc &= 1;
        { std::map<int, int> seen; for (auto& o : s.ops) seen[o.c] = 1; if (seen.size() > 16) die("operator string touches more than 16 components: " + s.txt); }
        s.local_diag = ld && flips.empty(); s.disp = dnorm(shift);
        return s;
    }
    void finalize() {
        nc = (int)comps.size(); if (!nc) die("no components");
        for (int c = 0; c < nc; c++) if (comps[c].kind == 'F') fermions.push_back(c);
        if (root0.empty()) root0.assign(nc, 0);
        if ((int)root0.size() != nc) die("root has the wrong length");
        for (int c = 0; c < nc; c++) if (root0[c] < 0 || root0[c] >= comps[c].nval()) die("root value out of range");
        for (auto& r : rawH) {
            CStr s = compile(r); s.tag = tag_id(r.tag); int i = (int)hs.size(); hs.push_back(s);
            if (s.disp.empty()) { diag.push_back(i); continue; }
            auto it = lab_of.find(s.disp); int t;
            if (it == lab_of.end()) { t = (int)labels.size(); lab_of[s.disp] = t; labels.push_back(Label{s.disp}); labels[t].tag = s.tag; }
            else t = it->second;
            labels[t].strs.push_back(i);
            if (labels[t].tag != s.tag) labels[t].tag = tag_id("mixed");
        }
        for (auto& L : labels) {
            auto it = lab_of.find(dneg(L.disp));
            if (it == lab_of.end()) die("a label has no inverse: H is not Hermitian");
            L.inv = it->second;
        }
        offtag.assign(tags.size(), 0); for (auto& L : labels) offtag[L.tag] = 1;
        for (auto& p : rawCons) {
            size_t j = 0; for (; j < cons_names.size(); j++) if (cons_names[j] == p.first) break;
            if (j == cons_names.size()) { cons_names.push_back(p.first); cons.emplace_back(); }
            CStr s = compile(p.second); if (!s.disp.empty()) die("conserved quantity " + p.first + " is not diagonal");
            cons[j].push_back((int)cs.size()); cs.push_back(s);
        }
        // automatic observables: the diagonal and off-diagonal parts of H
        for (auto& r : rawH) { RawStr x = r; bool d = compile(r).disp.empty(); rawObs.push_back({d ? "Hdiag" : "Hoff", x}); }
        for (auto& p : rawObs) {
            size_t j = 0; for (; j < obs.size(); j++) if (obs[j].name == p.first) break;
            if (j == obs.size()) { obs.emplace_back(); obs.back().name = p.first; }
            CStr s = compile(p.second); int i = (int)os.size(); os.push_back(s);
            if (s.disp.empty()) { obs[j].diag.push_back(i); continue; }
            auto& G = obs[j].groups; size_t g = 0; for (; g < G.size(); g++) if (G[g].disp == s.disp) break;
            if (g == G.size()) { G.push_back(ObsGroup{s.disp}); }
            G[g].strs.push_back(i);
        }
        std::mt19937_64 trng(12345); std::vector<std::vector<int>> probe(400); for (auto& z : probe) random_state(trng, z);
        for (auto& O : obs) {
            O.g1.assign(labels.size(), -1);
            for (size_t g = 0; g < O.groups.size(); g++) {
                auto& G = O.groups[g];
                // tails of minimal length; longer ones are added while some probe state is not covered
                for (int len = 1; len <= 4; len++) {
                    auto add = find_tails(G.disp, len, 64);
                    if (G.tails.empty() && add.empty()) continue;
                    G.tails.insert(G.tails.end(), add.begin(), add.end());
                    bool covered = true;
                    for (auto& z : probe) if (std::abs(obs_group(G, &z[0])) > 0.0 && n_valid(G, &z[0]) == 0) { covered = false; break; }
                    if (covered) break;
                }
                if (G.tails.empty()) die("observable " + O.name + ": its displacement is not a product of at most 4 Hamiltonian labels");
                for (auto& T : G.tails) { G.maxl = std::max(G.maxl, (int)T.size()); if (T.size() == 1) O.g1[T[0]] = (int)g; }
                G.norm = G.tails.size() > 1 || G.tails[0].size() > 1;
                O.maxl = std::max(O.maxl, G.maxl); if (G.norm) O.single = false;
            }
        }
    }
    int n_valid(const ObsGroup& G, const int* y) const { int n = 0; for (auto& T : G.tails) n += n_valid_tail(T, y); return n; }
    // all multisets of exactly len Hamiltonian labels whose displacements add up to v (at most cap of them)
    std::vector<std::vector<int>> find_tails(const Disp& v, int len, int cap) const {
        int M = labels.size(); std::vector<std::vector<int>> out;
        if (len == 1) { auto it = lab_of.find(v); if (it != lab_of.end()) out.push_back({it->second}); return out; }
        if (len == 2) { for (int t = 0; t < M && (int)out.size() < cap; t++) { auto j = lab_of.find(dadd(v, labels[t].disp, -1)); if (j != lab_of.end() && j->second >= t) out.push_back({t, j->second}); } return out; }
        if (len == 3) { for (int t = 0; t < M; t++) for (int u = t; u < M && (int)out.size() < cap; u++) {
                auto j = lab_of.find(dadd(dadd(v, labels[t].disp, -1), labels[u].disp, -1)); if (j != lab_of.end() && j->second >= u) out.push_back({t, u, j->second}); }
            return out; }
        if ((long)M * M > 4000000) return out;
        std::map<Disp, std::vector<std::pair<int, int>>> ps;
        for (int t = 0; t < M; t++) for (int u = t; u < M; u++) ps[dadd(labels[t].disp, labels[u].disp)].push_back({t, u});
        for (auto& kv : ps) { auto j = ps.find(dadd(v, kv.first, -1)); if (j == ps.end()) continue;
            for (auto& a : kv.second) for (auto& b : j->second) if (a.second <= b.first && (int)out.size() < cap) out.push_back({a.first, a.second, b.first, b.second}); }
        return out;
    }
    // Specialize only exact Pauli characters. Operators with zeros or
    // unequal local magnitudes continue through the general evaluator.
    bool spin=false;
    int fixed_ones=-1;
    using Lanes=std::vector<std::pair<int,std::uint64_t>>;
    std::vector<Lanes> flips;
    bool enable_spin() {
        for(auto& c:comps) if(c.kind!='S' || c.nval()!=2) return false;
        auto pack=[](const std::vector<int>& bits) {
            std::map<int,std::uint64_t> masks;
            for(int i:bits) masks[i/64]^=std::uint64_t(1)<<(i%64);
            return Lanes(masks.begin(),masks.end());
        };
        for(auto& h:hs) {
            auto c=h.jwc ? -h.coef : h.coef;
            std::vector<int> mask=h.jw, toggled(nc);
            for(const auto& o:h.ops) {
                if(o.nv[0]<0 || o.nv[1]!=(o.nv[0]^1)) return false;
                if(o.fac[0]!=o.fac[1] && o.fac[0]!=-o.fac[1]) return false;
                c*=o.fac[toggled[o.c]];
                if(o.fac[0]!=o.fac[1]) mask.push_back(o.c);
                toggled[o.c]^=o.nv[0];
            }
            h.bitcoef=c;
            h.parity=pack(mask);
        }
        flips.clear();
        for(const auto& l:labels) {
            std::vector<int> bits;
            for(auto x:l.disp) bits.push_back(x.first);
            flips.push_back(pack(bits));
        }
        return spin=true;
    }
    // Preserve the scalar walk required by conditional trajectory kernels.
    // Trace energies and amplitudes with XOR and parity on packed states.
    bool spin_trace(const std::vector<int>& r,const std::vector<int>& w,
                    int* states,double* energy,cplx* amp) const {
        std::vector<std::uint64_t> z((nc+63)/64);
        for(int i=0;i<nc;++i) z[i/64]|=std::uint64_t(r[i])<<(i%64);
        std::copy(r.begin(),r.end(),states);
        for(size_t k=0;;++k) {
            double e=0;
            for(int j:diag) e+=hs[j].packed(z).real();
            energy[k]=e;
            if(k==w.size()) return true;
            int t=w[k];
            cplx d=0;
            for(int j:labels[t].strs) d+=hs[j].packed(z);
            if(d==cplx{}) return false;
            amp[k]=d;
            for(auto lane:flips[t]) z[lane.first]^=lane.second;
            std::copy(states,states+nc,states+nc);
            states+=nc;
            for(auto x:labels[t].disp) states[x.first]^=1;
        }
    }

    // ------------------------------------------------------------ evaluation
    cplx act(const CStr& s, const int* z) const {
        int tc[16], tv[16], nt = 0; cplx a = s.coef;
        for (const LOp& o : s.ops) {
            int ti = -1; for (int i = 0; i < nt; i++) if (tc[i] == o.c) { ti = i; break; }
            int v = ti >= 0 ? tv[ti] : z[o.c];
            int w = o.nv[v]; if (w < 0) return 0.0;
            a *= o.fac[v];
            if (ti >= 0) tv[ti] = w; else { tc[nt] = o.c; tv[nt] = w; nt++; }
        }
        if (a == 0.0) return 0.0;
        int p = s.jwc; for (int j : s.jw) p += z[j];
        return (p & 1) ? -a : a;
    }
    double diagval(const CStr& s, const int* z) const {      // fast path for products of local diagonal operators
        if (!s.local_diag) return act(s, z).real();
        double a = s.coef.real();
        for (const LOp& o : s.ops) { int v = z[o.c]; if (o.nv[v] < 0) return 0.0; a *= o.fac[v].real(); }
        return a;
    }
    double E(const int* z) const { double e = 0; for (int i : diag) e += diagval(hs[i], z); return e; }
    cplx amp(int t, const int* z) const { cplx a = 0; for (int i : labels[t].strs) a += act(hs[i], z); return a; }
    void apply(int t, int* z) const { if(spin){ for(auto d:labels[t].disp) z[d.first]^=1; return; } for (auto& d : labels[t].disp) z[d.first] = norm(d.first, z[d.first] + d.second); }
    void apply_disp(const Disp& D, int* z, int sgn = 1) const { for (auto& d : D) z[d.first] = norm(d.first, z[d.first] + sgn * d.second); }
    bool in_domain(const int* z) const {
        for (int c = 0; c < nc; c++) if (comps[c].kind == 'B' && (z[c] < 0 || z[c] > comps[c].nmax)) return false;
        return true;
    }
    cplx obs_diag(const Obs& O, const int* z) const { cplx a = 0; for (int i : O.diag) a += act(os[i], z); return a; }
    cplx obs_group(const ObsGroup& G, const int* z) const { cplx a = 0; for (int i : G.strs) a += act(os[i], z); return a; }
    int nferm(const int* z) const { int n = 0; for (int c : fermions) n += z[c]; return n; }
    double consval(int o, const int* z) const { double e = 0; for (int i : cons[o]) e += diagval(cs[i], z); return e; }
    bool same_sector(const int* z) const {
        if(fixed_ones>=0) {
            int n=0;
            for(int i=0;i<nc;++i) n+=z[i];
            if(n!=fixed_ones) return false;
        }
        if (canonical && nferm(z) != nferm(&root0[0])) return false;
        for (size_t o = 0; o < cons.size(); o++) if (std::fabs(consval(o, z) - consval(o, &root0[0])) > 1e-9) return false;
        return true;
    }
    // number of orderings of a tail multiset that are supported from y (all hop amplitudes nonzero)
    int n_valid_tail(const std::vector<int>& tail, const int* y) const {
        std::vector<int> t = tail; std::sort(t.begin(), t.end()); int n = 0; std::vector<int> z(y, y + nc);
        do {
            std::vector<int> w = z; bool ok = true;
            for (int l : t) { if (std::abs(amp(l, &w[0])) == 0.0) { ok = false; break; } apply(l, &w[0]); if (!in_domain(&w[0])) { ok = false; break; } }
            if (ok) n++;
        } while (std::next_permutation(t.begin(), t.end()));
        return n;
    }

    // ------------------------------------------------------------ checks
    void random_state(std::mt19937_64& rng, std::vector<int>& z) const {
        z.resize(nc); for (int c = 0; c < nc; c++) z[c] = std::uniform_int_distribution<int>(0, comps[c].nval() - 1)(rng);
    }
    // Hermitian pairing d_tbar(pi_t z) = conj d_t(z); real diagonal energies; every off-diagonal observable term
    // is reachable through its tail wherever its amplitude is nonzero.
    long selftest(std::mt19937_64& rng, int ntrial, long* obs_bad) const {
        long bad = 0, ob = 0; std::vector<int> z, z2;
        for (int n = 0; n < ntrial; n++) {
            random_state(rng, z);
            double eim = 0; for (int i : diag) eim += std::fabs(act(hs[i], &z[0]).imag());
            if (eim > 1e-10) bad++;
            for (size_t t = 0; t < labels.size(); t++) {
                cplx a = amp(t, &z[0]); z2 = z; apply(t, &z2[0]);
                if (!in_domain(&z2[0])) { if (std::abs(a) > 0.0) bad++; continue; }
                cplx b = amp(labels[t].inv, &z2[0]);
                if (std::abs(b - std::conj(a)) > 1e-10 * std::max(1.0, std::abs(a))) bad++;
            }
            for (auto& O : obs) for (auto& G : O.groups)
                if (std::abs(obs_group(G, &z[0])) > 0.0 && n_valid(G, &z[0]) == 0) ob++;
        }
        if (obs_bad) *obs_bad = ob;
        return bad;
    }

    // ------------------------------------------------------------ relation templates (subcycle replacement)
    // All multisets of 3..tmax labels (tmax <= 4) with zero total displacement and no pair {t, tbar}.
    // Found by hashing displacement sums, O(M^2) instead of O(M^tmax).
    void make_templates(int tmax, std::vector<Templ>& templ, std::vector<int>& tinv) const {
        int M = labels.size(); std::map<std::vector<int>, int> seen;
        auto has_pair = [&](const std::vector<int>& v) {
            for (size_t i = 0; i < v.size(); i++) for (size_t j = i + 1; j < v.size(); j++) if (labels[v[i]].inv == v[j]) return true;
            for (size_t i = 0; i < v.size(); i++) if (labels[v[i]].inv == v[i]) for (size_t j = i + 1; j < v.size(); j++) if (v[j] == v[i]) return true;
            return false;
        };
        auto add = [&](std::vector<int> v) {
            std::sort(v.begin(), v.end()); if (has_pair(v)) return;
            if (seen.count(v)) return; seen[v] = 1;
            Templ T; for (int t : v) { if (!T.e.empty() && T.e.back().first == t) T.e.back().second++; else T.e.push_back({t, 1}); }
            T.len = v.size(); templ.push_back(T);
        };
        if (tmax >= 3)
            for (int t = 0; t < M; t++) for (int u = t; u < M; u++) {
                auto j = lab_of.find(dneg(dadd(labels[t].disp, labels[u].disp)));
                if (j != lab_of.end() && j->second >= u) add({t, u, j->second});
            }
        if (tmax >= 4) {
            if ((long)M * M > 4000000) fprintf(stderr, "warning: %d labels, skipping 4-label templates\n", M);
            else {
                std::map<Disp, std::vector<std::pair<int, int>>> ps;
                for (int t = 0; t < M; t++) for (int u = t; u < M; u++) ps[dadd(labels[t].disp, labels[u].disp)].push_back({t, u});
                for (auto& kv : ps) {
                    auto j = ps.find(dneg(kv.first)); if (j == ps.end()) continue;
                    for (auto& a : kv.second) for (auto& b : j->second) if (a.second <= b.first) add({a.first, a.second, b.first, b.second});
                }
            }
        }
        std::sort(templ.begin(), templ.end(), [](const Templ& a, const Templ& b) { return a.e < b.e; });
        std::map<std::vector<std::pair<int, int>>, int> idx; for (size_t i = 0; i < templ.size(); i++) idx[templ[i].e] = i;
        for (auto& T : templ) {
            std::vector<int> v; for (auto& p : T.e) for (int k = 0; k < p.second; k++) v.push_back(labels[p.first].inv);
            std::sort(v.begin(), v.end());
            Templ I; for (int t : v) { if (!I.e.empty() && I.e.back().first == t) I.e.back().second++; else I.e.push_back({t, 1}); }
            auto it = idx.find(I.e); if (it == idx.end()) die("template set not closed under inversion");
            tinv.push_back(it->second);
        }
    }
};
