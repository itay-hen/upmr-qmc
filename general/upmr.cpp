// upmr.cpp -- general UPMR quantum Monte Carlo (QMCofEverything v25) for arbitrary Hamiltonians of fermions,
// spins/qudits and bosons. Generalizes the spin-1/2 PMR-QMC code (Barash, Babakhani, Hen 2023; fidelity
// susceptibility extensions) to mixed-moduli displacement labels, and implements every update of v25.
//
// Build:  make            (or: g++ -O3 -march=native -std=c++17 -o upmr upmr.cpp)
// Run:    ./upmr --spec model.spec --beta 2 [options]      or      ./upmr --pauli H.txt --beta 2 [--pobs O=O.txt]
// See README.md for the input format, moves, observables and the test suite.

#include "measure.hpp"
#include "block.hpp"

#include <set>
#include "roots.hpp"
#include "mixing.hpp"
#include "subgroup.hpp"
#include "trajectory.hpp"
#include "cluster.hpp"
#include "flip_cluster.hpp"
#include "timed_run.hpp"
#include <iomanip>

static std::vector<std::string> argv_all;
static bool has(const char* k) { for (auto& a : argv_all) if (a == k) return true; return false; }
static std::string arg(const char* k, const std::string& def) { for (size_t i = 0; i + 1 < argv_all.size(); i++) if (argv_all[i] == k) return argv_all[i + 1]; return def; }
static double argd(const char* k, double def) { std::string s = arg(k, ""); return s.empty() ? def : std::stod(s); }
static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> r; std::string x; std::istringstream is(s); while (std::getline(is, x, c)) if (!x.empty()) r.push_back(x); return r; }
static std::vector<std::string> args_all(const char* k) { std::vector<std::string> r; for (size_t i = 0; i + 1 < argv_all.size(); i++) if (argv_all[i] == k) r.push_back(argv_all[i + 1]); return r; }

static void usage() {
    printf(
"usage: upmr (--spec FILE | --pauli H.txt) --beta B [options]\n"
"  --pobs NAME=FILE      observable in Pauli format (repeatable; with --pauli)\n"
"  --sweeps N --therm N --bins N --seed N --steps N --measure-every N --corr-every N\n"
"  --moves LIST          comma list from: basis,basislab,swap,pair,sep,sub,reroot,reroot_hb,reversal,exchange,worm,rotate,refresh\n"
"                        (default basis,basislab,swap,pair,sep,reroot,sub,worm); 'all' enables every move\n"
"  --groups labels|templates|all|relations --interleave uniform|confluent   relation-group refresh options\n"
"  --draw exact|reject|hybrid  parity (relations default), rejection, or large-group slots (templates default)\n"
"  --tmax 3|4            relation templates for subcycle replacement; --mu X worm multiplier (default: tuned)\n"
"  --worm-kappa K        open words weigh mu * K^|D|, |D| = size of the defect z_q - z_0 (default 1/nc; 1 = no damping)\n"
"  --corr A:B --tau t1,t2,...   imaginary-time correlator C_AB(tau) = <A(tau) B>\n"
"  --chi A:B             int_0^beta C_AB(tau) dtau;    --fidsus A   fidelity susceptibility for H = H0 + lambda A\n"
"  --kernel dds|opitz|gbh weight evaluation: node-addition Taylor state updated per move (default), full\n"
"                        double-precision Opitz kernel per proposal, or incremental Gupta-Barash-Hen\n"
"  block (opt-in)       --moves ...,block redraws one block's whole history given the rest (no Metropolis step):\n"
"                        --blocks sites|bonds|c,c;c,c  --block-ref rankone|max  --block-eta X (slack above the largest\n"
"                        block energy)  --block-dd fast|slow  --block-verify\n"
"  --cluster-hb [--cluster-steps K --cluster-limit M --cluster-budget B --cluster-global] (requires --path-hb)\n"
"  --flip-hb [--flip-every N --flip-steps N]  spin-flip cluster heat bath for two-level spins (flip/README.md);\n"
"                        --moves none runs it alone\n"
"  --timed [--timed-freq K]  sample timed walks with --flip-hb and/or --path-hb only, without reinstalling\n"
"                        the word (large sizes, positive weights); chi at Matsubara indices 0..K\n"
"  --grid L1,L2,.. --grid-freq n1,n2,.. --grid-file FILE  (with --timed --flip-hb) momentum-resolved ZZ and XX\n"
"  --multi A:B:C[:D] --multi-freq K --multi-file FILE  (with --timed) products of two to four Fourier components of\n"
"                        diagonal observables, Z_flip and X_cut at all indices up to K; --multi may be repeated\n"
"  --path-replicas N --path-hot BETA --path-rounds N\n"
"  --path-hb --path-cap D --path-every N --path-steps N --path-slack X\n"
"  --subgroup-hb --subgroup-cap D --subgroup-every N --subgroup-single\n"
"  --supported-worm --bridge LENGTH --bridge-budget N --composite --weighted-refresh --euler-tour\n"
"  --mix-every N --pt-file FILE --pt-steps N --pt-every N --state-series FILE --initial-word FILE\n"
"  --root_hb --block_root_hb --root_average  optional closed-word conditional kernels\n"
"  --root-spectators     average or block-update a word-dependent spectator set\n"
"  --root-budget N --root-width N --root-every N --root-series FILE\n"
"  --check N             every N steps, recompute the weight from scratch and compare (debug)\n"
"  --series FILE         (tests) write q and every estimator at each measurement, and the CPU time of the run\n"
"  --qhist L             histogram of q at closed visits (tests)\n"
"  --cap TAG=N           at most N transitions of the labels of term class TAG in the word (see README)\n"
"  --enumerate L         exact sums over all closed configurations with q <= L (tests; tiny systems only)\n");
}

#include "../bin_error.hpp"

int main(int argc, char** argv) {
    for (int i = 0; i < argc; i++) argv_all.push_back(argv[i]);
    if (argc < 2 || has("-h") || has("--help")) { usage(); return 0; }
    divdiff_init();
    Model m;
    if (!arg("--spec", "").empty()) m.load_spec(arg("--spec", ""));
    else if (!arg("--pauli", "").empty()) {
        m.load_pauli(arg("--pauli", ""));
        for (auto& p : args_all("--pobs")) { auto kv = split(p, '='); if (kv.size() != 2) die("--pobs NAME=FILE"); m.add_pauli_obs(kv[0], kv[1]); }
    } else { usage(); return 1; }
    m.finalize();
    double beta = argd("--beta", 1.0);
    unsigned long seed = (unsigned long)argd("--seed", 1);
    Sampler S(m, beta, seed);
    { std::string kk = arg("--kernel", "dds"); if (kk != "dds" && kk != "opitz" && kk != "gbh") die("--kernel dds|opitz|gbh");
      S.use_dds = kk == "dds"; S.use_opitz = kk != "gbh"; } S.full_rebuild();
    if (has("--initial-word")) {
        std::ifstream input(arg("--initial-word",""));
        if (!input) die("cannot open initial word");
        int t;
        while (input>>std::ws && !input.eof()) {
            if (!(input>>t) || t<0 || t>=(int)m.labels.size()) die("invalid initial label");
            S.word.push_back(t);
        }
        Mixing::rebuild(S);
        if (!S.closed) die("initial word is open");
    }
    // moves
    std::string ml = arg("--moves", "basis,basislab,swap,pair,sep,reroot,sub,worm");
    MoveSet& mv = S.mv; mv = MoveSet{false, false, false, false, false, false, false, false, false, false, false, false, false};
    bool no_local = ml == "none";
    if (no_local && !has("--flip-hb")) die("--moves none requires --flip-hb");
    for (auto& x : split(no_local ? std::string() : ml, ',')) {
        if (x == "all") { mv = MoveSet{true, true, true, true, true, true, true, true, true, true, true, true, true}; continue; }
        if (x == "basis") mv.basis = true; else if (x == "basislab") mv.basislab = true; else if (x == "swap") mv.swap = true;
        else if (x == "pair") mv.pair = true; else if (x == "sep") mv.sep = true; else if (x == "sub") mv.sub = true;
        else if (x == "reroot") mv.reroot = true; else if (x == "reroot_hb") mv.reroot_hb = true; else if (x == "reversal") mv.rev = true;
        else if (x == "exchange") mv.exch = true; else if (x == "worm") mv.worm = true; else if (x == "rotate") mv.rot = true; else if (x == "refresh") mv.refresh = true; else if (x == "block") mv.block = true;
        else die("unknown move " + x);
    }
    bool auto_mu = arg("--mu", "auto") == "auto";
    S.mu = auto_mu ? 1.0 : argd("--mu", 1.0); S.lmu = std::log(S.mu);
    { double kap = arg("--worm-kappa", "auto") == "auto" ? 1.0 / std::max(1, m.nc) : argd("--worm-kappa", 1.0);
      if (!(kap > 0 && kap <= 1)) die("--worm-kappa must lie in (0, 1]"); S.lkap = std::log(kap); S.refresh_kernel(); }
    if (mv.sub || has("--composite")) m.make_templates((int)argd("--tmax", 4), S.templ, S.tinv);
    if (mv.refresh || has("--weighted-refresh")) {
        const std::string kind = arg("--groups", "templates");
        S.make_groups(kind, (int)argd("--tmax", 4));
        std::string dk = arg("--draw", kind == "relations" ? "exact" : kind == "templates" ? "hybrid" : "reject");
        if (dk != "exact" && dk != "reject" && dk != "hybrid") die("--draw exact|reject|hybrid");
        if (dk == "hybrid" && kind != "templates") die("--draw hybrid requires template groups");
        S.local_refresh = dk == "hybrid";
        S.init_draw(dk == "exact");
        std::string im = arg("--interleave", arg("--groups", "templates") == "relations" ? "uniform" : "confluent"); if (im != "uniform" && im != "confluent") die("--interleave uniform|confluent");
        S.refresh_mode = im == "confluent"; size_t mx = 0; for (auto& g : S.groups) mx = std::max(mx, g.size());
        printf("# refresh: %zu groups (largest %zu labels), interleave=%s\n", S.groups.size(), mx, im.c_str());
        if (S.local_refresh && mx > 12) printf("# refresh: hybrid slot and full-group draws for groups above 12 labels\n");
        if (dk == "exact") printf("# refresh: exact parity draw in %ld of %zu groups\n", (long)std::count(S.gexact.begin(), S.gexact.end(), 1), S.groups.size());
    }
    BlockUpdate BU(S);
    if (mv.block) {
        BU.make_blocks(arg("--blocks", "sites")); BU.eta = argd("--block-eta", 0.0);
        std::string br = arg("--block-ref", "rankone"); if (br != "rankone" && br != "max") die("--block-ref rankone|max");
        BU.rankone = br == "rankone"; BU.fast_dd = arg("--block-dd", "fast") != "slow"; BU.verify = has("--block-verify"); BU.profile = has("--block-profile");
        if (!(BU.eta >= 0)) die("--block-eta must be nonnegative");
        S.block_hook = [&BU]() { BU.move(); };
        printf("# block: %zu blocks, reference=%s eta=%g\n", BU.blocks.size(), br.c_str(), BU.eta);
    }
    if (!no_local) S.make_menu();
    S.supported_worm=has("--supported-worm");
    if (S.supported_worm && !mv.worm) die("--supported-worm requires worm in --moves");
    Mixing mix(S);
    mix.width=(int)argd("--bridge",0);
    mix.budget=(int)argd("--bridge-budget",4096);
    mix.weighted=has("--weighted-refresh");
    mix.composite=has("--composite");
    mix.euler=has("--euler-tour");
    int every=(int)argd("--mix-every",1), pt_every=(int)argd("--pt-every",1);
    int pt_steps=(int)argd("--pt-steps",40);
    if (every<1 || pt_every<1 || pt_steps<1 || mix.width<0 || mix.width>64 || mix.budget<1)
        die("invalid mixing parameters");
    Ladder ladder(S);
    if (has("--pt-file")) ladder.load(arg("--pt-file",""),seed);
    std::unique_ptr<SubgroupHB> subgroup;
    int sg_every=(int)argd("--subgroup-every",1);
    if (has("--subgroup-hb")) {
        if (sg_every<1 || !(beta>0) || !std::isfinite(beta)) die("invalid subgroup parameters");
        subgroup.reset(new SubgroupHB(S,(int)argd("--subgroup-cap",16),!has("--subgroup-single")));
    }
    std::unique_ptr<Trajectory> traj;
    int path_every=(int)argd("--path-every",1), path_steps=(int)argd("--path-steps",1);
    if(has("--path-hb")) {
        if(path_every<1 || path_steps<1) die("invalid path schedule");
        traj.reset(new Trajectory(S,(int)argd("--path-cap",16),argd("--path-slack",1)));
    }
    std::unique_ptr<PathLadder> path_ladder;
    int path_rounds=(int)argd("--path-rounds",1);
    if(has("--path-replicas")) {
        if(!traj || path_rounds<1 || has("--pt-file")) die("use --path-hb and only one ladder");
        path_ladder.reset(new PathLadder(*traj,(int)argd("--path-replicas",2),
            argd("--path-hot",beta/4),(int)argd("--path-cap",16),seed));
    }
    std::unique_ptr<SpaceTime> cluster;
    int cluster_steps=(int)argd("--cluster-steps",1);
    if(has("--cluster-hb")) {
        if(!traj || path_ladder || cluster_steps<1) die("cluster requires --path-hb without a path ladder");
        cluster.reset(new SpaceTime(*traj,has("--cluster-global"),(int)argd("--cluster-limit",128),
                                   (int)argd("--cluster-budget",50000)));
    }
    std::unique_ptr<TimedWalk> flip_walk;
    std::unique_ptr<FlipCluster> flip;
    int flip_every=(int)argd("--flip-every",1), flip_steps=(int)argd("--flip-steps",1);
    if(has("--flip-hb")) {
        if(flip_every<1 || flip_steps<1 || path_ladder || has("--pt-file")) die("invalid flip schedule, or flip with a ladder");
        flip_walk.reset(new TimedWalk(S));
        flip.reset(new FlipCluster(*flip_walk));
    }
    auto extras=[&](long sw) {
        if(flip && sw%flip_every==0) flip->run(flip_steps);
        if(traj && sw%path_every==0) {
            if(path_ladder) path_ladder->step(path_steps,path_rounds);
            else if(cluster) cluster->run(path_steps,cluster_steps);
            else traj->run(path_steps);
        }
        if (subgroup && sw%sg_every==0) subgroup->run();
        if (sw%every==0) mix.step();
        if (!ladder.owned.empty() && sw%pt_every==0) ladder.step(pt_steps);
    };
    std::ofstream states;
    if (has("--state-series")) {
        states.open(arg("--state-series",""));
        if (!states) die("cannot open state series");
    }
    long obs_bad = 0; long bad = m.selftest(S.rng, 500, &obs_bad);
    printf("# upmr: comps=%d labels=%zu diag_strings=%zu templates=%zu observables=%zu hermitian_failures=%ld unreachable_obs_terms=%ld\n",
           m.nc, m.labels.size(), m.diag.size(), S.templ.size(), m.obs.size(), bad, obs_bad);
    if (bad) die("Hermitian pairing check failed");
    if (obs_bad) fprintf(stderr, "warning: some off-diagonal observable terms are nonzero where their Hamiltonian tail is not supported; their estimators are biased\n");
    printf("# beta=%g seed=%lu moves=%s mu=%g worm_kappa=%.4g\n", beta, seed, ml.c_str(), S.mu, std::exp(S.lkap));
    if (has("--timed")) {
        if (path_ladder || cluster || subgroup || !ladder.owned.empty()) die("--timed runs only --flip-hb and --path-hb");
        std::vector<std::pair<std::string, std::string>> chi;
        for (auto& c : args_all("--chi")) { auto ab = split(c, ':'); if (ab.size() != 2) die("--chi A:B"); chi.push_back({ab[0], ab[1]}); }
        TimedRun run(S, flip.get(), traj.get(), chi, (int)argd("--timed-freq", 0));
        if (has("--grid")) {
            for (auto& x : split(arg("--grid", ""), ',')) run.grid.push_back(std::stoi(x));
            for (auto& x : split(arg("--grid-freq", "0"), ',')) run.grid_freqs.push_back(std::stoi(x));
            run.grid_file = arg("--grid-file", "");
            if (run.grid_file.empty()) die("--grid needs --grid-file");
        }
        if (has("--multi")) {
            for (auto& c : args_all("--multi")) run.multi.push_back(split(c, ':'));
            run.multi_freq = (int)argd("--multi-freq", 0);
            run.multi_file = arg("--multi-file", "");
            if (run.multi_file.empty()) die("--multi needs --multi-file");
        }
        return run.run((long)argd("--therm", 1e4), (long)argd("--sweeps", 1e5), (int)argd("--bins", 50), flip_steps, path_steps);
    }
    // --cap TAG=N: words may hold at most N transitions of the labels of Hamiltonian term class TAG
    if (has("--cap")) {
        auto tn = split(arg("--cap", ""), '='); if (tn.size() != 2) die("--cap TAG=N");
        S.capl.assign(m.labels.size(), 0); S.capn = std::stoi(tn[1]); int nl = 0;
        for (size_t t = 0; t < m.labels.size(); t++) if (m.tags[m.labels[t].tag] == tn[0]) { S.capl[t] = 1; nl++; }
        if (!nl) die("--cap: no label of that term class");
        printf("# cap: at most %d transitions among the %d labels of class %s\n", S.capn, nl, tn[0].c_str());
    }
    // measurements
    Measure Mz(m, S);
    for (auto& c : args_all("--corr")) { auto ab = split(c, ':'); if (ab.size() != 2) die("--corr A:B"); Mz.corr.push_back({Mz.find_obs(ab[0]), Mz.find_obs(ab[1])}); }
    for (auto& t : split(arg("--tau", ""), ',')) Mz.taus.push_back(std::stod(t));
    if (!Mz.corr.empty() && Mz.taus.empty()) die("--corr needs --tau");
    for (auto& c : args_all("--chi")) { auto ab = split(c, ':'); if (ab.size() != 2) die("--chi A:B"); Mz.sus.push_back({Mz.find_obs(ab[0]), Mz.find_obs(ab[1])}); }
    for (auto& a : args_all("--fidsus")) Mz.fid.push_back(Mz.find_obs(a));
    Mz.setup(); Mz.allow_reuse = !has("--no-state-reuse");   // (debug) measurements rebuild their own kernel states
    int NV = Mz.size();
    bool global=has("--root_hb"), block=has("--block_root_hb"), average=has("--root_average");
    int period=(int)argd("--root-every",1);
    if(period<1) die("invalid root period");
    std::unique_ptr<Roots> roots_engine;
    if(global || block || average)
        roots_engine.reset(new Roots(S,Mz,(int)argd("--root-budget",50000),(int)argd("--root-width",4)));
    bool spectator=has("--root-spectators");
    if(roots_engine) {
        roots_engine->spectators=spectator;
        roots_engine->estimator_rng.seed(seed^0x524f4f54554cULL);
        if(average && Mz.i_corr0!=NV) roots_engine->prepare();
    }
    auto update_roots=[&](long sweep) {
        if(!S.closed || sweep%period) return;
        if(global) roots_engine->run(false);
        if(block) roots_engine->run(true);
    };
    std::ofstream series;
    if(has("--root-series")) {
        series.open(arg("--root-series",""));
        if(!series) die("cannot open series");
        series << "sweep";
        for(auto& name:Mz.names) series << " " << name;
        series << "\n" << std::setprecision(15);
    }

    // ---------------------------------------------------------------- exact enumeration (tests)
    if (has("--enumerate")) {
        int L = (int)argd("--enumerate", 8);
        std::vector<double> tot(NV, 0.0), wq(L + 1, 0.0); double Zabs = 0; long ncfg = 0;
        std::vector<std::vector<int>> roots; std::vector<int> z(m.nc, 0);
        std::function<void(int)> gen = [&](int c) {
            if (c == m.nc) { if (m.same_sector(&z[0])) roots.push_back(z); return; }
            for (int v = 0; v < m.comps[c].nval(); v++) { z[c] = v; gen(c + 1); }
        };
        gen(0);
        std::vector<int> w; std::vector<double> vv;
        for (auto& r : roots) {
            std::vector<int> cur = r;
            std::function<void(std::vector<int>&)> dfs = [&](std::vector<int>& zc) {
                if (!w.empty() && zc == r) {
                    S.root = r; S.word = w; S.full_rebuild(); Mz.measure(vv);
                    double aw = std::exp(S.logW); for (int i = 0; i < NV; i++) tot[i] += aw * vv[i];
                    Zabs += aw; wq[w.size()] += aw; ncfg++;
                }
                if ((int)w.size() == L) return;
                for (size_t t = 0; t < m.labels.size(); t++) {
                    if (std::abs(m.amp(t, &zc[0])) == 0.0) continue;
                    std::vector<int> nx = zc; m.apply(t, &nx[0]); w.push_back(t); dfs(nx); w.pop_back();
                }
            };
            S.root = r; S.word.clear(); S.full_rebuild(); Mz.measure(vv);
            { double aw = std::exp(S.logW); for (int i = 0; i < NV; i++) tot[i] += aw * vv[i]; Zabs += aw; wq[0] += aw; ncfg++; }
            dfs(cur);
        }
        printf("# enumeration: roots=%zu configurations=%ld L=%d\n", roots.size(), ncfg, L);
        double Z = tot[Mz.i_sign];
        for (int i = 0; i < NV; i++) if (i != Mz.i_sign) {
            if (i >= Mz.i_tag0 && i < Mz.i_obs0 && !m.offtag[i - Mz.i_tag0]) continue;
            printf("EXACT %s %.15g\n", Mz.names[i].c_str(), tot[i] / Z);
        }
        printf("EXACT Z %.15g\n", Z);
        for (int k = 0; k <= L; k++) printf("EXACT_QW %d %.15g\n", k, wq[k] / Zabs);
        return 0;
    }

    // ---------------------------------------------------------------- Monte Carlo
    long therm = (long)argd("--therm", 1e4), prod = (long)argd("--sweeps", 1e5);
    int nbins = (int)argd("--bins", 50), mevery = (int)argd("--measure-every", 1), cevery = (int)argd("--corr-every", 1);
    if (nbins < 2 || prod < nbins || mevery < 1 || cevery < 1)
        die("need at least two bins, one sweep per bin, and positive measurement intervals");
    long check_every = (long)argd("--check", 0); int qh = (int)argd("--qhist", 0);
    double check_max = 0; long nchecks = 0, nsteps_tot = 0;
    auto do_step = [&]() {
        if (no_local) return;
        S.step(); nsteps_tot++;
        if (!S.cap_ok()) die("--cap: an update that does not honor the cap changed the word; use the Metropolis moves only");
        if (check_every && nsteps_tot % check_every == 0) { check_max = std::max(check_max, S.check()); nchecks++; }
    };
    double qsum = 0; long qn = 0;
    // with the worm, log(mu) is tuned during the first 80% of thermalization so that about half of the steps are spent
    // in the closed sector. Closed and open sojourns can each last many sweeps, so a window is evaluated only once it
    // holds at least 4 sector changes (or is mostly closed: then mu is too small). The update
    // log mu += log(f / (1 - f)) is exact if f = 1 / (1 + mu R). A long open sojourn never lowers mu: the open-sector
    // dynamics do not depend on mu, so a smaller mu cannot end it and would only suppress later openings.
    long win = std::max(20L, therm / 400), nclosed_w = 0, nst_w = 0, ntr_w = 0, nupd = 0;
    for (long sw = 0; sw < therm; sw++) {
        for (long k = (long)S.q() + m.nc + 1; k > 0; k--) {
            bool c0 = S.closed; do_step();
            if (auto_mu && mv.worm) { nclosed_w += S.closed; nst_w++; ntr_w += S.closed != c0; }
        }
        if(global || block) update_roots(sw+1);
        extras(sw+1);
        S.refresh_kernel();
        if (auto_mu && mv.worm && (sw + 1) % win == 0 && sw < therm * 4 / 5 && nst_w > 0) {
            double f = (double)nclosed_w / nst_w;
            if (ntr_w >= 4 || f > 0.5) {
                double fc = std::max(0.02, std::min(0.98, f)), d = std::log(fc / (1 - fc)) / std::sqrt(1.0 + 0.02 * nupd);
                nclosed_w = nst_w = ntr_w = 0; nupd++;
                S.lmu = std::max(std::log(1e-15), std::min(std::log(1e6), S.lmu + d)); S.mu = std::exp(S.lmu); S.refresh_kernel();
            }
        }
        if (sw >= therm / 2) { qsum += S.q(); qn++; }
    }
    if (auto_mu && mv.worm) printf("# worm multiplier tuned to mu=%.4g\n", S.mu);
    long nsteps = (long)std::lround(qsum / std::max(1L, qn)) + m.nc + 1;
    if (argd("--steps", 0) > 0) nsteps = (long)argd("--steps", 0);
    long per = std::max(1L, prod / nbins);
    // slot NV holds the sign summed over the sweeps on which correlators were measured (--corr-every)
    int IC = NV; int NX = NV + 1;
    std::vector<std::vector<double>> bins; std::vector<long> bcnt; std::vector<double> v;
    std::vector<double> qhist(qh > 0 ? qh : 0, 0.0); long nclosed_tot = 0, nsweep = 0;
    std::vector<double> Eser;
    const std::string series_fn = arg("--series", ""); std::vector<double> ser;   // (tests) q and every estimator at each measurement
    auto t0 = std::chrono::steady_clock::now(); std::clock_t c0 = std::clock();
    for (int b = 0; b < nbins; b++) {
        std::vector<double> sum(NX, 0.0); long cnt = 0;
        for (long sw = 0; sw < per; sw++) {
            for (long k = nsteps; k > 0; k--) do_step();
            if(global || block) update_roots(nsweep+1);
            extras(nsweep+1);
            S.refresh_kernel(); nsweep++;
            // Use the same one-based sweep index for both schedules, across bins.
            if (!S.closed || nsweep % mevery) continue;
            if (states.is_open()) {
                states << nsweep << " " << S.q();
                for (int x:S.root) states << " " << x;
                states << "\n";
            }
            bool full = (nsweep % cevery) == 0;
            std::vector<std::pair<int, int>> sc, ss; std::vector<int> sf;
            if (!full) { sc.swap(Mz.corr); ss.swap(Mz.sus); sf.swap(Mz.fid); }
            if(!average || !roots_engine->run(spectator,&v)) Mz.measure(v);
            if(series.is_open()) {
                series << nsweep;
                for(int j=0;j<NV;j++) series << " " << (full || j<Mz.i_corr0?v[j]:NAN);
                series << "\n";
            }
            if (!full) { sc.swap(Mz.corr); ss.swap(Mz.sus); sf.swap(Mz.fid); }
            for (int i = 0; i < NV; i++) if (full || i < Mz.i_corr0) sum[i] += v[i];
            if (full) sum[IC] += v[Mz.i_sign];
            cnt++; nclosed_tot++;
            if (qh > 0 && S.q() < qh) qhist[S.q()] += 1;
            if(v[Mz.i_sign]!=0) Eser.push_back(v[Mz.i_E] / v[Mz.i_sign]);
            if (!series_fn.empty()) { ser.push_back(S.q()); ser.insert(ser.end(), v.begin(), v.begin() + NV); }
        }
        bins.push_back(sum); bcnt.push_back(cnt);
    }
    if (traj) traj->report();
    if (cluster) cluster->report();
    if (flip) flip->report();
    if (path_ladder) path_ladder->report();
    if (subgroup) subgroup->report();
    mix.report(); ladder.report();
    if(roots_engine) roots_engine->report();
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double cpus = double(std::clock() - c0) / CLOCKS_PER_SEC;
    if (!series_fn.empty()) {
        FILE* f = fopen(series_fn.c_str(), "w"); if (!f) die("cannot write --series file");
        fprintf(f, "# cpu_s %.6f\n# q", cpus); for (int i = 0; i < NV; i++) fprintf(f, " %s", Mz.names[i].c_str()); fprintf(f, "\n");
        for (size_t i = 0; i < ser.size(); i += NV + 1) { for (int j = 0; j <= NV; j++) fprintf(f, j ? " %.10g" : "%.0f", ser[i + j]); fprintf(f, "\n"); }
        fclose(f);
    }
    // ---- jackknife over bins (ratio estimators <s X>/<s>)
    int Bn = bins.size(); long ntot = 0; for (long c : bcnt) ntot += c;
    if (Bn < 2 || ntot == 0) die("need at least two bins with closed visits");
    std::vector<double> tot(NX, 0.0); for (auto& bb : bins) for (int i = 0; i < NX; i++) tot[i] += bb[i];
    auto check_denominator = [&](int idx) {
        if (tot[idx] == 0) die("no net sign for measurements, check intervals and closed visits");
        for (const auto& bin : bins)
            if (tot[idx] == bin[idx]) die("zero leave-one-bin-out sign, increase sampling");
    };
    check_denominator(Mz.i_sign);
    if (!Mz.corr.empty() || !Mz.sus.empty() || !Mz.fid.empty()) check_denominator(IC);
    auto stat = [&](std::function<double(const std::vector<double>&)> f) {
        std::vector<double> full(NX); for (int i = 0; i < NX; i++) full[i] = tot[i] / ntot;
        double est = f(full), mj = 0, m2 = 0; std::vector<double> jk(Bn);
        for (int b = 0; b < Bn; b++) { std::vector<double> x(NX); long nn = ntot - bcnt[b];
            for (int i = 0; i < NX; i++) x[i] = (tot[i] - bins[b][i]) / nn; jk[b] = f(x); mj += jk[b]; }
        mj /= Bn; for (double x : jk) m2 += (x - mj) * (x - mj);
        return std::make_pair(est, std::sqrt(m2 * (Bn - 1) / Bn) * bin_error_factor(jk.data(), Bn));
    };
    auto pr = [&](const std::string& nm, std::function<double(const std::vector<double>&)> f) {
        auto r = stat(f); printf("RESULT %-28s %.10g %.3g\n", nm.c_str(), r.first, r.second);
    };
    int is = Mz.i_sign;
    pr("sign", [&](const std::vector<double>& x) { return x[is]; });
    pr("sign_im", [&](const std::vector<double>& x) { return x[Mz.i_sign_im]; });
    for (int i = 0; i < NV; i++) if (i != is && i != Mz.i_sign_im) {
        if (i >= Mz.i_tag0 && i < Mz.i_obs0 && !m.offtag[i - Mz.i_tag0]) continue;
        int den = i >= Mz.i_corr0 ? IC : is;
        pr(Mz.names[i], [&, i, den](const std::vector<double>& x) { return x[i] / x[den]; });
    }
    pr("Cv", [&](const std::vector<double>& x) { double e = x[Mz.i_E] / x[is]; return beta * beta * (x[Mz.i_E2] / x[is] - e * e); });
    for (size_t fi = 0; fi < Mz.fid.size(); fi++) {
        int io = Mz.i_obs0 + 2 * (std::find(Mz.obs_ids.begin(), Mz.obs_ids.end(), Mz.fid[fi]) - Mz.obs_ids.begin());
        int ij = Mz.i_fid0 + fi;
        pr("fidsus[" + m.obs[Mz.fid[fi]].name + "]", [&, io, ij](const std::vector<double>& x) { double a = x[io] / x[is]; return x[ij] / x[IC] - beta * beta / 8 * a * a; });
    }
    // ---- diagnostics
    double tau = 0;
    { int Nn = Eser.size(); double mu_ = 0; for (double x : Eser) mu_ += x; mu_ /= std::max(1, Nn);
      double var = 0; for (double x : Eser) var += (x - mu_) * (x - mu_); var /= std::max(1, Nn);
      int bs = std::max(1, Nn / 50), nb = Nn / bs; double vb = 0;
      for (int b = 0; b < nb; b++) { double s = 0; for (int i = 0; i < bs; i++) s += Eser[b * bs + i]; s /= bs; vb += (s - mu_) * (s - mu_); }
      vb /= std::max(1, nb); tau = var > 0 ? 0.5 * vb * bs / var : 0; }
    if (S.use_dds) { long t = S.dds_upd + S.dds_rebuild;
        printf("# dds kernel: %ld proposals, incremental %.4f, Opitz (many nodes changed or inaccurate) %.4f, state builds beyond range %ld, M %d; root moves: energies unchanged %ld, pure shifts %ld\n", t,
               t ? S.dds_upd / (double)t : 0.0, t ? S.dds_rebuild / (double)t : 0.0, S.dds_fallback, S.DS.M, S.root_same, S.dds_shift); }
    if (S.use_dds) printf("# measurement: sampler state reused %ld of %ld closed measurements (removals accurate in %ld of %ld tries)\n",
                          Mz.ds_reused, nclosed_tot, Mz.ds_reused, Mz.ds_tried);
    printf("# steps_per_sweep %ld sweeps %ld closed_frac %.4f ms_per_sweep %.4f cpu_ms_per_sweep %.4f tau_int_E %.2f q_max %ld\n",
           nsteps, nsweep, (double)nclosed_tot / nsweep, 1e3 * secs / nsweep, 1e3 * cpus / nsweep, tau, S.qmax);
    if (check_every) printf("# check: %ld comparisons, max deviation %.3g\n", nchecks, check_max);
    if (mv.refresh) printf("# refresh: failed count draws or invalid residual walks: %ld\n", S.refresh_fail);
    for (int i = 0; i < MV_N; i++) if (S.att[i]) printf("#  acc %-10s %ld/%ld = %.4f\n", MOVE_NAMES[i], S.acc[i], S.att[i], (double)S.acc[i] / S.att[i]);
    BU.print_stats();
    if (qh > 0) { double t = 0; for (double x : qhist) t += x; for (int k = 0; k < qh; k++) printf("QHIST %d %.0f %.8f\n", k, qhist[k], qhist[k] / std::max(1.0, (double)nclosed_tot)); }
    return 0;
}
