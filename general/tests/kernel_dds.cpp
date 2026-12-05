// Random walks of node additions and removals with the Taylor state (ddstate.hpp), compared with the Opitz kernel
// (opitz.hpp) after every update; the state is rebuilt from the node list when its running error bound exceeds the
// tolerance, as in the sampler. Also checks the trial additions used for omega_k.
//   c++ -O3 -std=c++17 -I.. kernel_dds.cpp -o kernel_dds && ./kernel_dds
#include "../ddstate.hpp"
#include "../opitz.hpp"
#include <cstdio>
#include <random>
int main() {
    std::mt19937_64 rng(7); OpitzScratch W; const double beta = 1.0;
    printf("%8s %6s %8s %10s %12s %12s\n", "spread", "q~", "updates", "rebuilds", "max err", "max err add");
    for (double sp : {2.0, 10.0, 40.0, 100.0, 300.0})
        for (int qt : {20, 120}) {
            std::uniform_real_distribution<double> ue(0, sp);
            std::vector<double> E; for (int i = 0; i < qt; i++) E.push_back(ue(rng));
            auto xs = [&]() { std::vector<double> x; for (double e : E) x.push_back(-beta * e); return x; };
            DDState D; auto x0 = xs(); D.build(x0.data(), x0.size(), 0.15 * sp + 4);
            long rebuilds = 0; double emax = 0, eadd = 0; const int N = 20000;
            for (int t = 0; t < N; t++) {
                bool ins = E.size() < 3 || (E.size() < (size_t)2 * qt && rng() % 2);
                if (ins) { double e = ue(rng); if (!D.covers(-beta * e)) { E.push_back(e); auto x = xs(); D.build(x.data(), x.size(), 0.15 * sp + 4); rebuilds++; continue; }
                           E.push_back(e); D.add(-beta * e); }
                else { size_t k = rng() % E.size(); double e = E[k]; E.erase(E.begin() + k); D.remove(-beta * e); }
                if (!D.accurate(1e-10)) { auto x = xs(); D.build(x.data(), x.size(), 0.15 * sp + 4); rebuilds++; }
                if (t % 50 == 0) {
                    double ref = log_dd(E.data(), E.size(), beta, W) - (E.size() - 1) * std::log(beta);
                    emax = std::max(emax, std::fabs(D.log_value() - ref));
                    double xa = -beta * E[rng() % E.size()], la; D.add_logs(&xa, 1, &la);
                    std::vector<double> E2 = E; E2.push_back(-xa / beta);
                    double ref2 = log_dd(E2.data(), E2.size(), beta, W) - (E2.size() - 1) * std::log(beta);
                    eadd = std::max(eadd, std::fabs(la - ref2));
                }
            }
            printf("%8.0f %6d %8d %10ld %12.1e %12.1e\n", sp, qt, N, rebuilds, emax, eadd);
        }
}
