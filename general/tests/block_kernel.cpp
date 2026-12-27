// block_kernel.cpp -- draws the block-history update repeatedly from one fixed configuration and prints the histogram
// of outcomes, for comparison with the exact transition row (tests/block_kernel.py).
//   block_kernel (spec|pauli) FILE beta "c,c" eta rankone|max fast|slow|reject n seed state0 state1 ... state0
// States are strings with one digit per component; the word is read off the displacements.
#include "../measure.hpp"
#include "../block.hpp"
int main(int argc, char** argv) {
    if (argc < 11) { fprintf(stderr, "usage: see source\n"); return 1; }
    divdiff_init(); Model m; std::string kind = argv[1];
    if (kind == "spec") m.load_spec(argv[2]); else m.load_pauli(argv[2]);
    m.finalize();
    const double beta = std::stod(argv[3]); const long n = std::stol(argv[8]);
    Sampler S(m, beta, std::stoul(argv[9])); BlockUpdate BU(S); BU.make_blocks(argv[4]); BU.eta = std::stod(argv[5]);
    BU.rankone = std::string(argv[6]) == "rankone"; BU.fast_dd = std::string(argv[7]) != "slow"; if (std::string(argv[7]) == "reject") BU.direct_max = 0; BU.verify = true;
    std::vector<std::vector<int>> P;
    for (int i = 10; i < argc; i++) { std::vector<int> z; for (char ch : std::string(argv[i])) z.push_back(ch - '0'); if ((int)z.size() != m.nc) die("state length"); P.push_back(z); }
    std::vector<int> root = P[0], word;
    for (size_t k = 1; k < P.size(); k++) {
        std::map<int, int> acc; for (int c = 0; c < m.nc; c++) acc[c] = P[k][c] - P[k - 1][c];
        auto it = m.lab_of.find(m.dnorm(acc)); if (it == m.lab_of.end()) die("path step has no label"); word.push_back(it->second);
    }
    std::map<std::string, long> H;
    for (long i = 0; i < n; i++) {
        S.root = root; S.word = word; S.full_rebuild(); S.refresh_kernel();
        if (!S.closed) die("input path is not closed");
        BU.update(0);
        if (S.check() > 1e-9) die("bookkeeping check failed");
        std::string key; for (int k = 0; k <= S.q(); k++) { if (k) key += ','; for (int c = 0; c < m.nc; c++) key += char('0' + S.st(k)[c]); }
        H[key]++;
    }
    for (auto& kv : H) printf("%ld %s\n", kv.second, kv.first.c_str());
    return 0;
}
