// Compare the optimized two-slot proposal with exhaustive ordered pairs.
// Run from general/ with tests/models/ring_pi.spec.
#include "../sampler.hpp"

int main() {
    divdiff_init();
    Model m;
    m.load_spec("tests/models/ring_pi.spec");
    m.finalize();
    Sampler s(m, 2, 1);
    s.make_groups("templates", 4);
    if (s.groups.size() != 1 || s.groups[0].size() != 30) return 1;

    using Pair = std::pair<int, int>;
    std::map<Disp, std::vector<Pair>> classes;
    for (int a : s.groups[0]) for (int b : s.groups[0])
        classes[m.dadd(m.labels[a].disp, m.labels[b].disp)].emplace_back(a, b);

    size_t checks = 0;
    for (const auto& entry : classes) {
        for (auto ab : entry.second) {
            const auto& candidates = s.slot_choices(0, ab.first, ab.second);
            if (candidates != entry.second) return 1;
            for (auto cd : candidates) {
                if (s.slot_choices(0, cd.first, cd.second) != entry.second) return 1;
                ++checks;
            }
        }
    }
    printf("PASS %zu forward/reverse ordered pair checks\n", checks);
}
