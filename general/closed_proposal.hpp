#pragma once
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

// Standalone interface for samplers with a different weight or estimator.
// Compile closed_proposal.cpp as its own translation unit.
namespace pmr37 {
using Shift = std::vector<std::pair<int,int>>;
using List = std::vector<int>;
class Proposal {
    struct Impl;
    std::unique_ptr<Impl> impl;
public:
    // Positive dimensions are cyclic. Negative dimensions denote bounded
    // occupations 0,...,abs(d)-1 with ordinary integer displacement.
    Proposal(const List& dimensions, const std::vector<Shift>& shifts);
    ~Proposal();
    // On success, replace copies of the current closed root and word by
    // a candidate. Accept with min(1, exp(log_target_new - log_target_old
    // + log_reverse_over_forward)). Reject unsupported candidates.
    bool draw(List& root, List& word, std::uint64_t seed, double& log_reverse_over_forward);
};

template<class Masks>
std::vector<Shift> binary(int n, int count, const Masks& masks) {
    std::vector<Shift> result(count);
    for(int t=0;t<count;t++) for(int j=0;j<n;j++)
        if(masks[t][j]) result[t].push_back({j,1});
    return result;
}
}
