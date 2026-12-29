#pragma once
#include "closed_proposal.hpp"
#include <complex>
#include <stdexcept>

// Physical PMR engine. Compile closed_proposal.cpp once without host macros.
namespace pmr37 {
struct SpinTerm {
    std::complex<double> value;
    List z;                         // product of (2 bit - 1) on departure
};
struct SpinModel {
    int n;
    std::vector<SpinTerm> diagonal;
    std::vector<List> flips;        // distinct nonempty XOR masks in host order
    std::vector<std::vector<SpinTerm>> hopping;
    explicit SpinModel(int count):n(count) {}
    bool is_real() const {
        for(const auto& group:hopping)
            for(const auto& h:group) if(h.value.imag()!=0) return false;
        return true;
    }
    void hop(List sites, std::complex<double> amplitude) {
        flips.push_back(std::move(sites));
        hopping.push_back({{amplitude,{}}});
    }
    // Convert a dense, real diagonal on a small ordered subset by a
    // Walsh transform. The last site is the fastest varying bit.
    void diagonal_table(const List& sites, std::vector<double> values);
};

// Older PMR programs multiply D on arrival. Convert once, including the
// signs on flipped Z factors (in particular imaginary Y coefficients).
template<class Masks,class DiagMasks,class D0,class Sizes,class ZMasks,class Coeff>
SpinModel spin_model(int n,int count,const Masks& perm,int nd,const DiagMasks& dz,
                     const D0& d0,const Sizes& sizes,const ZMasks& hz,
                     const Coeff& h,double scale=1.) {
    SpinModel out(n);
    auto sites=[n](const auto& x){
        List v;
        for(int i=0;i<n;i++) if(x[i]) v.push_back(i);
        return v;
    };
    for(int i=0;i<nd;i++) out.diagonal.push_back({std::real(d0[i]),sites(dz[i])});
    for(int t=0;t<count;t++){
        out.flips.push_back(sites(perm[t]));
        out.hopping.emplace_back();
        for(int j=0;j<sizes[t];j++){
            auto c=std::complex<double>(h[t][j])*scale;
            if((hz[t][j]&perm[t]).count()%2) c=-c;
            out.hopping.back().push_back({c,sites(hz[t][j])});
        }
    }
    return out;
}

enum class Move {
    basis, label, swap, pair, separated, subcycle, reroot, reroot_hb,
    reversal, exchange, worm, rotation, refresh, block, timed, cluster,
    bridge, euler, composite, split_join, weighted_refresh, mixture,
    // More expensive alternatives, opt in explicitly.
    confluent, supported_worm
};
// Select a single kernel at the host call site, leaving the separately
// compiled engine and its public defaults independent of build flags.
#ifdef PMR_SPIN_MOVE
static constexpr Move host_move=Move::PMR_SPIN_MOVE;
#else
static constexpr Move host_move=Move::mixture;
#endif
class SpinHalf {
    struct Impl;
    std::unique_ptr<Impl> p;
public:
    // Coefficients are those of a Hermitian spin Hamiltonian.
    SpinHalf(const SpinModel&, double inverse_temperature, int fixed_ones=-1,
             std::uint64_t seed=1);
    ~SpinHalf();
    double inverse_temperature() const;
    int sector() const;
    // Persistent chain. Observe only scheduled closed visits.
    void step(Move which=Move::mixture);
    // Import a supported closed state, leaving the current state alone on failure.
    bool load(const List& z,const List& word);
    bool closed() const;
    const List& state() const;
    const List& word() const;
    double diagonal() const;
    double energy2() const;
    double log_weight() const;
    std::complex<double> phase() const;
    double check();
    // One reversible transition between closed visits. ratio = log of
    // reverse/forward. For the physical modulus target accept directly.
    // For different ensembles apply their log weight difference + ratio.
    bool draw(List& root,List& word,std::uint64_t seed,double& ratio,
              Move which=Move::mixture);
    // Sample ordered physical event times conditional on the current word.
    std::vector<double> times();
};
}
