// Compile with assertions enabled. Compare against direct PMR summation.
#include "../subgroup.hpp"
#include <cassert>
#include <array>
using V=std::vector<int>;
using R=long double;
using Bins=std::array<R,7>;
Bins obs(const V& z,const V& word) {
    Bins v{1,R(z[0]),R(word.size()),R(word.size()==2),0,0,0};
    for (int t:word) ++v[4+t];
    return v;
}

int main() {
    divdiff_init();
    Model m; m.load_spec("diamond/toy.spec"); m.finalize();
    Sampler s(m,1.25,34232);
    SubgroupHB hb(s,4);
    assert(hb.groups.size()==4);
    auto g=hb.generate({m.labels[0].disp});
    assert(g.size()==2);
    s.word={1,1}; s.full_rebuild();
    auto a=hb.project(g);
    assert(a.r==2 && a.d==2);
    R logZ;
    hb.sample_order(a,&logZ);
    Bins exact{},sq{},samples{};
    // X1 and X0 X1 project to the same external label. There are
    // exactly two such events. Enumerate all interleavings through q=18.
    for (V z: a.root) {
        V w;
        std::function<void(int)> enumerate=[&](int boundaries) {
            if (boundaries==2) {
                R p=std::exp(R(Mixing::score(s,z,w)));
                auto v=obs(z,w);
                for (size_t j=0;j<v.size();++j) {
                    exact[j]+=p*v[j];
                    sq[j]+=p*v[j]*v[j];
                }
            }
            if (w.size()==18) return;
            for (int t=0;t<3;++t) {
                if (boundaries==2 && t) continue;
                w.push_back(t); enumerate(boundaries+(t!=0)); w.pop_back();
            }
        };
        enumerate(0);
    }
    printf("direct %.15Lg series %.15Lg\n",exact[0],std::exp(logZ));
    assert(std::abs(logZ-std::log(exact[0]))<2e-12L);
    // A different microscopic representative yields the same conditional.
    s.root={1,0}; s.word={2,0,1}; s.full_rebuild();
    auto other=hb.project(g);
    R check;
    hb.sample_order(other,&check);
    assert(std::abs(check-logZ)<1e-15L);
    const int N=30000;
    for (int k=0;k<N;++k) {
        auto select=hb.sample_order(a);
        V w; hb.traceback(a,select.first,select.second,w);
        auto z=a.root[select.second];
        auto v=obs(z,w);
        assert(v[5]+v[6]==2 && std::isfinite(Mixing::score(s,z,w)));
        for (size_t j=0;j<v.size();++j) samples[j]+=v[j];
    }
    for (int j=1;j<7;++j) {
        R ref=exact[j]/exact[0],variance=sq[j]/exact[0]-ref*ref;
        R pull=(samples[j]/N-ref)*std::sqrt(N/variance);
        printf("stat %d sample %.7Lg reference %.7Lg pull %.3Lg\n",j,samples[j]/N,ref,pull);
        assert(std::abs(pull)<6);
    }
    // The entire group gives an empty skeleton and the full thermal trace.
    auto all=hb.generate({m.labels[0].disp,m.labels[1].disp});
    auto full=hb.project(all);
    assert(full.r==0 && full.d==4);
    hb.sample_order(full,&logZ);
    printf("full %.16Lg\n",std::exp(logZ));
    for (int i=0;i<500;++i) { hb.run(); assert(s.closed && s.check()<1e-10); }
    assert(hb.orders && hb.roots);
    s.root={0,0}; s.word={0}; s.full_rebuild();
    hb.run(); assert(hb.open==1 && s.word==V{0});
    // Uniform diagonal, no internal supported hops. Nontrivial spectator
    // sector restriction, and the only surviving series term is k=0.
    Model b; b.load_spec("subgroup/sector.spec"); b.finalize();
    Sampler t(b,2,123);
    t.word={1,1}; t.full_rebuild();
    SubgroupHB blocked(t,2);
    auto inactive=blocked.project(blocked.generate({b.labels[0].disp}));
    assert(inactive.lambda==0 && inactive.r==2);
    auto pick=blocked.sample_order(inactive,&logZ);
    assert(pick.first==0 && std::abs(std::exp(logZ)-2)<1e-14L);
    V w; blocked.traceback(inactive,0,pick.second,w);
    assert(w==t.word && inactive.root[pick.second]==t.root);
    // Frustrated sign control. Absolute partition function must match
    // the all-negative model and phases must recover the signed trace.
    Model signed_model;
    signed_model.load_spec("subgroup/signed.spec"); signed_model.finalize();
    Sampler y(signed_model,1.25,267);
    SubgroupHB signs(y,4);
    auto ensemble=signs.project(all);
    signs.sample_order(ensemble,&logZ);
    printf("modulus %.16Lg\n",std::exp(logZ));
    double mean=0;
    for (int i=0;i<N;++i) {
        auto draw=signs.sample_order(ensemble);
        V word;
        signs.traceback(ensemble,draw.first,draw.second,word);
        y.root=ensemble.root[draw.second]; y.word=word; y.full_rebuild();
        mean+=y.phase().real()/N;
    }
    printf("sign %.12g\n",mean);
    puts("PASS");
}
