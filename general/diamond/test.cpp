// Run from general/. Fixed seeds, empirical conditional and flow tests.
#include "../measure.hpp"
#include "../roots.hpp"
#include "../mixing.hpp"
#include <cassert>
using V=std::vector<int>;
void install(Sampler& s,V r,V w) {
    s.root=r; s.word=w; s.full_rebuild();
}
void compare(const char* name,double p,double expected,int N) {
    double z=std::abs(p-expected)/std::sqrt(expected*(1-expected)/N);
    printf("%s p %.6g ref %.6g z %.3g\n",name,p,expected,z);
    assert(z<6);
}
int main() {
    divdiff_init();
    Model m;
    m.load_spec("diamond/toy.spec"); m.finalize();
    Sampler s(m,1.6,77),other(m,.78,490);
    s.supported_worm=true;
    m.make_templates(4,s.templ,s.tinv);
    s.make_groups("labels",4);
    Mixing mix(s);
    mix.width=2;
    V r{0,0},a{0,0},b{1,1},empty;
    Measure meter(m,s); meter.setup();
    Roots roots(s,meter,5000,1);
    constexpr int N=30000;
    auto weight=[&](V z,V w) {
        install(s,z,w);
        return std::exp(s.logW);
    };
    double wa=weight(r,a),wb=weight(r,b),wc=weight(r,{2,2});
    int first=0;
    install(s,r,a);
    for (int i=0;i<N;++i) { mix.bridge(); first+=s.word==a; }
    compare("bridge",first/double(N),wa/(wa+wb+wc),N);
    mix.budget=1;
    V before=s.word;
    mix.bridge(); assert(s.word==before && mix.br.caps==1);
    double z=0;
    for (int i=0;i<4;++i) z+=weight({i/2,i%2},a);
    install(s,r,a);
    int hits=0;
    for (int i=0;i<N;++i) { roots.run(false); hits+=s.root==r; }
    compare("global",hits/double(N),wa/z,N);
    double expected=.5*(wa/(wa+weight({0,1},a))+wa/(wa+weight({1,0},a)));
    hits=0;
    for (int i=0;i<N;++i) {
        install(s,r,a);
        roots.run(true);
        hits+=s.root==r;
    }
    compare("block",hits/double(N),expected,N);
    // Three distinct out-and-back excursions. Six rooted permutations.
    install(s,r,{0,0,1,1,2,2});
    std::map<V,int> counts;
    double lw=s.logW;
    for (int i=0;i<N;++i) {
        mix.tour();
        assert(std::abs(s.logW-lw)<1e-11);
        ++counts[s.word];
    }
    assert(counts.size()==6);
    for (auto& p:counts) compare("tour",p.second/double(N),1./6,N);
    auto flow=[&](const char* name,V x,V y,auto step) {
        double wx=weight(r,x),wy=weight(r,y);
        int f=0,g=0;
        for (int i=0;i<N;++i) {
            install(s,r,x); step(); f+=s.word==y;
            install(s,r,y); step(); g+=s.word==x;
        }
        double dev=std::abs(f*wx-g*wy)/std::sqrt(wx*wx*f+wy*wy*g);
        printf("%s counts %d %d z %.3g\n",name,f,g,dev);
        assert(f>20 && g>20 && dev<6);
    };
    flow("worm",empty,{0},[&](){s.worm_move();});
    flow("refresh",empty,a,[&](){mix.refresh();});
    flow("composite",a,b,[&](){mix.twice();});
    // Third label vanishes in this spectator sector. Every single
    // triangle completion from aa is forbidden. Two can reach bb.
    Model zero;
    zero.load_spec("diamond/zero.spec"); zero.finalize();
    Sampler t(zero,1.6,98);
    zero.make_templates(4,t.templ,t.tinv);
    assert(t.templ.size()==1);
    Mixing mt(t);
    hits=0;
    for (int i=0;i<N;++i) {
        install(t,{0,0,0},a);
        t.subcycle_move();
        assert(t.word==a);
        mt.twice();
        hits+=t.word==b;
    }
    printf("through zero %d\n",hits);
    assert(hits>20);
    // Directed triangle in both orientations. Enumerate the exact
    // occurrence multiset to test the choice of last exits.
    V tri{0,1,2,2,1,0};
    auto graph=[&](V w) {
        std::map<std::pair<V,int>,int> edges;
        V z=r;
        for (int label:w) {
            ++edges[{z,label}];
            m.apply(label,z.data());
        }
        return edges;
    };
    auto fixed=graph(tri);
    counts.clear();
    V perm=tri;
    std::sort(perm.begin(),perm.end());
    do { if (graph(perm)==fixed) counts[perm]=0; }
    while (std::next_permutation(perm.begin(),perm.end()));
    assert(counts.size()==6);
    install(s,r,tri);
    for (int i=0;i<N;++i) {
        mix.tour();
        ++counts.at(s.word);
    }
    for (auto& p:counts) compare("tree",p.second/double(N),1./6,N);
    Ladder pt(s);
    pt.slots.push_back(&other); pt.stats.emplace_back(); pt.id.push_back(1);
    install(s,r,a); install(other,r,empty);
    double one=s.logW+other.logW;
    install(s,r,empty); install(other,r,a);
    double two=s.logW+other.logW;
    hits=0;
    for (int i=0;i<N;++i) { pt.exchange(0); hits+=s.word==a; }
    compare("exchange",hits/double(N),1/(1+std::exp(two-one)),N);
}
