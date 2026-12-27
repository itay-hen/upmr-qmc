#include "../cluster.hpp"
#include <cassert>
// Enumerate the closed fixed-time orbit with displacement pairs (0,1),(2,3).
int main(int argc,char**) {
    divdiff_init();
    Model m; m.load_spec(argc>1?"cluster/spectator.spec":"cluster/biased.spec"); m.finalize();
    Sampler s(m,1.4,4321);
    Trajectory u(s,2,1);
    SpaceTime w(u,false,128,5000);
    using V=SpaceTime::V;
    using Path=SpaceTime::Path;
    V p{1,0,3,2};
    assert(w.menu.size()==9);
    for(auto& a:w.menu) if(a.p==p) { auto copy=a; w.menu={copy}; break; }
    assert(w.menu.size()==1 && w.menu[0].p==p);
    std::vector<V> roots;
    std::vector<Path> paths;
    std::vector<double> weights;
    for(int id=0;id<64;++id) {
        V z(4);
        for(int k=0;k<4;++k) z[k]=(id>>k)&1;
        int a=(id>>4)&1,b=2+(id>>5);
        Path t{{.13,a},{.38,b},{.82,a},{1.19,b}};
        roots.push_back(z); paths.push_back(t);
        double val=1,last=0;
        for(auto e:t) {
            val*=std::exp(-(e.time-last)*m.E(z.data()))*std::abs(m.amp(e.t,z.data()));
            m.apply(e.t,z.data()); last=e.time;
        }
        assert(z==roots.back());
        weights.push_back(val*std::exp(-(s.beta-last)*m.E(z.data())));
    }
    std::discrete_distribution<int> init(weights.begin(),weights.end());
    int flow[64][64]={},out[64]={};
    int N=500000;
    for(int it=0;it<N;++it) {
        int i=init(s.rng);
        auto z=roots[i]; auto t=paths[i];
        w.update(z,t);
        int j=16*t[0].t+32*(t[1].t-2);
        for(int k=0;k<4;++k) j+=z[k]<<k;
        assert(j>=0 && j<64 && roots[j]==z);
        for(int k=0;k<4;++k) assert(paths[j][k].t==t[k].t);
        ++flow[i][j]; ++out[j];
    }
    double total=0,dev=0,stationary=0;
    for(double v:weights) total+=v;
    int checked=0;
    for(int i=0;i<64;++i) {
        double p=weights[i]/total;
        stationary=std::max(stationary,std::abs(out[i]-N*p)/std::sqrt(N*p*(1-p)));
        for(int j=0;j<i;++j) {
            double count=flow[i][j]+flow[j][i];
            if(count>=50) {
                ++checked;
                dev=std::max(dev,std::abs(flow[i][j]-flow[j][i])/std::sqrt(count));
            }
        }
    }
    w.report();
    printf("N %d states 64 tested pairs %d max flow pull %.5g max stationary pull %.5g\n",N,checked,dev,stationary);
    assert(dev<6 && stationary<6);
    if(argc>1) assert(checked==32 && w.mixed==0);
    else assert(checked>40 && w.mixed>10000);
}
