#include "../trajectory.hpp"
#include <cassert>
int main() {
    divdiff_init();
    Model m; m.load_spec("trajectory/one.spec"); m.finalize();
    const double beta=1.75,a=1.2,g=.9;
    const int N=60000;
    Sampler s(m,beta,952);
    Trajectory u(s,2,1.0);
    // A q=2 path from state zero spends time t in the high state.
    // Density is proportional to (beta-t) exp(-a t).
    double den=beta/a+std::expm1(-beta*a)/(a*a);
    double mean=(beta/(a*a)+beta*std::exp(-beta*a)/(a*a)
                 +2*std::expm1(-beta*a)/(a*a*a))/den;
    double sum=0,sq=0;
    int up=0,down=0;
    for(int k=0;k<N;++k) {
        s.root={0}; s.word={0,0}; s.full_rebuild();
        auto p=u.lift(); double t=p[1].time-p[0].time;
        assert(t>0 && t<beta);
        sum+=t; sq+=t*t;
        auto z=s.root;
        u.update(u.blocks[0],z,p);
        down+=p.empty() && z[0]==0;
        p.clear(); z={0};
        u.update(u.blocks[0],z,p);
        up+=p.size()==2 && z[0]==0;
    }
    double se=std::sqrt((sq/N-std::pow(sum/N,2))/N);
    double ratio=g*g*den;
    double dev=std::abs(up-ratio*down)/std::sqrt(up+ratio*ratio*down);
    printf("mean time %.7g exact %.7g SE %.3g, flows %d %d, expected ratio %.7g pull %.4g\n",
           sum/N,mean,se,up,down,ratio,dev);
    assert(std::abs(sum/N-mean)<6*se && dev<6 && up>1000 && down>1000);
    Model sign; sign.load_spec("trajectory/signed.spec"); sign.finalize();
    for(int test=0;test<2;++test) {
        Sampler y(sign,1.25,59+test);
        Trajectory v(y,2,1);
        PathLadder ladder(v,4,.32,2,13);
        double phase=0,q=0;
        for(int i=-500;i<N;++i) {
            if(test) ladder.step(2,1);
            else v.run(3);
            if(i%1000==0) assert(y.check()<1.e-10);
            if(i>=0) {phase+=y.phase().real();q+=y.q();}
        }
        printf("signed ladder %d sign %.7g exact .52191322 q %.7g returns %ld\n",test,phase/N,q/N,ladder.returns);
        assert(std::abs(phase/N-.52191322)<.025);
        assert(!test || ladder.returns>200);
    }
}
