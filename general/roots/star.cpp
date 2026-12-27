#include "../measure.hpp"
#include "../roots.hpp"
#include <chrono>
int main(int argc,char**argv) {
    divdiff_init();
    for(int a=1;a<argc;a++){
        Model m; m.load_spec(argv[a]); m.finalize();
        Sampler s(m,1.2,5524);Measure t(m,s);t.setup();
        s.word={0,0};s.full_rebuild();
        auto start=std::chrono::steady_clock::now();
        Roots r(s,t,50000,3);
        Roots::V v;
        bool ok=r.run(false,&v);
        double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        printf("%s %d %ld %ld %.6f %.15g %.15g\n",argv[a],ok,r.arcs,r.profiles,ms,ok?v[t.i_E]:0.,ok?v[t.i_obs0+1]:0.);
    }
}
