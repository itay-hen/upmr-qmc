#include "../measure.hpp"
#include "../roots.hpp"
int main(int argc,char** argv){
    divdiff_init();
    for(int t=1;t<argc;t++) {
        Model m;m.load_spec(argv[t]);m.finalize();
        Sampler s(m,1.4,1428); Measure a(m,s);a.setup();
        Roots r(s,a,50000,3);
        using I=Roots::I;using V=Roots::V;
        for(int mode=0;mode<3;mode++){
            s.word.clear();s.root=m.root0;s.full_rebuild();
            if(mode){
                for(int l=0;l<(int)m.labels.size();l++) if(std::abs(m.amp(l,s.root.data()))>1e-14){
                    s.word={l,m.labels[l].inv};s.full_rebuild();break;
                }
            }
            auto d=r.domains();
            if(mode==2) r.block(d);
            std::map<I,double> target,seen;
            double den=0; I z(m.nc),orig=s.root;
            std::function<void(int)> rec=[&](int i){
                if(i<m.nc){for(int x:d[i]){z[i]=x;rec(i+1);}return;}
                if(!m.same_sector(z.data()))return;
                I x=z;
                for(int l:s.word){
                    if(std::abs(m.amp(l,x.data()))<1e-14)return;
                    m.apply(l,x.data());
                }
                s.root=z;s.full_rebuild();den+=target[z]=std::exp(s.logW);
            };
            rec(0);s.root=orig;s.full_rebuild();
            int N=12000;
            for(int j=0;j<N;j++){
                r.contract(d,nullptr);++seen[s.root];
                if(!target.count(s.root) || s.check()>1e-9)die("invalid draw");
            }
            double mx=0,tv=0;
            for(auto& u:target){
                double p=u.second/den,diff=std::abs(seen[u.first]/N-p);
                tv+=diff/2;
                if(N*p*(1-p)>10)mx=std::max(mx,diff*std::sqrt(N/(p*(1-p))));
            }
            if(mx>6)die("draw discrepancy");
            printf("%s mode %d roots %zu max_z %.4f TV %.5f\n",argv[t],mode,target.size(),mx,tv);
        }
    }
}
