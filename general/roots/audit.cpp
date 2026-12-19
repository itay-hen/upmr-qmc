#include "../measure.hpp"
#include "../roots.hpp"
#include <set>
int main(int argc,char** argv){
    divdiff_init();
    for(int t=1;t<argc;t++){
        Model m; m.load_spec(argv[t]);m.finalize();
        Sampler s(m,1.73,118);
        Measure a(m,s);a.setup(); Roots r(s,a,50000,3);
        using I=Roots::I; using V=Roots::V;
        std::set<I> words;
        std::vector<I> all(m.nc);
        int count=1;
        for(int i=0;i<m.nc;i++){
            all[i].resize(m.comps[i].nval());std::iota(all[i].begin(),all[i].end(),0);
            count*=all[i].size();
        }
        double worst=0;long checks=0;
        for(int j=0;j<count;j++){
            I z(m.nc); int y=j;
            for(int i=0;i<m.nc;i++){z[i]=y%all[i].size();y/=all[i].size();}
            if(!m.same_sector(z.data()))continue;
            I w;
            std::function<void(I)> dfs=[&](I x){
                if(x==z && words.insert(w).second){
                    s.root=z; s.word=w; s.full_rebuild();
                    for(int b=0;b<2;b++){
                        auto d=r.domains(), ref=all;
                        if(b) {
                            r.block(d);
                            for(int i=0;i<m.nc;i++) if(d[i].size()==1) ref[i]={z[i]};
                        }
                        V v,u;r.contract(d,&v);
                        if(!r.direct(ref,&u))die("replay failed");
                        for(int i=0;i<a.size();i++){
                            double err=std::abs(v[i]-u[i])/(1+std::abs(u[i]));
                            if(!(err<1e-9)){
                                fprintf(stderr,"%s %s %.17g %.17g\n",argv[t],a.names[i].c_str(),v[i],u[i]);
                                return exit(2);
                            }
                            worst=std::max(err,worst);
                        }
                        checks++;
                    }
                }
                if(w.size()==4)return;
                for(int l=0;l<(int)m.labels.size();l++)if(std::abs(m.amp(l,x.data()))>=1e-14){
                    I v=x; m.apply(l,v.data()); w.push_back(l);dfs(v); w.pop_back();
                }
            };
            dfs(z);
        }
        printf("%s %zu words %ld comparisons max scaled error %.3g\n",argv[t],words.size(),checks,worst);
    }
}
