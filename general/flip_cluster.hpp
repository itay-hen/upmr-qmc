#pragma once
#include "timed.hpp"

// Spin-flip cluster heat bath on the timed walk (see flip/README.md).
// Two-level spins flip; single-spin hops and virtual events are cuts; every
// other hop is pinned in place. All odds are in the absolute ensemble.
struct FlipCluster {
    using V=std::vector<int>;
    using Path=std::vector<TimedWalk::Event>;
    struct Factor { V sites,flips,terms; };
    struct Item { double time; int t,c; };              // t<0: virtual event on c
    struct Cut { int item,c,before,after,ob,oa; };
    TimedWalk& u;
    const Model& m;
    Sampler& s;
    int n,nflip=0;
    V flippable,cutlab,cutof;                          // component -> cut label, label -> component
    std::vector<double> g;
    std::vector<V> touch,incident;
    std::vector<Factor> factors;
    bool pinned=false;
    bool want_improved=false,neutral=false;     // (timed mode) cluster estimator of the last draw
    double improved=0;
    // Clusters of the last draw before they were flipped, for --multi: at each cut segment a (spin va) ends, b (spin vb) starts
    struct Record { double time; int c,a,b,va,vb; };
    bool record=false;                          // needs want_improved
    std::vector<Record> rec;
    std::vector<double> rec_length;             // cluster -> int Z dtau over its segments
    long calls=0,skips=0,clusters=0,virtuals=0,rejected=0,changed=0;
    double largest=0,flipped=0;
    static void unique(V& v) {
        std::sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
    }
    static void support(V& v,const CStr& a) {
        for(auto& o:a.ops) v.push_back(o.c);
        v.insert(v.end(),a.jw.begin(),a.jw.end());
    }
    explicit FlipCluster(TimedWalk& a):u(a),m(a.m),s(a.s),n(a.m.nc) {
        flippable.assign(n,0); cutlab.assign(n,-1); g.assign(n,0);
        cutof.assign(m.labels.size(),-1);
        for(int i=0;i<n;++i) if(m.comps[i].kind=='S' && m.comps[i].d==2) { flippable[i]=1; ++nflip; }
        std::mt19937_64 probe(2718281828ULL);           // setup only; the sampler stream is untouched
        V z,y;
        for(int t=0;t<int(m.labels.size());++t) {
            auto& l=m.labels[t];
            if(l.disp.size()!=1 || !flippable[l.disp[0].first]) continue;
            int i=l.disp[0].first;
            bool local=true;
            for(int k:l.strs) {
                if(!m.hs[k].jw.empty()) local=false;
                for(auto& o:m.hs[k].ops) if(o.c!=i) local=false;
            }
            if(!local) continue;
            // The modulus must not depend on the state, and the hop must stay in the sector.
            double ref=-1; bool ok=true;
            for(int trial=0;trial<64 && ok;++trial) {
                m.random_state(probe,z);
                for(int v=0;v<2 && ok;++v) {
                    z[i]=v;
                    double w=std::abs(m.amp(t,z.data()));
                    if(ref<0) ref=w;
                    if(!(w>0) || std::fabs(w-ref)>1e-12*ref) ok=false;
                }
                y=z; y[i]^=1;
                for(size_t o=0;o<m.cons.size() && ok;++o)
                    if(std::fabs(m.consval(o,z.data())-m.consval(o,y.data()))>1e-9) ok=false;
            }
            if(!ok) continue;
            cutlab[i]=t; cutof[t]=i; g[i]=ref;
        }
        bool any=false;
        for(int i=0;i<n;++i) any|=cutlab[i]>=0;
        if(!any) die("flip cluster needs a two-level spin with a single-spin hop of constant modulus");
        touch.resize(m.labels.size());
        for(int t=0;t<int(m.labels.size());++t) if(cutof[t]<0) {
            pinned=true;
            V v;
            for(auto e:m.labels[t].disp) v.push_back(e.first);
            for(int k:m.labels[t].strs) support(v,m.hs[k]);
            unique(v);
            for(int i:v) if(flippable[i]) touch[t].push_back(i);
        }
        std::map<V,V> groups;
        for(int k:m.diag) {
            V v; support(v,m.hs[k]); unique(v);
            groups[v].push_back(k);
        }
        incident.resize(n);
        bool wide=false;
        for(auto& gr:groups) {
            Factor f; f.sites=gr.first; f.terms=gr.second;
            for(int i:f.sites) if(flippable[i]) f.flips.push_back(i);
            if(f.flips.empty()) continue;
            wide|=f.flips.size()>8;
            for(int i:f.sites) incident[i].push_back(factors.size());
            factors.push_back(std::move(f));
        }
        if(wide) fprintf(stderr,"warning: flip cluster joins every spin of diagonal factors with more than 8 spins; "
                                "their relative orientation needs the other updates\n");
    }
    void update(V& root,Path& path) {
        ++calls;
        std::exponential_distribution<double> gap(1);
        std::vector<Item> items,fresh;
        for(;;) {
            fresh.clear();
            for(int i=0;i<n;++i) if(cutlab[i]>=0)
                for(double t=gap(s.rng)/g[i];t<s.beta;t+=gap(s.rng)/g[i]) fresh.push_back({t,-1,i});
            std::sort(fresh.begin(),fresh.end(),[](const Item& a,const Item& b){return a.time<b.time;});
            items.clear();
            size_t k=0;
            for(auto& e:path) {
                while(k<fresh.size() && fresh[k].time<e.time) items.push_back(fresh[k++]);
                items.push_back({e.time,e.t,-1});
            }
            while(k<fresh.size()) items.push_back(fresh[k++]);
            bool tie=false;
            for(size_t j=1;j<items.size();++j)
                if(!(items[j].time>items[j-1].time) && (items[j].t<0 || items[j-1].t<0)) tie=true;
            if(!tie) break;
        }
        virtuals+=fresh.size();
        Bonds b;
        V z=root,leg(n,-1);
        std::vector<double> start(n,0),length,signedlen;
        for(int i=0;i<n;++i) if(flippable[i]) { leg[i]=b.add(); length.push_back(0); }
        const bool imp=want_improved && !pinned;      // without pinned events a segment has one spin value
        if(imp) signedlen.assign(length.size(),0);
        neutral=false;
        V first=leg;
        std::vector<double> last(factors.size());
        std::vector<Cut> cuts;
        std::vector<double> w;
        auto interval=[&](int k,double time) {
            double dt=time-last[k];
            if(dt<=0) return;
            last[k]=time;
            auto& f=factors[k];
            auto energy=[&]() {
                double val=0;
                for(int j:f.terms) val+=m.diagval(m.hs[j],z.data());
                return val;
            };
            int nf=f.flips.size();
            double e=energy();
            if(nf==1) {
                int a=f.flips[0];
                z[a]^=1; b.bias(leg[a],(e-energy())*dt); z[a]^=1;
                return;
            }
            if(nf==2) {
                // Log weights relative to the current pair: 0, h, g, d.
                int x=f.flips[0],y=f.flips[1];
                z[x]^=1; double h=(e-energy())*dt;
                z[y]^=1; double d=(e-energy())*dt;
                z[x]^=1; double gg=(e-energy())*dt;
                z[y]^=1;
                double rel=.5*(h+gg-d);
                b.bias(leg[x],h-rel); b.bias(leg[y],gg-rel);
                if(rel<0 && b.find(leg[x])!=b.find(leg[y]) && s.U() < -std::expm1(rel)) b.join(leg[x],leg[y]);
                return;
            }
            if(nf>8) {
                for(int i:f.flips) z[i]^=1;
                double all=(e-energy())*dt;
                for(int i:f.flips) z[i]^=1;
                for(int i:f.flips) b.join(leg[f.flips[0]],leg[i]);
                b.bias(leg[f.flips[0]],all);
                return;
            }
            // Flat part exp(low) leaves every spin free; the rest keeps the factor rigid.
            double low=0,all=0;
            int full=(1<<nf)-1;
            for(int code=1,mask=0;code<=full;++code) {
                int bit=__builtin_ctz(code);                // Gray code: one spin changes per step
                mask^=1<<bit; z[f.flips[bit]]^=1;
                double x=(e-energy())*dt;
                low=std::min(low,x);
                if(mask==full) all=x;
            }
            z[f.flips[nf-1]]^=1;                            // the Gray walk ends with only the last spin flipped
            if(!(low<0) || !(s.U() < -std::expm1(low))) return;
            for(int i:f.flips) b.join(leg[f.flips[0]],leg[i]);
            b.bias(leg[f.flips[0]],all>low?std::log(std::expm1(all-low))+low-std::log(-std::expm1(low)):-INFINITY);
        };
        auto cut=[&](int item,int i,double time,bool hop) {
            for(int k:incident[i]) interval(k,time);
            length[leg[i]]+=time-start[i];
            if(imp) { signedlen[leg[i]]+=(2*z[i]-1)*(time-start[i]); signedlen.push_back(0); }
            start[i]=time;
            int v=b.add(); length.push_back(0);
            cuts.push_back({item,i,leg[i],v,z[i],z[i]^int(hop)});
            if(hop) z[i]^=1;
            leg[i]=v;
        };
        for(int j=0;j<int(items.size());++j) {
            auto& it=items[j];
            if(it.t<0) { cut(j,it.c,it.time,false); continue; }
            if(cutof[it.t]>=0) { cut(j,cutof[it.t],it.time,true); continue; }
            int t=it.t;
            for(auto e:m.labels[t].disp) for(int k:incident[e.first]) interval(k,it.time);
            auto& v=touch[t];
            if(!v.empty()) {
                double cur=std::abs(m.amp(t,z.data()));
                if(!(cur>0)) die("invalid flip cluster input");
                for(int i:v) { z[i]^=1; b.join(leg[v[0]],leg[i]); }
                double alt=std::abs(m.amp(t,z.data()));
                for(int i:v) z[i]^=1;
                b.bias(leg[v[0]],alt==0.0?-INFINITY:std::log(alt)-std::log(cur));
            }
            m.apply(t,z.data());
        }
        if(z!=root) die("open flip cluster input");
        for(int k=0;k<int(factors.size());++k) interval(k,s.beta);
        for(int i=0;i<n;++i) if(flippable[i]) {
            length[leg[i]]+=s.beta-start[i];
            if(imp) signedlen[leg[i]]+=(2*z[i]-1)*(s.beta-start[i]);
            b.join(first[i],leg[i]);
        }
        int size=b.parent.size();
        V flip(size);
        std::vector<double> mass(size);
        for(int i=0;i<size;++i) mass[b.find(i)]+=length[i];
        double big=0,moved=0,total=nflip*s.beta;
        if(imp) {
            std::vector<double> sum(size);
            for(int i=0;i<size;++i) sum[b.find(i)]+=signedlen[i];
            neutral=true; improved=0;
            for(int i=0;i<size;++i) if(b.find(i)==i) {
                if(!(std::fabs(b.odds[i])<1e-12)) neutral=false;
                improved+=sum[i]*sum[i];
            }
            improved/=s.beta;
            if(record) {
                V id(size,-1);
                rec.clear(); rec_length.clear();
                for(int i=0;i<size;++i) if(b.find(i)==i) { id[i]=rec_length.size(); rec_length.push_back(sum[i]); }
                for(auto& x:cuts) rec.push_back({items[x.item].time,x.c,id[b.find(x.before)],id[b.find(x.after)],2*x.ob-1,2*x.oa-1});
            }
        }
        for(int i=0;i<size;++i) if(b.find(i)==i) {
            ++clusters;
            double x=b.odds[i];
            if(std::isnan(x)) die("flip cluster odds out of range");
            flip[i]=s.U()<(x>=0?1/(1+std::exp(-x)):std::exp(x)/(1+std::exp(x)));
            big=std::max(big,mass[i]);
            if(flip[i]) moved+=mass[i];
        }
        largest+=big/total;
        V out=root;
        for(int i=0;i<n;++i) if(flippable[i]) out[i]^=flip[b.find(first[i])];
        if(!m.same_sector(out.data())) { ++rejected; return; }
        flipped+=moved/total; changed+=moved>0;
        root.swap(out);
        Path next;
        size_t c=0;
        for(int j=0;j<int(items.size());++j) {
            if(c<cuts.size() && cuts[c].item==j) {
                auto& x=cuts[c++];
                if((x.ob^flip[b.find(x.before)])!=(x.oa^flip[b.find(x.after)])) next.push_back({items[j].time,cutlab[x.c]});
            } else next.push_back({items[j].time,items[j].t});
        }
        path.swap(next);
    }
    void run(int count) {
        if(!s.closed) { ++skips; return; }
        auto path=u.lift();
        V root=s.root;
        for(int i=0;i<count;++i) update(root,path);
        u.install(root,path);
    }
    void report() const {
        double d=std::max(1L,calls);
        printf("# flip cluster draws %ld clusters %.4g largest %.4g virtual %.4g flipped %.4g changed %ld "
               "sector_reject %ld skipped %ld%s\n",calls,clusters/d,largest/d,virtuals/d,flipped/d,changed,
               rejected,skips,pinned?" (pinned events present)":"");
    }
};
