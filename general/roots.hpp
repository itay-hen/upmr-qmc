// Exact conditional kernels for closed words. Include after measure.hpp.
#pragma once
#include <memory>
#include <numeric>

struct Roots {
    using I = std::vector<int>;
    using V = std::vector<double>;
    using C = std::vector<cplx>;
    using Profile = std::vector<long double>;
    Sampler& s;
    const Model& m;
    Measure& meas;
    int n, cap, width;
    std::vector<I> adj, support;
    long global=0, local=0, changed=0, averages=0, skipped=0, arcs=0, profiles=0, replay=0;
    std::unique_ptr<Sampler> copy;
    std::unique_ptr<Measure> meter;
    static I scope(const CStr& t) {
        I a=t.jw;
        for(auto& op:t.ops) a.push_back(op.c);
        return a;
    }
    Roots(Sampler& S, Measure& M, int budget, int block):
        s(S),m(S.m),meas(M),n(m.nc),cap(budget),width(block),adj(n) {
        if(cap<1 || width<1) die("positive root limits required");
        auto connect=[&](const I& a){
            for(int i:a) for(int j:a) if(i!=j) adj[i].push_back(j);
        };
        for(int i:m.diag) connect(scope(m.hs[i]));
        for(auto& l:m.labels) {
            I a;
            for(int i:l.strs) {
                I b=scope(m.hs[i]); a.insert(a.end(),b.begin(),b.end());
            }
            std::sort(a.begin(),a.end());
            a.erase(std::unique(a.begin(),a.end()),a.end());
            support.push_back(a);
            connect(a);
        }
        for(auto& t:m.cs) connect(scope(t));
        for(auto& a:adj) {
            std::sort(a.begin(),a.end());
            a.erase(std::unique(a.begin(),a.end()),a.end());
        }
    }
    // Necessary local support test. A sum of strings survives if ANY branch
    // survives locally. Destructive interference is checked later by amp().
    std::vector<I> domains() const {
        std::vector<I> d(n);
        for(int i=0;i<n;i++) {
            d[i].resize(m.comps[i].nval());
            std::iota(d[i].begin(),d[i].end(),0);
        }
        for(int k=0;k<s.q();k++) {
            int l=s.word[k];
            for(auto [i,h]:m.labels[l].disp) {
                auto bad=[&](int x){
                    int a=m.norm(i,x+(s.st(k)[i]-s.root[i]));
                    if(a<0 || a>=m.comps[i].nval()) return true;
                    for(int j:m.labels[l].strs) {
                        int v=a;
                        for(auto& op:m.hs[j].ops) if(op.c==i) {
                            v=op.nv[v]; if(v<0) break;
                        }
                        if(v>=0) return false;
                    }
                    return true;
                };
                auto& a=d[i]; a.erase(std::remove_if(a.begin(),a.end(),bad),a.end());
            }
        }
        return d;
    }
    // A spectator touches neither a hop amplitude nor a moving
    // diagonal term. All retained diagonal contributions are shifts.
    // Greedy coloring leaves a factorized law before sector constraints.
    bool spectators=false;
    std::mt19937_64 estimator_rng{0};
    void independent(std::vector<I>& d,bool measure) {
        auto& rng=measure?estimator_rng:s.rng;
        I moving(n),ban(n),order(n);
        for(int l:s.word) {
            for(int j:support[l]) ban[j]=1;
            for(auto [j,h]:m.labels[l].disp) moving[j]=1;
        }
        for(int j:m.diag) {
            I a=scope(m.hs[j]);
            if(std::any_of(a.begin(),a.end(),[&](int i){return moving[i];}))
                for(int i:a) ban[i]=1;
        }
        std::iota(order.begin(),order.end(),0);
        std::shuffle(order.begin(),order.end(),rng);
        for(int i:order) {
            if(ban[i] || d[i].size()==1) d[i]={s.root[i]};
            else for(int j:adj[i]) ban[j]=1;
        }
    }
    // Grow on the interaction graph with an occasional nonlocal link.
    // All random choices depend only on the word and compiled model.
    void block(std::vector<I>& d) {
        I pool,front,seen(n);
        for(int i=0;i<n;i++) if(d[i].size()>1) pool.push_back(i);
        std::shuffle(pool.begin(),pool.end(),s.rng);
        int used=0;
        while(used<width && !pool.empty()) {
            auto& a=(!front.empty() && s.U()<.75)?front:pool;
            int p=s.Ri(a.size()), i=a[p]; a[p]=a.back(); a.pop_back();
            if(seen[i]) continue;
            seen[i]=1; ++used;
            for(int j:adj[i]) if(!seen[j] && d[j].size()>1) front.push_back(j);
        }
        for(int i=0;i<n;i++) if(!seen[i]) d[i]={s.root[i]};
    }
    static double mix(double& a,double b) {
        if(!std::isfinite(b)) die("nonfinite root mass");
        double high=std::max(a,b);
        a=high+std::log1p(std::exp(std::min(a,b)-high));
        return std::exp(b-a);
    }
    struct Edge {int from,x; double logw;};
    struct Node {
        double logw=-INFINITY;
        C moments;
        std::vector<Edge> in;
        void add(double w,const C& v) {
            double f=mix(logw,w);
            if(moments.empty()) moments=v;
            else for(size_t j=0;j<v.size();j++) moments[j]=(1-f)*moments[j]+f*v[j];
        }
    };
    struct Limit {};
    struct Stage { I diag, hops; std::vector<std::pair<int,int>> charge,obs; };
    // Key = frontier assignments, accumulated charges and E_k-E_0.
    // Unneeded coordinates have a canonical zero representation.
    using Key=std::pair<I,Profile>;
    using Index=std::map<Key,int>;
    void contract(const std::vector<I>& d,V* out) {
        const int q=s.q(), L=q+1, no=out?m.obs.size():0;
        std::vector<Stage> stages(n);
        I last(n); std::iota(last.begin(),last.end(),0);
        auto place=[&](const I& a)->Stage& {
            int end=0;
            for(int i:a) if(d[i].size()>1) end=std::max(end,i);
            for(int i:a) last[i]=std::max(last[i],end);
            return stages[end];
        };
        for(int j:m.diag) place(scope(m.hs[j])).diag.push_back(j);
        for(int k=0;k<q;k++) {
            int l=s.word[k]; I a=support[l];
            if(out && (k==0 || k==q-1)) for(auto& o:m.obs) {
                int g=o.g1[l]; if(g<0) continue;
                for(int j:o.groups[g].strs) {
                    I b=scope(m.os[j]); a.insert(a.end(),b.begin(),b.end());
                }
            }
            place(a).hops.push_back(k);
        }
        I done(m.cons.size());
        for(int h=0;h<(int)m.cons.size();h++) for(int j:m.cons[h]) {
            auto& stage=place(scope(m.cs[j]));
            stage.charge.emplace_back(h,j);
            done[h]=std::max(done[h],int(&stage-stages.data()));
        }
        for(int h=0;h<no;h++) for(int j:m.obs[h].diag)
            place(scope(m.os[j])).obs.emplace_back(h,j);
        // Half-integer charges only here. Other sectors use direct replay.
        auto twice=[](double x){
            if(!(std::abs(x)<1e8) || 2*x!=std::round(2*x)) throw Limit{};
            return int(2*x);
        };
        I target;
        for(int h=0;h<(int)m.cons.size();h++) target.push_back(twice(m.consval(h,m.root0.data())));
        if(m.canonical) target.push_back(m.nferm(m.root0.data()));
        I start(n+target.size());
        for(int i=0;i<n;i++) if(d[i].size()==1) start[i]=d[i][0];
        Index prev; prev[{start,Profile(q)}]=0;
        std::vector<std::vector<Node>> layers(n+1);
        layers[0].resize(1);
        Node& init=layers[0][0]; init.logw=0;
        if(out) {init.moments.resize(3+size_t(no)*(L+2)); init.moments[0]=(q%2?-1.:1.);}
        long budget=cap;
        size_t bytes=0;
        for(int i=0;i<n;i++) {
            auto& stage=stages[i]; Index next;
            for(auto& entry:prev) for(int x:d[i]) {
                if(--budget<0) throw Limit{};
                ++arcs;
                Key key=entry.first; I& z=key.first; z[i]=x;
                Node& old=layers[i][entry.second];
                C v=old.moments;
                if(m.canonical && m.comps[i].kind=='F') z.back()+=x;
                for(auto [h,j]:stage.charge) {
                    int& a=z[n+h]; if(std::abs(a)>1000000000) throw Limit{};
                    a+=twice(m.diagval(m.cs[j],z.data()));
                }
                bool mismatch=false;
                for(auto [h,j]:stage.charge)
                    if(done[h]==i && z[n+h]!=target[h]) mismatch=true;
                if(mismatch) continue;
                if(i==n-1 && !std::equal(target.begin(),target.end(),z.begin()+n)) continue;
                double la=0; cplx phase=1;
                for(int k:stage.hops) {
                    int l=s.word[k]; I y=z;
                    for(int j:support[l]) y[j]=m.norm(j,z[j]+(s.st(k)[j]-s.root[j]));
                    cplx a=m.amp(l,y.data()); double mag=std::abs(a);
                    if(mag<1e-14) {la=-INFINITY;break;}
                    if(out && (k==0 || k==q-1)) {
                        for(int j=0;j<n;j++) y[j]=m.norm(j,z[j]+(s.st(k)[j]-s.root[j]));
                        for(int h=0;h<no;h++) {
                            auto& o=m.obs[h]; int g=o.g1[l]; if(g<0) continue;
                            cplx b=v[0]*m.obs_group(o.groups[g],y.data())/a;
                            if(!k) v[3+no*L+2*h]+=b;
                            if(k==q-1) v[4+no*L+2*h]+=b;
                        }
                    }
                    la+=std::log(mag); phase*=a/mag;
                }
                if(la==-INFINITY) continue;
                double e=0;
                if(!stage.diag.empty() || !stage.obs.empty()) {
                    I y=z;
                    for(int k=0;k<L;k++) {
                        for(int j:stage.diag) {
                            double u=m.diagval(m.hs[j],y.data());
                            if(!std::isfinite(u)) die("nonfinite energy");
                            if(!k) e+=u;
                            else key.second[k-1]+=(long double)u-m.diagval(m.hs[j],z.data());
                        }
                        for(auto [h,j]:stage.obs) v[3+h*L+k]+=v[0]*m.act(m.os[j],y.data());
                        // Only read components in assigned factors. Other bosons
                        // may have forgotten roots, so never index them here.
                        if(k<q) m.apply(s.word[k],y.data());
                    }
                }
                if(out) {
                    v[2]+=2*e*v[1]+e*e*v[0]; v[1]+=e*v[0];
                    for(auto& a:v) a*=phase;
                }
                for(int j=0;j<=i;j++) if(last[j]<=i && d[j].size()>1) z[j]=0;
                auto [it,fresh]=next.emplace(std::move(key),int(next.size()));
                if(fresh) {
                    bytes+=192+sizeof(cplx)*v.size()+sizeof(int)*start.size()+sizeof(long double)*q;
                    if(bytes>128*1024*1024) throw Limit{};
                    layers[i+1].emplace_back();
                }
                Node& node=layers[i+1][it->second];
                double w=old.logw+la-s.beta*e;
                node.add(w,v);
                if(!out) node.in.push_back({entry.second,x,w});
            }
            prev.swap(next);
        }
        if(prev.empty()) die("empty conditional root support");
        profiles+=prev.size();
        Node total; std::vector<Edge> ends;
        for(auto& entry:prev) {
            V e(L); std::copy(entry.first.second.begin(),entry.first.second.end(),e.begin()+1);
            Node& a=layers[n][entry.second];
            double f=log_dd(e.data(),L,s.beta,s.OW);
            C v=a.moments;
            if(out) {
                double r=q?-std::exp(log_dd(e.data(),q,s.beta,s.OW)-f):0;
                double t=q>1?std::exp(log_dd(e.data(),q-1,s.beta,s.OW)-f):0;
                C u(meas.size()); u[0]=v[0].real(); u[1]=v[0].imag();
                u[2]=v[1]+r*v[0]; u[3]=v[2]+2*r*v[1]+(t+(q?e[q-1]*r:0))*v[0];
                u[4]=double(q)*v[0]; u[5]=v[1];
                for(int l:s.word) u[meas.i_tag0+m.labels[l].tag]-=v[0]/s.beta;
                std::map<double,double> omega;
                for(int k=0;k<L;k++) {
                    double h=e[k];
                    if(!omega.count(h)) {
                        e.push_back(h); omega[h]=std::exp(log_dd(e.data(),L+1,s.beta,s.OW)-f)/s.beta; e.pop_back();
                    }
                    u[5]+=omega[h]*h*v[0];
                    for(int j=0;j<no;j++) {
                        int b=meas.i_obs0+2*j;
                        u[b]+=omega[h]*v[3+j*L+k];
                        if(!k) u[b+1]=v[3+j*L];
                    }
                }
                if(q) for(int j=0;j<no;j++) {
                    int b=meas.i_obs0+2*j;
                    // First and last removed energies agree by closure.
                    u[b+1]+=r*v[3+no*L+2*j];
                    u[b]+=.5*r*(v[3+no*L+2*j]+v[4+no*L+2*j]);
                }
                v.swap(u);
            }
            total.add(a.logw+f,v);
            if(!out) ends.push_back({entry.second,0,a.logw+f});
        }
        if(out) {
            out->clear(); for(auto u:total.moments) out->push_back(u.real());
        } else {
            auto draw=[&](const std::vector<Edge>& a) {
                double mx=-INFINITY,sum=0;
                for(auto b:a) mx=std::max(mx,b.logw);
                for(auto b:a) sum+=std::exp(b.logw-mx);
                double r=s.U()*sum;
                for(auto b:a) if((r-=std::exp(b.logw-mx))<0) return b;
                return a.back();
            };
            int p=draw(ends).from; I z(n);
            for(int i=n;i>0;i--) {
                auto b=draw(layers[i][p].in); z[i-1]=b.x; p=b.from;
            }
            install(z);
        }
    }
    void install(const I& z) {
        if(!m.same_sector(z.data())) die("conditional sector mismatch");
        if(s.root!=z) {s.root=z; s.full_rebuild(); ++changed;}
    }
    bool direct(const std::vector<I>& d,V* out) {
        int count=1;
        for(auto& a:d) {
            if(a.empty()) die("empty domain");
            if(a.size()>size_t(cap/count)) return false;
            count*=a.size();
        }
        ++replay;
        prepare();
        auto& a=*copy; a.word=s.word;
        double mass=-INFINITY; I selected; V v;
        if(out) out->assign(meas.size(),0);
        for(int j=0;j<count;j++) {
            int u=j;
            for(int i=0;i<n;i++) { a.root[i]=d[i][u%d[i].size()]; u/=d[i].size(); }
            if(!m.same_sector(a.root.data()) || !a.trace(a.root,a.word,a.S,a.En,a.A)) continue;
            a.full_rebuild();
            double p=mix(mass,a.logW);
            if(out) {
                meter->measure(v);
                for(int i=0;i<meas.size();i++) (*out)[i]=(1-p)*(*out)[i]+p*v[i];
            } else if(s.U()<p) selected=a.root;
        }
        if(mass==-INFINITY) die("no compatible roots");
        if(!out) install(selected);
        return true;
    }
    bool run(bool subset,V* out=nullptr) {
        if(!s.closed) return false;
        auto d=domains();
        if(subset && spectators) independent(d,out!=nullptr);
        else if(subset) block(d);
        bool general=out && meas.i_corr0!=meas.size();
        if(out) for(auto& o:m.obs) if(!o.single) general=true;
        try {
            if(general) throw Limit{};
            contract(d,out);
        } catch(Limit&) {
            if(!direct(d,out)) {++skipped;return false;}
        }
        if(out) ++averages; else if(subset) ++local; else ++global;
        return true;
    }
    // Capture full measurement layout even on thinned correlation sweeps.
    void prepare() {
        if(!copy) {
            copy.reset(new Sampler(m,s.beta,0)); copy->use_dds=false;
            meter.reset(new Measure(m,*copy));
            meter->corr=meas.corr; meter->taus=meas.taus;
            meter->sus=meas.sus; meter->fid=meas.fid; meter->setup();
        }
    }
    void report() const {
        printf("# roots global %ld block %ld changed %ld averages %ld skipped %ld arcs %ld profiles %ld replay %ld\n",
            global,local,changed,averages,skipped,arcs,profiles,replay);
    }
};
