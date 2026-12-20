#pragma once
#include "sampler.hpp"
#include <set>
#include <memory>

// Block Gibbs on a temporary continuous-time extension of a PMR word.
// Every candidate and every relevant exterior event comes from Model.
struct Trajectory {
    using V=std::vector<int>;
    using Row=std::vector<double>;
    struct Edge { int i,j,t; double w; };
    struct Matrix { std::vector<Edge> edges; Row virtual_rate; };
    struct Event { double time; int t; };
    struct Block {
        V site,diag,kind,markov;
        std::vector<V> alternatives;
        std::map<V,Matrix> cache;
        int d=1;
    };
    const Model& m;
    Sampler& s;
    std::vector<Block> blocks;
    double slack;
    long calls=0,orders=0,roots=0,jumps=0,grids=0,skips=0,draws=0;
    int largest=0;
    static bool depends(const CStr& op,const V& inside) {
        for(auto& e:op.ops) if(inside[e.c]) return true;
        for(int j:op.jw) if(inside[j]) return true;
        return false;
    }
    int dimension(const V& v,int limit) const {
        int d=1;
        for(int j:v) {
            int f=m.comps[j].nval();
            if(d>limit/f) return limit+1;
            d*=f;
        }
        return d;
    }
    // Maximal admissible supports among singles and overlapping pairs.
    Trajectory(Sampler& a,int cap,double extra):m(a.m),s(a),slack(extra) {
        if(cap<2 || cap>128 || !(extra>0) || !std::isfinite(extra)
           || !(s.beta>0) || !std::isfinite(s.beta)) die("invalid trajectory parameters");
        std::set<V> seeds,menu;
        for(auto& l:m.labels) {
            V v;
            for(auto p:l.disp) v.push_back(p.first);
            if(dimension(v,cap)<=cap) seeds.insert(v);
        }
        for(auto& x:seeds) {
            bool extended=false;
            for(auto& y:seeds) {
                V v;
                std::set_union(x.begin(),x.end(),y.begin(),y.end(),std::back_inserter(v));
                if(v.size()==x.size()+y.size() || v.size()<=x.size() || dimension(v,cap)>cap) continue;
                menu.insert(v);
                extended=true;
            }
            if(!extended) menu.insert(x);
        }
        if(menu.empty()) die("no trajectory support fits cap");
        for(auto& v:menu) {
            bool contained=false;
            for(auto& y:menu) if(y.size()>v.size() && std::includes(y.begin(),y.end(),v.begin(),v.end())) { contained=true; break; }
            if(contained) continue;
            Block b;
            b.site=v; b.d=dimension(v,cap);
            largest=std::max(largest,b.d);
            V inside(m.nc),env(m.nc);
            for(int j:v) inside[j]=1;
            auto mark=[&](const CStr& op) {
                for(auto& e:op.ops) env[e.c]=1;
                for(int j:op.jw) env[j]=1;
            };
            for(int i:m.diag) if(depends(m.hs[i],inside)) { mark(m.hs[i]); b.diag.push_back(i); }
            std::map<Disp,V> cls;
            for(int t=0;t<(int)m.labels.size();++t) {
                Disp outside;
                for(auto p:m.labels[t].disp) if(!inside[p.first]) outside.push_back(p);
                cls[outside].push_back(t);
            }
            b.alternatives.push_back(cls[Disp{}]);
            b.kind.resize(m.labels.size());
            // 0 means an internal hop, -1 an unchanged scalar boundary.
            for(auto& c:cls) {
                bool relevant=c.second.size()>1;
                for(int t:c.second) {
                    for(auto p:m.labels[t].disp) if(inside[p.first]) relevant=true;
                    for(int j:m.labels[t].strs) if(depends(m.hs[j],inside)) relevant=true;
                }
                int kind=c.first.empty()?0:(relevant?int(b.alternatives.size()):-1);
                if(kind>0) b.alternatives.push_back(c.second);
                for(int t:c.second) {
                    b.kind[t]=kind;
                    if(kind>=0) for(int j:m.labels[t].strs) mark(m.hs[j]);
                }
            }
            for(int j=0;j<m.nc;++j) if(env[j]&&!inside[j]) b.markov.push_back(j);
            blocks.push_back(std::move(b));
        }
    }
    int encode(const Block& b,const V& z) const {
        int h=0;
        for(int c:b.site) h=h*m.comps[c].nval()+z[c];
        return h;
    }
    void decode(const Block& b,int h,V& z) const {
        for(auto i=b.site.rbegin();i!=b.site.rend();++i) {
            int n=m.comps[*i].nval();
            z[*i]=h%n; h/=n;
        }
    }
    const Matrix* matrix(Block& b,const V& outside,int kind) {
        V key{kind};
        for(int j:b.markov) key.push_back(outside[j]);
        auto it=b.cache.find(key);
        if(it!=b.cache.end()) return &it->second;
        Matrix M;
        V z=outside,y;
        for(int h=0;h<b.d;++h) {
            decode(b,h,z);
            if(!kind) {
                double energy=0;
                for(int i:b.diag) energy+=m.diagval(m.hs[i],z.data());
                M.virtual_rate.push_back(energy);
            }
            for(int t:b.alternatives[kind]) {
                double w=std::abs(m.amp(t,z.data()));
                if(w<1e-14) continue;
                y=z; m.apply(t,y.data());
                if(!m.in_domain(y.data())) die("invalid trajectory hop");
                M.edges.push_back({h,encode(b,y),t,w});
            }
        }
        if(!kind) {
            double hi=*std::max_element(M.virtual_rate.begin(),M.virtual_rate.end());
            for(int h=0;h<b.d;++h) {
                double w=M.virtual_rate[h]=(hi-M.virtual_rate[h])+slack;
                M.edges.push_back({h,h,-1,w});
            }
        }
        return &b.cache.emplace(std::move(key),std::move(M)).first->second;
    }
    // Independent exponentials conditioned on their sum. The slowest
    // exponential is the pivot. All rates share the same exponential tilt.
    std::vector<Event> lift() {
        int q=s.q();
        if(!q) return {};
        int h=std::min_element(s.En.begin(),s.En.end())-s.En.begin();
        Row rate(q+1),dt(q+1);
        double lo=0,hi=(q+1.)/s.beta;
        for(int k=0;k<48;++k) {
            double a=(lo+hi)*.5,mean=0;
            for(double e:s.En) mean+=1/((e-s.En[h])+a);
            if(mean>s.beta) lo=a; else hi=a;
        }
        for(int i=0;i<=q;++i) rate[i]=(s.En[i]-s.En[h])+hi;
        std::exponential_distribution<double> exp(1);
        for(;;) {
            ++draws;
            double left=s.beta;
            for(int i=0;i<=q && left>0;++i) if(i!=h) left-=dt[i]=exp(s.rng)/rate[i];
            if(left>0 && exp(s.rng)>=rate[h]*left) { dt[h]=left; break; }
        }
        std::vector<Event> path;
        double t=0;
        for(int i=0;i<q;++i) path.push_back({t+=dt[i],s.word[i]});
        return path;
    }
    static void normalize(double* f,int n) {
        double mx=*std::max_element(f,f+n);
        if(!(mx>0) || !std::isfinite(mx)) die("trajectory transfer out of range");
        double inv=1/mx;
        for(int i=0;i<n;++i) f[i]*=inv;
    }
    int draw(const Row& weights) {
        double total=0;
        for(double v:weights) total+=v;
        if(!(total>0) || !std::isfinite(total)) die("trajectory conditional out of range");
        double x=total*s.U();
        int last=-1;
        for(int i=0;i<(int)weights.size();++i) if(weights[i]>0) {
            if(x<weights[i]) return i;
            x-=weights[i]; last=i;
        }
        return last;
    }
    void update(Block& b,V& root,std::vector<Event>& path) {
        ++calls;
        if(b.cache.size()>256) b.cache.clear(); // pointers live for just this update
        std::vector<Event> keep;
        std::vector<const Matrix*> mat;
        Row time;
        V z=root;
        double prev=0;
        std::exponential_distribution<double> exp(1);
        const Matrix* A=matrix(b,z,0);
        for(size_t j=0;j<=path.size();++j) {
            double end=j==path.size()?s.beta:path[j].time;
            double rate=A->virtual_rate[encode(b,z)];
            if(!(rate>0) || !std::isfinite(rate)) die("invalid virtual rate");
            for(double t=prev;;) {
                double next=t+exp(s.rng)/rate;
                if(next>=end) break;
                if(!(next>t)) die("virtual event below time resolution");
                t=next;
                mat.push_back(A); time.push_back(t);
            }
            if(j==path.size()) break;
            int t=path[j].t, kind=b.kind[t];
            if(kind<0) keep.push_back(path[j]);
            else { mat.push_back(kind?matrix(b,z,kind):A); time.push_back(end); }
            m.apply(t,z.data());
            if(kind) A=matrix(b,z,0);
            prev=end;
        }
        if(z!=root) die("trajectory input not closed");
        int d=b.d;
        grids+=mat.size();
        Row f(d*d),g(d*d);
        for(int j=0;j<d;++j) {
            decode(b,j,z);
            if(m.same_sector(z.data())) f[j*d+j]=1;
        }
        // Matrix product with destination-major layout. Keep only the
        // root trace, then replay one source to sample the full trajectory.
        for(auto M:mat) {
            std::fill(g.begin(),g.end(),0);
            for(auto& e:M->edges) {
                auto out=g.data()+e.j*d;
                auto in=f.data()+e.i*d;
                for(int j=0;j<d;++j) out[j]+=in[j]*e.w;
            }
            normalize(g.data(),d*d); f.swap(g);
        }
        Row w(d);
        for(int j=0;j<d;++j) w[j]=f[j*d+j];
        int h=draw(w),x=h;
        Row table((mat.size()+1)*d);
        table[h]=1;
        for(size_t k=0;k<mat.size();++k) {
            auto row=table.data()+k*d;
            for(auto& e:mat[k]->edges) row[d+e.j]+=row[e.i]*e.w;
            normalize(row+d,d);
        }
        std::vector<Event> newly;
        std::vector<const Edge*> choices;
        for(size_t k=mat.size();k--;) {
            choices.clear(); w.clear();
            for(auto& e:mat[k]->edges) if(e.j==x) {
                choices.push_back(&e); w.push_back(table[k*d+e.i]*e.w);
            }
            auto edge=choices[draw(w)];
            if(edge->t>=0) newly.push_back({time[k],edge->t});
            x=edge->i;
        }
        if(x!=h) die("trajectory traceback failed");
        roots+=h!=encode(b,root);
        decode(b,h,root);
        int delta=int(keep.size()+newly.size())-int(path.size());
        orders+=delta!=0; jumps+=std::abs(delta);
        path.clear();
        std::merge(keep.begin(),keep.end(),newly.rbegin(),newly.rend(),std::back_inserter(path),
                   [](Event a,Event b){return a.time<b.time;});
    }
    void run(int count) {
        if(!s.closed) { ++skips; return; }
        auto path=lift();
        V root=s.root;
        for(int i=0;i<count;++i) update(blocks[s.Ri(blocks.size())],root,path);
        install(root,path);
    }
    void install(V& root,const std::vector<Event>& path) {
        s.root.swap(root);
        s.word.clear();
        for(auto e:path) s.word.push_back(e.t);
        if(!s.trace(s.root,s.word,s.S,s.En,s.A) || !s.closed_of(s.S,s.q())
            || !m.same_sector(s.root.data())) die("invalid trajectory output");
        s.dft=0; s.kstale=s.dstale=true; s.refresh_kernel();
        if(!s.use_opitz && !s.use_dds) s.kstale=false;
        s.qmax=std::max(s.qmax,long(s.q()));
    }
    void report() const {
        printf("# path blocks %zu largest %d calls %ld roots %ld orders %ld jumps %ld grids %ld skipped %ld lifts %ld\n",
           blocks.size(),largest,calls,roots,orders,jumps,grids,skips,draws);
    }
};

// Equal Hamiltonians, geometrically spaced inverse temperatures. Auxiliary
// histories remain timed between rounds. Only slot zero returns to PMR.
struct PathLadder {
    using V=Trajectory::V;
    using Path=std::vector<Trajectory::Event>;
    std::vector<std::unique_ptr<Sampler>> samplers;
    std::vector<std::unique_ptr<Trajectory>> owned;
    std::vector<Trajectory*> updates;
    std::vector<Path> paths;
    std::vector<V> roots;
    std::vector<double> action;
    V id;
    std::vector<long> success;
    long rounds=0,returns=0;
    bool far=false;
    PathLadder(Trajectory& target,int n,double hot,int cap,unsigned long seed) {
        if(n<2 || n>512 || !(hot>0 && hot<target.s.beta)) die("invalid path temperature ladder");
        updates.push_back(&target);
        paths.resize(n); roots.resize(n,target.m.root0); action.resize(n); success.resize(n-1);
        id.push_back(0);
        for(int i=1;i<n;++i) {
            double beta=target.s.beta*std::pow(hot/target.s.beta,double(i)/(n-1));
            samplers.emplace_back(new Sampler(target.m,beta,seed+0xCAFE00UL+i));
            owned.emplace_back(new Trajectory(*samplers.back(),cap,target.slack));
            updates.push_back(owned.back().get());
            id.push_back(i);
        }
    }
    double mean_energy(int i) const {
        const auto& u=*updates[i];
        V z=roots[i];
        double t=0,e=0;
        for(auto a:paths[i]) {
            e+=(a.time-t)*u.m.E(z.data());
            u.m.apply(a.t,z.data());
            t=a.time;
        }
        if(z!=roots[i]) die("open path in ladder");
        return (e+(u.s.beta-t)*u.m.E(z.data()))/u.s.beta;
    }
    void step(int count,int repetitions) {
        auto& target=*updates.front();
        if(!target.s.closed) { ++target.skips; return; }
        paths[0]=target.lift(); roots[0]=target.s.root;
        int n=paths.size();
        for(int rep=0;rep<repetitions;++rep) {
            ++rounds;
            for(int i=0;i<n;++i) {
                auto& u=*updates[i];
                for(int j=0;j<count;++j) u.update(u.blocks[u.s.Ri(u.blocks.size())],roots[i],paths[i]);
                action[i]=mean_energy(i);
            }
            for(int p=0;p<2;++p) for(int i=p;i<n-1;i+=2) {
                double b=updates[i]->s.beta,c=updates[i+1]->s.beta;
                double lr=(double(paths[i+1].size())-double(paths[i].size()))*std::log(b/c)
                          +(b-c)*(action[i]-action[i+1]);
                if(std::log(target.s.U())<lr) {
                    ++success[i];
                    paths[i].swap(paths[i+1]); roots[i].swap(roots[i+1]);
                    for(auto& a:paths[i]) a.time*=b/c;
                    for(auto& a:paths[i+1]) a.time*=c/b;
                    std::swap(action[i],action[i+1]); std::swap(id[i],id[i+1]);
                    if(id.back()==0) far=true;
                    if(far && id.front()==0) { ++returns; far=false; }
                }
            }
        }
        target.install(roots.front(),paths.front());
    }
    void report() const {
        printf("# timed rounds %ld trips %ld swaps",rounds,returns);
        for(long a:success) printf(" %ld",a);
        printf("\n");
    }
};
