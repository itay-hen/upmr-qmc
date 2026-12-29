#pragma once
#include "sampler.hpp"
#include <memory>

// Optional kernels on closed words. All proposal failures are self loops.
struct Mixing {
    using Vec = std::vector<int>;
    Sampler& s;
    int width=0, budget=4096;
    bool split_join=false, composite=false, weighted=false, euler=false;
    struct Counter {
        long attempts=0, changes=0, caps=0;
        void report(const char* name) const {
            printf("# mix %s %ld %ld %ld\n",name,attempts,changes,caps);
        }
    } br, co, wr, eu, sj;
    explicit Mixing(Sampler& a):s(a) {}

    static double score(Sampler& a,const Vec& r,const Vec& w) {
        Vec states;
        std::vector<double> en;
        std::vector<cplx> amp;
        if (!a.m.same_sector(r.data()) || !a.trace(r,w,states,en,amp)
            || !a.closed_of(states,w.size())) return -INFINITY;
        double la; cplx ph;
        a.amp_sums(amp,la,ph);
        return a.logW_of(la,a.logG_opitz(en),w.size(),true,0);
    }
    static void rebuild(Sampler& a) {
        a.full_rebuild();
        a.qmax=std::max(a.qmax,long(a.q()));
    }
    void replace(const Vec& w, Counter& c) {
        if (w==s.word) return;
        s.word=w;
        rebuild(s);
        ++c.changes;
    }
    void accept(const Vec& w,double ratio,Counter& c) {
        if (w==s.word) return;
        double lw=score(s,s.root,w);
        if (std::log(s.U()) < lw-s.logW+ratio) replace(w,c);
    }

    // A cap aborts the entire draw. The DFS order and workload depend only
    // on the frozen exterior. Never sample a truncated conditional.
    void bridge() {
        ++br.attempts;
        if (s.q()<width) return;
        int j=s.Ri(s.q()-width+1), left=budget;
        Vec w=s.word, best;
        double high=-INFINITY;
        std::function<void(int,const int*)> visit=[&](int k,const int* z) {
            if (k==width) {
                if (!std::equal(z,z+s.nc,s.st(j+width))) return;
                double lw=score(s,s.root,w);
                double race=lw-std::log(-std::log(s.U()));
                if (race>high) { high=race; best=w; }
                return;
            }
            for (int t=0;t<(int)s.m.labels.size();++t) {
                if (--left<0) return;
                if (std::abs(s.m.amp(t,z))==0.0) continue;
                Vec y(z,z+s.nc);
                s.m.apply(t,y.data());
                w[j+k]=t;
                visit(k+1,y.data());
                if (left<0) return;
            }
        };
        visit(0,s.st(j));
        if (left<0) ++br.caps;
        else if (!best.empty()) replace(best,br);
    }
    // Reverse the two auxiliary edits in reverse order. Their path
    // probability ratios multiply, even for an unsupported intermediate.
    void twice() {
        ++co.attempts;
        Vec mid,w;
        int j,r,l;
        double a,b;
        if (s.draw_subcycle(s.word,mid,j,r,l,a) &&
            s.draw_subcycle(mid,w,j,r,l,b)) accept(w,a+b,co);
    }

    // Blocks may overlap (--groups relations), so test membership in g itself.
    Vec members(int g) const {
        Vec in(s.m.labels.size());
        for (int t:s.groups[g]) in[t]=1;
        return in;
    }
    // Replay has a unique decomposition because group and outside labels
    // are disjoint. The residual count multiplies the score of each pool.
    double interleave(int g,const Vec& outside,int k,Vec& w,bool replay) {
        Vec z=s.root,in=members(g);
        int i=0,n=outside.size(),p=0;
        double lp=0;
        while (k || i<n) {
            Vec labels;
            std::vector<double> weights;
            double total=0;
            auto offer=[&](int t,double rate) {
                double v=std::abs(s.m.amp(t,z.data()));
                if (v==0.0) return;
                labels.push_back(t);
                weights.push_back(rate*v);
                total+=weights.back();
            };
            if (i<n) offer(outside[i],n-i);
            if (k) for (int t:s.groups[g]) offer(t,double(k)/s.groups[g].size());
            if (!total) return -INFINITY;
            int h;
            if (replay) {
                h=std::find(labels.begin(),labels.end(),w.at(p))-labels.begin();
                if (h==(int)labels.size()) return -INFINITY;
            } else {
                h=std::discrete_distribution<int>(weights.begin(),weights.end())(s.rng);
                w.push_back(labels[h]);
            }
            lp+=std::log(weights[h]/total);
            int t=labels[h];
            if (in[t]) --k;
            else ++i;
            s.m.apply(t,z.data());
            ++p;
        }
        return z==s.root ? lp : -INFINITY;
    }
    void refresh() {
        ++wr.attempts;
        if (s.groups.empty()) return;
        int g=s.Ri(s.groups.size()),k=0;
        Vec outside,w,in=members(g);
        for (int t:s.word) {
            if (in[t]) ++k;
            else outside.push_back(t);
        }
        int next=k+s.Ri(5)-2;
        if (next<0) return;
        double lp=interleave(g,outside,next,w,false);
        if (std::isfinite(lp) && w!=s.word)
            accept(w,interleave(g,outside,k,s.word,true)-lp,wr);
    }

    // Wilson on the directed occurrence graph gives a uniform in-tree
    // (each nonroot vertex contributes one fixed outdegree denominator).
    // BEST last exits then give uniform edge-distinguished rooted tours.
    void tour() {
        ++eu.attempts;
        int q=s.q();
        if (q<2) return;
        std::map<Vec,int> ids;
        Vec v;
        for (int i=0;i<=q;++i)
            v.push_back(ids.emplace(Vec(s.st(i),s.st(i)+s.nc),ids.size()).first->second);
        int n=ids.size();
        std::vector<Vec> out(n);
        for (int i=0;i<q;++i) out[v[i]].push_back(i);
        Vec tree(n),last(n,-1),idx(n);
        tree[0]=1;
        for (int a=1;a<n;++a) {
            int x=a;
            while (!tree[x]) {
                last[x]=out[x][s.Ri(out[x].size())];
                x=v[last[x]+1];
            }
            x=a;
            while (!tree[x]) { tree[x]=1; x=v[last[x]+1]; }
        }
        for (int x=0;x<n;++x) {
            auto& o=out[x];
            if (x) std::iter_swap(std::find(o.begin(),o.end(),last[x]),o.end()-1);
            std::shuffle(o.begin(),o.end()-(x!=0),s.rng);
        }
        Vec w;
        int x=0;
        for (int i=0;i<q;++i) {
            int edge=out[x].at(idx[x]++);
            w.push_back(s.word[edge]);
            x=v[edge+1];
        }
        replace(w,eu);
    }
    // Appendix B. The split window and its inverse join have the
    // same number of positions. Retain the marked intermediate label.
    void triangle() {
        ++sj.attempts;
        const int q=s.q();
        const bool split=s.U()<0.5;
        if(q<(split?2:3)) return;
        const int j=s.Ri(split?q:q-1);
        const auto& m=s.m;
        auto compose=[&](int a,int b) {
            auto it=m.lab_of.find(m.dadd(m.labels[a].disp,m.labels[b].disp));
            return it==m.lab_of.end() ? -1 : it->second;
        };
        int t=split?s.word[j]:compose(s.word[j],s.word[j+1]);
        if(t<0) return;
        const int* z=s.st(j);
        struct Pair {int a,b; double mass;};
        std::vector<Pair> pairs;
        double sum=0;
        for(int a=0;a<int(m.labels.size());++a) {
            int b=compose(m.labels[a].inv,t);
            if(b<0) continue;
            Vec mid(z,z+s.nc);
            m.apply(a,mid.data());
            if(!m.in_domain(mid.data())) continue;
            double mass=std::abs(m.amp(a,z))*std::abs(m.amp(b,mid.data()));
            if(!std::isfinite(sum+mass)) die("nonfinite split proposal mass");
            if(mass>0) { pairs.push_back({a,b,mass}); sum+=mass; }
        }
        if(pairs.empty()) return;
        Vec w=s.word;
        if(split) {
            double u=s.U()*sum;
            auto e=pairs.back();
            for(auto p:pairs) if((u-=p.mass)<0) { e=p; break; }
            w[j]=e.a; w.insert(w.begin()+j+1,e.b);
            accept(w,std::log(sum)-std::log(e.mass),sj);
        } else {
            for(auto p:pairs) if(p.a==w[j] && p.b==w[j+1]) {
                w[j]=t; w.erase(w.begin()+j+1);
                accept(w,std::log(p.mass)-std::log(sum),sj);
                return;
            }
        }
    }
    void step() {
        if (!s.closed) return;
        if (split_join) triangle();
        if (width) bridge();
        if (composite) twice();
        if (weighted) refresh();
        if (euler) tour();
    }
    void report() const {
        if (split_join) sj.report("split_join");
        if (width) br.report("bridge");
        if (composite) co.report("composite");
        if (weighted) wr.report("weighted");
        if (euler) eu.report("euler");
    }
};

// Target is slot zero. Other slots evolve at fixed parameters. Exchange
// only closed configurations and keep each model and RNG at its own slot.
struct Ladder {
    std::vector<std::unique_ptr<Model>> models;
    std::vector<std::unique_ptr<Sampler>> owned;
    std::vector<Sampler*> slots;
    std::vector<Mixing::Counter> stats;
    std::vector<int> id;
    long returns=0;
    bool reached=false;
    explicit Ladder(Sampler& s):slots{&s},id{0} {}
    void load(const std::string& file,unsigned long seed) {
        std::ifstream in(file);
        if (!in) die("missing ladder file");
        Sampler& target=*slots[0];
        const Model& m=target.m;
        std::string line;
        while (std::getline(in,line)) {
            std::istringstream row(line);
            std::string path,extra;
            double beta;
            if (!(row>>beta>>path) || !(beta>0) || !std::isfinite(beta) || row>>extra)
                die("ladder rows require positive beta and spec path");
            models.emplace_back(new Model);
            Model& a=*models.back();
            a.load_spec(path); a.finalize();
            if (a.nc!=m.nc || a.labels.size()!=m.labels.size()) die("incompatible ladder size");
            for (int i=0;i<m.nc;i++)
                if (m.comps[i].kind!=a.comps[i].kind || m.comps[i].nval()!=a.comps[i].nval())
                    die("incompatible ladder components");
            for (int i=0;i<(int)m.labels.size();i++)
                if (m.labels[i].disp!=a.labels[i].disp) die("incompatible ladder label order");
            owned.emplace_back(new Sampler(a,beta,seed+slots.size()));
            Sampler& b=*owned.back();
            if (a.selftest(b.rng,500,nullptr)) die("ladder Hermiticity check failed");
            b.mv=target.mv;
            b.templ=target.templ; b.tinv=target.tinv;
            b.supported_worm=target.supported_worm;
            b.lkap=target.lkap; b.mu=target.mu; b.lmu=target.lmu;
            b.use_dds=target.use_dds; b.use_opitz=target.use_opitz;
            b.groups=target.groups; b.group_of=target.group_of;
            b.gnull=target.gnull; b.gexact=target.gexact; b.in_group=target.in_group;
            b.cref=target.cref; b.refresh_mode=target.refresh_mode; b.local_refresh=target.local_refresh;
            b.make_menu(); b.full_rebuild();
            id.push_back(slots.size()); slots.push_back(&b);
            stats.emplace_back();
        }
        if (owned.empty()) die("empty ladder");
    }
    void exchange(int i) {
        Sampler& a=*slots[i];
        Sampler& b=*slots[i+1];
        if (!a.closed || !b.closed) { ++stats[i].caps; return; }
        ++stats[i].attempts;
        double lr=Mixing::score(a,b.root,b.word)+Mixing::score(b,a.root,a.word)-a.logW-b.logW;
        if (std::log(a.U())<lr) {
            a.root.swap(b.root); a.word.swap(b.word);
            Mixing::rebuild(a); Mixing::rebuild(b);
            std::swap(id[i],id[i+1]);
            ++stats[i].changes;
            if (!id.back()) reached=true;
            if (reached && !id.front()) { ++returns; reached=false; }
        }
    }
    void step(int n) {
        for (auto& a:owned) for (int k=0;k<n;++k) a->step();
        for (int p=0;p<2;++p)
            for (int i=p;i<(int)stats.size();i+=2) exchange(i);
    }
    void report() const {
        for (int i=0;i<(int)stats.size();++i)
            stats[i].report(("swap"+std::to_string(i)).c_str());
        if (!stats.empty()) printf("# target_roundtrips %ld\n",returns);
    }
};
