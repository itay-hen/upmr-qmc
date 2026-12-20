#pragma once
#include "mixing.hpp"
#include <set>

// Closed absolute-weight heat bath on a quotient of the displacement group.
// See subgroup/README.md for the normalization, tail bound and traceback.
struct SubgroupHB {
    using V=std::vector<int>;
    using Group=std::vector<Disp>;
    using Real=long double;
    using Row=std::vector<Real>;
    Sampler& s;
    const Model& m;
    int cap;
    std::vector<Group> groups;
    long calls=0, changed=0, roots=0, orders=0, jumps=0, open=0, layers=0;
    int largest=0;

    // Finite boson cutoffs use a cyclic embedding for projection only.
    // Model::amp and apply still enforce physical (nonwrapping) hops.
    Disp add(const Disp& a,const Disp& b,int sign=1) const {
        std::map<int,int> t;
        for (auto p:a) t[p.first]+=p.second;
        for (auto p:b) t[p.first]+=sign*p.second;
        Disp d;
        for (auto p:t) {
            int n=m.comps[p.first].nval();
            int u=(p.second%n+n)%n;
            if (u) d.push_back({p.first,u});
        }
        return d;
    }
    Group generate(const Group& gens) const {
        Group g(1);
        std::set<Disp> seen{Disp{}};
        for (size_t i=0;i<g.size();++i) for (auto& v:gens) {
            Disp y=add(g[i],v);
            if (seen.insert(y).second) {
                if ((int)g.size()>=cap) return {};
                g.push_back(y);
            }
        }
        std::sort(g.begin(),g.end());
        return g;
    }
    // Canonical group list built once, independent of the current trajectory.
    SubgroupHB(Sampler& a,int limit,bool pairs=true):s(a),m(a.m),cap(limit) {
        if (cap<2 || cap>256) die("subgroup cap must be 2 through 256");
        std::set<Group> unique;
        Group gen;
        for (auto& l:m.labels) {
            auto g=generate({l.disp});
            if (g.size()>1 && unique.insert(g).second) gen.push_back(l.disp);
        }
        if (pairs) for (size_t i=0;i<gen.size();++i) for (size_t j=0;j<i;++j) {
            bool touch=false;
            for (auto x:gen[i]) for (auto y:gen[j]) if (x.first==y.first) touch=true;
            if (!touch) continue;
            auto g=generate({gen[i],gen[j]});
            if (!g.empty()) unique.insert(g);
        }
        groups.assign(unique.begin(),unique.end());
        for (auto& g:groups) largest=std::max(largest,int(g.size()));
        if (groups.empty()) die("no nontrivial subgroup fits the cap");
    }

    struct Edge { int from,to,label; Real w; };
    struct Block { std::vector<Edge> stay,next; };
    struct Walk {
        int d,r;
        std::vector<V> root;
        std::vector<Block> blocks;
        Real lambda, logfactor;
    };
    V translate(V z,const Disp& h) const {
        for (auto p:h) z[p.first]=(z[p.first]+p.second)%m.comps[p.first].nval();
        return z;
    }
    Walk project(const Group& g) const {
        int d=g.size();
        auto key=[&](const Disp& v) {
            Disp best=add(v,{});
            for (auto& h:g) best=std::min(best,add(v,h));
            return best;
        };
        std::vector<Disp> cls;
        std::map<Disp,V> labels;
        for (int t=0;t<(int)m.labels.size();++t) {
            cls.push_back(key(m.labels[t].disp));
            labels[cls.back()].push_back(t);
        }
        std::vector<Disp> skeleton;
        for (int t:s.word) if (!cls[t].empty()) skeleton.push_back(cls[t]);
        int r=skeleton.size();
        Walk a;
        a.d=d; a.r=r; a.blocks.resize(r+1);
        V base=s.root;
        for (auto& h:g) base=std::min(base,translate(s.root,h));
        for (auto& h:g) a.root.push_back(translate(base,h));
        Real shift=-INFINITY;
        for (int i=0;i<=r;++i) {
            auto& b=a.blocks[i];
            V dest=i==r ? a.root[0] : translate(base,skeleton[i]);
            if (i+1==r) dest=a.root[0];
            std::map<V,int> here,there;
            for (int j=0;j<d;++j) {
                here[translate(base,g[j])]=j;
                there[translate(dest,g[j])]=j;
            }
            for (auto& item:here) {
                auto& z=item.first;
                int j=item.second;
                Real e=m.E(z.data());
                shift=std::max(shift,e);
                b.stay.push_back({j,j,-1,-e});
                auto fill=[&](const V& ts,const std::map<V,int>& index,std::vector<Edge>& edges) {
                    for (int t:ts) {
                        double v=std::abs(m.amp(t,z.data()));
                        if (v<1e-14) continue;
                        V y=z; m.apply(t,y.data());
                        if (!m.in_domain(y.data())) die("illegal subgroup hop");
                        edges.push_back({j,index.at(y),t,v});
                    }
                };
                fill(labels[Disp{}],here,b.stay);
                if (i<r) fill(labels[skeleton[i]],there,b.next);
            }
            base=dest;
        }
        auto norm=[&](const std::vector<Edge>& edges) {
            Row sum(d);
            for (auto e:edges) sum[e.from]+=e.w;
            return *std::max_element(sum.begin(),sum.end());
        };
        Real R=0;
        a.logfactor=-s.beta*shift+r*std::log(Real(s.beta))-std::lgamma(Real(r+1));
        for (auto& b:a.blocks) {
            for (auto& e:b.stay) if (e.label<0) e.w+=shift;
            R=std::max(R,norm(b.stay));
            if (&b!=&a.blocks.back()) {
                Real c=norm(b.next);
                if (!(c>0)) die("empty quotient boundary");
                a.logfactor+=std::log(c);
                for (auto& e:b.next) e.w/=c;
            }
        }
        if (R>0) for (auto& b:a.blocks) for (auto& e:b.stay) e.w/=R;
        a.lambda=s.beta*R;
        return a;
    }

    // F(i,k) is the mean product of normalized edges over all shuffles
    // of i boundaries and k internal (including virtual) transitions.
    // Keep one column per starting state, or just the chosen one on replay.
    static void advance(const Walk& a,int k,int source,Row& f,Row& tmp) {
        int d=a.d,n=source<0?d:1;
        size_t stride=size_t(n)*d;
        for (int i=0;i<=a.r;++i) {
            Real* cur=f.data()+i*stride;
            if (!k && !i) {
                for (int h=0;h<n;++h) cur[(source<0?h:source)*n+h]=1;
                continue;
            }
            std::fill(tmp.begin(),tmp.end(),0);
            auto apply=[&](const std::vector<Edge>& edges,const Real* src,Real p) {
                for (const auto& e:edges) {
                    Real v=p*e.w;
                    Real* out=tmp.data()+e.to*n;
                    const Real* in=src+e.from*n;
                    for (int h=0;h<n;++h) out[h]+=v*in[h];
                }
            };
            if (k) apply(a.blocks[i].stay,cur,Real(k)/(i+k));
            if (i) apply(a.blocks[i-1].next,cur-stride,Real(i)/(i+k));
            std::copy(tmp.begin(),tmp.end(),cur);
        }
    }
    static Real logadd(Real x,Real y) {
        if (x<y) std::swap(x,y);
        return y==-INFINITY ? x : x+std::log1p(std::exp(y-x));
    }
    int draw(const Row& w) {
        Real total=0;
        for (Real p:w) total+=p;
        if (!(total>0 && std::isfinite(total))) die("subgroup probability out of range");
        Real u=total*s.U();
        int last=-1;
        for (int i=0;i<(int)w.size();++i) if (w[i]>0) {
            last=i;
            if (u<w[i]) return i;
            u-=w[i];
        }
        return last;
    }

    // Refine the normalizer interval until both endpoints give the same
    // inverse-CDF bin. Testing mode also returns a high-accuracy log mass.
    std::pair<int,int> sample_order(const Walk& a,Real* logmass=nullptr) {
        int d=a.d;
        V allowed;
        for (int h=0;h<d;++h) if (m.same_sector(a.root[h].data())) allowed.push_back(h);
        Row f(size_t(a.r+1)*d*d),tmp(d*d),cdf;
        std::vector<Row> diagonal;
        Real logu=std::log(Real(std::max(s.U(),std::numeric_limits<double>::min())));
        Real lp=0, sum=-INFINITY;
        for (int k=0;;++k) {
            advance(a,k,-1,f,tmp);
            ++layers;
            Row mass(d);
            Real z=0;
            for (int h:allowed) z+=mass[h]=f[(size_t(a.r)*d+h)*d+h];
            diagonal.push_back(std::move(mass));
            if (z>0) sum=logadd(sum,lp+std::log(z));
            cdf.push_back(sum);
            if (a.lambda==0 && z==0) die("zero subgroup normalization");
            Real next=lp+std::log(a.lambda/Real(k+1));
            if (sum!=-INFINITY && k+2>a.lambda) {
                Real tail=next+std::log(Real(allowed.size()))-std::log1p(-a.lambda/(k+2));
                Real hi=logadd(sum,tail);
                auto pos=[&](Real x) {
                    return std::lower_bound(cdf.begin(),cdf.end(),x+logu)-cdf.begin();
                };
                auto j=pos(sum);
                if (j==pos(hi) && (!logmass || tail<sum-36)) {
                    if (logmass) *logmass=sum+a.logfactor;
                    return {int(j),draw(diagonal.at(j))};
                }
            }
            if (!std::isfinite(lp) || k>=4000000) die("subgroup series outside numerical range");
            lp=next;
        }
    }

    // Checkpoints prevent a table proportional to the product of both orders.
    void traceback(const Walk& a,int K,int h,V& word) {
        int d=a.d, step=int(std::sqrt(K+1));
        size_t stride=size_t(a.r+1)*d;
        Row f(stride),tmp(d);
        std::vector<Row> checkpoint;
        for (int k=0;k<=K;++k) {
            advance(a,k,h,f,tmp);
            if (k%step==0) checkpoint.push_back(f);
        }
        int i=a.r,k=K,x=h;
        word.clear();
        while (i || k) {
            int low=(k ? (k-1)/step*step : 0);
            std::vector<Row> chunk{checkpoint.at(low/step)};
            for (int j=low+1;j<=k;++j) {
                chunk.push_back(chunk.back());
                advance(a,j,h,chunk.back(),tmp);
            }
            while (k>low || (!low && i)) {
                Row weights;
                std::vector<const Edge*> choices;
                auto append=[&](const std::vector<Edge>& edges,int u,int v,int factor) {
                    const Real* entry=chunk[v-low].data()+size_t(u)*d;
                    for (auto& e:edges) if (e.to==x) {
                        weights.push_back(factor*e.w*entry[e.from]);
                        choices.push_back(&e);
                    }
                };
                if (k) append(a.blocks[i].stay,i,k-1,k);
                size_t nstay=choices.size();
                if (i) append(a.blocks[i-1].next,i-1,k,i);
                size_t j=draw(weights);
                auto e=choices[j];
                if (e->label>=0) word.push_back(e->label);
                x=e->from;
                if (j<nstay) --k;
                else --i;
            }
        }
        if (x!=h) die("subgroup traceback failed");
        std::reverse(word.begin(),word.end());
    }

    void run() {
        if (!s.closed) { ++open; return; }
        ++calls;
        const auto& g=groups[s.Ri(groups.size())];
        auto a=project(g);
        auto choice=sample_order(a);
        V w;
        traceback(a,choice.first,choice.second,w);
        const V& z=a.root[choice.second];
        if (s.root==z && s.word==w) return;
        ++changed;
        roots+=s.root!=z;
        orders+=s.word.size()!=w.size();
        jumps+=std::abs(int(w.size())-s.q());
        s.root=z; s.word.swap(w);
        Mixing::rebuild(s);
        if (!s.closed) die("subgroup update broke closure");
    }
    void report() const {
        printf("# subgroup groups %zu largest %d calls %ld changed %ld roots %ld orders %ld abs_dq %ld open %ld layers %ld\n",
               groups.size(),largest,calls,changed,roots,orders,jumps,open,layers);
    }
};
