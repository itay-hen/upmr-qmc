#pragma once
#include "trajectory.hpp"

// Involutions of the displacement set, with stochastic bonds on timed strands.
// Coefficients need not be symmetric. All flip odds are in the absolute ensemble.
struct SpaceTime {
    using V=std::vector<int>;
    using Path=std::vector<Trajectory::Event>;
    struct Factor { V sites,terms; };
    struct Mirror { V p,label; std::vector<V> touch,incident; std::vector<Factor> factors; };
    Trajectory& u;
    const Model& m;
    Sampler& s;
    int n;
    bool global,partial_menu=false;
    std::vector<Mirror> menu;
    long searched=0,calls=0,components=0,mixed=0,changed=0,rejected=0;
    static void unique(V& v) {
        std::sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
    }
    static void support(V& v,const CStr& a) {
        for(auto& o:a.ops) v.push_back(o.c);
        v.insert(v.end(),a.jw.begin(),a.jw.end());
    }
    void compile(const V& p) {
        Mirror a; a.p=p;
        for(auto& l:m.labels) {
            Disp w=l.disp;
            for(auto& e:w) e.first=p[e.first];
            std::sort(w.begin(),w.end());
            auto it=m.lab_of.find(w);
            if(it==m.lab_of.end()) {
                if(!partial_menu) return;
                a.label.push_back(-1);
                continue;
            }
            a.label.push_back(it->second);
        }
        for(int t=0;t<int(a.label.size());++t) {
            V v;
            for(int j:{t,a.label[t]}) if(j>=0) {
                for(auto e:m.labels[j].disp) v.push_back(e.first);
                for(int k:m.labels[j].strs) support(v,m.hs[k]);
            }
            for(int& i:v) i=std::min(i,p[i]);
            unique(v);
            a.touch.push_back(std::move(v));
        }
        std::map<V,V> groups;
        for(int k:m.diag) {
            V v; support(v,m.hs[k]);
            for(int& i:v) i=std::min(i,p[i]);
            unique(v); groups[v].push_back(k);
        }
        a.incident.resize(n);
        for(auto& g:groups) {
            bool moves=false;
            for(int i:g.first) if(i!=p[i]) moves=true;
            if(!moves) continue;
            for(int i:g.first) a.incident[i].push_back(a.factors.size());
            a.factors.push_back({g.first,g.second});
        }
        menu.push_back(std::move(a));
    }
    SpaceTime(Trajectory& tr,bool whole,int limit,int budget,bool refine=true):u(tr),m(tr.m),s(tr.s),n(m.nc),global(whole) {
        if(limit<1 || budget<1) die("invalid cluster search bounds");
        // Weighted co-occurrence graph. Verify every candidate against full labels.
        std::vector<std::map<int,int>> graph(n);
        V degree(n),p(n,-1),used;
        for(auto& l:m.labels) for(auto x:l.disp) {
            ++degree[x.first];
            for(auto y:l.disp) ++graph[x.first][y.first];
        }
        // An automorphism preserves the multiset of (edge weight, neighbor
        // color) pairs at every refinement depth. Including the old color
        // ensures a partition can only split. The legacy search can disable pruning.
        V colors=degree;
        if(refine){
            int count=0;
            for(;;){
                std::map<V,int> ids;
                V next(n);
                for(int i=0;i<n;i++){
                    std::vector<std::pair<int,int>> neighbors;
                    for(auto e:graph[i])neighbors.emplace_back(e.second,colors[e.first]);
                    std::sort(neighbors.begin(),neighbors.end());
                    V key{colors[i]};
                    for(auto e:neighbors){key.push_back(e.first);key.push_back(e.second);}
                    next[i]=ids.emplace(key,int(ids.size())).first->second;
                }
                colors.swap(next);
                if(count==int(ids.size()))break;
                count=int(ids.size());
            }
        }
        auto edge=[&](int i,int j) {
            auto it=graph[i].find(j);
            return it==graph[i].end()?0:it->second;
        };
        std::function<void(bool)> dfs=[&](bool moved) {
            if(searched>=budget || int(menu.size())>=limit) return;
            ++searched;
            int i=-1,best=-1;
            for(int j=0;j<n;++j) if(p[j]<0) {
                int score=0;
                for(auto e:graph[j]) if(p[e.first]>=0) ++score;
                if(score>best || (score==best && degree[j]>degree[i])) i=j,best=score;
            }
            if(i<0) { if(moved) compile(p); return; }
            for(int k=1;k<=n && searched<budget && int(menu.size())<limit;++k) {
                int j=(i+k)%n;
                if(p[j]>=0 || colors[i]!=colors[j] || m.comps[i].kind!=m.comps[j].kind
                   || m.comps[i].nval()!=m.comps[j].nval()) continue;
                bool ok=true;
                for(int a:used) if(edge(i,a)!=edge(j,p[a])) {ok=false;break;}
                if(!ok) continue;
                p[i]=j; p[j]=i;
                used.push_back(i); if(j!=i) used.push_back(j);
                dfs(moved || i!=j);
                used.pop_back(); if(i!=j) used.pop_back();
                p[i]=p[j]=-1;
            }
        };
        dfs(false);
        // On a rigid graph, allow local exchanges with pinned unmatched events.
        if(menu.empty()) {
            partial_menu=true;
            for(int i=0;i<n;++i) p[i]=i;
            for(int i=0;i<n && int(menu.size())<limit;++i)
                for(int j=i+1;j<n && int(menu.size())<limit;++j)
                    if((degree[i] || degree[j]) && m.comps[i].kind==m.comps[j].kind
                       && m.comps[i].nval()==m.comps[j].nval()) {
                        std::swap(p[i],p[j]); compile(p); std::swap(p[i],p[j]);
                    }
        }
        if(menu.empty()) die("cluster needs two interchangeable component domains");
    }
    struct Bonds {
        V parent,rank;
        std::vector<double> odds;
        int add() {
            int i=parent.size(); parent.push_back(i); rank.push_back(0); odds.push_back(0); return i;
        }
        int find(int i) {
            while(parent[i]!=i) {parent[i]=parent[parent[i]]; i=parent[i];}
            return i;
        }
        void join(int i,int j) {
            if(i<0 || j<0) return;
            i=find(i); j=find(j);
            if(i==j) return;
            if(rank[i]<rank[j]) std::swap(i,j);
            parent[j]=i; odds[i]+=odds[j];
            if(rank[i]==rank[j]) ++rank[i];
        }
        void bias(int i,double x) { odds[find(i)]+=x; }
    };
    void update(V& root,Path& path) {
        ++calls;
        auto& a=menu[s.Ri(menu.size())];
        auto& p=a.p;
        Bonds b;
        V z=root,r(n),leg(n,-1),events;
        for(int i=0;i<n;++i) {
            r[i]=z[p[i]];
            if(i<p[i] && z[i]!=r[i]) leg[i]=b.add();
        }
        V first=leg;
        std::vector<double> last(a.factors.size());
        auto interval=[&](int k,double time) {
            double dt=time-last[k];
            if(dt<=0) return;
            last[k]=time;
            auto& f=a.factors[k];
            int x=-1,y=-1,num=0;
            for(int i:f.sites) if(leg[i]>=0) {
                if(!num) x=i; else y=i;
                ++num;
            }
            if(!num) return;
            auto energy=[&](const V& state) {
                double val=0;
                for(int j:f.terms) val+=m.diagval(m.hs[j],state.data());
                return val;
            };
            double d=(energy(z)-energy(r))*dt;
            if(num!=2 || global) {
                for(int i:f.sites) b.join(leg[x],leg[i]);
                b.bias(leg[x],d);
                return;
            }
            // Log weights relative to the current pair: 0, h, g, d.
            double e=energy(z);
            std::swap(z[x],z[p[x]]);
            std::swap(r[x],r[p[x]]);
            double h=(e-energy(z))*dt,g=(e-energy(r))*dt;
            std::swap(z[x],z[p[x]]);
            std::swap(r[x],r[p[x]]);
            double rel=.5*(h+g-d);
            b.bias(leg[x],h-rel); b.bias(leg[y],g-rel);
            if(rel<0 && s.U() < -std::expm1(rel)) b.join(leg[x],leg[y]);
        };
        for(auto ev:path) {
            int t=ev.t,j=a.label[t],v=b.add();
            events.push_back(v);
            for(auto e:m.labels[t].disp) {
                int i=std::min(e.first,p[e.first]);
                for(int k:a.incident[i]) interval(k,ev.time);
            }
            for(int i:a.touch[t]) b.join(v,leg[i]);
            double cur=std::abs(m.amp(t,z.data())),alt=j<0?0:std::abs(m.amp(j,r.data()));
            if(!(cur>=1e-14)) die("invalid cluster input");
            b.bias(v,alt<1e-14?-INFINITY:std::log(alt)-std::log(cur));
            m.apply(t,z.data());
            if(j>=0) m.apply(j,r.data());
            else for(auto e:m.labels[t].disp) r[p[e.first]]=z[e.first];
            for(auto e:m.labels[t].disp) {
                int i=std::min(e.first,p[e.first]);
                leg[i]=z[i]==r[i]?-1:v;
            }
        }
        if(z!=root) die("open cluster input");
        for(int k=0;k<int(a.factors.size());++k) interval(k,s.beta);
        for(int i=0;i<n;++i) b.join(first[i],leg[i]);
        int size=b.parent.size();
        if(global) for(int i=1;i<size;++i) b.join(0,i);
        V flip(size);
        for(int i=0;i<size;++i) if(b.find(i)==i) {
            ++components;
            double w=b.odds[i];
            flip[i]=s.U()<(w>=0?1/(1+std::exp(-w)):std::exp(w)/(1+std::exp(w)));
        }
        V out=root;
        bool yes=false,no=false;
        for(int i=0;i<n;++i) if(first[i]>=0) {
            if(flip[b.find(first[i])]) { std::swap(out[i],out[p[i]]); yes=true; }
            else no=true;
        }
        if(!m.same_sector(out.data())) { ++rejected; return; }
        root.swap(out);
        for(int k=0;k<int(path.size());++k) {
            int& t=path[k].t;
            if(t==a.label[t] || a.label[t]<0) continue;
            if(flip[b.find(events[k])]) { t=a.label[t]; yes=true; }
            else no=true;
        }
        mixed+=yes && no;
        changed+=yes;
    }
    void run(int blocks,int count) {
        if(!s.closed) {++u.skips; return;}
        auto path=u.lift(); V root=s.root;
        for(int i=0;i<blocks;++i) u.update(u.blocks[s.Ri(u.blocks.size())],root,path);
        for(int i=0;i<count;++i) update(root,path);
        u.install(root,path);
    }
    void report() const {
        if(partial_menu) printf("# cluster using partial displacement maps with pinned events\n");
        printf("# cluster mirrors %zu searched %ld draws %ld components %ld changed %ld partial %ld sector_reject %ld\n",
            menu.size(),searched,calls,components,changed,mixed,rejected);
    }
};
