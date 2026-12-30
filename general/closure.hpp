#pragma once
#include "flip_cluster.hpp"
#include "trajectory.hpp"

// Can the updates of --timed reach every closed combination of hops? (see flip/README.md)
// A closed walk using label t n_t times satisfies sum_t n_t disp_t = 0 (modulo the local dimensions). These vectors n
// form a lattice R. A path block changes n by closed combinations of the labels it can redraw, and the flip update
// changes the number of hops with a cut label by even amounts. If these changes do not generate R, some walks can
// never be reached. The test is exact for hop counts; it does not look at amplitudes that vanish on some states.
struct Closure {
    using V=std::vector<int>;
    using Row=std::vector<std::pair<int,long long>>;     // sorted (column, nonzero value)
    // a - f*b
    static Row minus(const Row& a,const Row& b,long long f) {
        Row r;
        size_t i=0,j=0;
        while(i<a.size() || j<b.size()) {
            int c=j==b.size() || (i<a.size() && a[i].first<b[j].first)?a[i].first:b[j].first;
            long long x=0,y=0,z;
            if(i<a.size() && a[i].first==c) x=a[i++].second;
            if(j<b.size() && b[j].first==c) y=b[j++].second;
            if(__builtin_mul_overflow(y,f,&z) || __builtin_sub_overflow(x,z,&z)) die("hop closure test overflow");
            if(z) r.push_back({c,z});
        }
        return r;
    }
    // Integer row echelon form, built row by row with Euclidean steps on the leading column.
    // Returns what is left of the row once its leading column is >= stop.
    struct Echelon {
        std::map<int,Row> pivot;
        Row insert(Row r,int stop) {
            while(!r.empty() && r[0].first<stop) {
                auto it=pivot.find(r[0].first);
                if(it==pivot.end()) { int c=r[0].first; pivot.emplace(c,std::move(r)); return {}; }
                r=minus(r,it->second,r[0].second/it->second[0].second);
                if(!r.empty() && r[0].first==it->first) r.swap(it->second);
            }
            return r;
        }
        bool contains(Row r) const {
            while(!r.empty()) {
                auto it=pivot.find(r[0].first);
                if(it==pivot.end() || r[0].second%it->second[0].second) return false;
                r=minus(r,it->second,r[0].second/it->second[0].second);
            }
            return true;
        }
    };
    // Generators of { n supported on labels : sum n_t disp_t = 0, and sum_{t in class k} n_t = 0 for every k>0 }.
    static std::vector<Row> closed(const Model& m,const V& labels,const V& cls) {
        int nk=0;
        for(int k:cls) nk=std::max(nk,k);
        const int left=m.nc+nk;
        std::vector<Row> rows,out;
        for(size_t j=0;j<labels.size();++j) {
            Row r;
            for(auto e:m.labels[labels[j]].disp) r.push_back({e.first,e.second});
            std::sort(r.begin(),r.end());
            if(cls[j]>0) r.push_back({m.nc+cls[j]-1,1});
            r.push_back({left+labels[j],1});
            rows.push_back(std::move(r));
        }
        for(int c=0;c<m.nc;++c) if(m.comps[c].kind!='B') rows.push_back({{c,m.comps[c].kind=='F'?2:m.comps[c].d}});
        Echelon e;
        for(auto& r:rows) {
            Row k=e.insert(std::move(r),left);
            if(k.empty()) continue;
            for(auto& x:k) x.first-=left;
            out.push_back(std::move(k));
        }
        return out;
    }
    static bool complete(const Model& m,const FlipCluster* flip,const Trajectory* traj) {
        Echelon e;
        const int M=m.labels.size();
        if(flip) for(int t=0;t<M;++t) if(flip->cutof[t]>=0) e.insert({{t,2}},M);
        if(traj) for(auto& b:traj->blocks) {
            V labels,cls;
            for(int t=0;t<M;++t) if(b.kind[t]>=0) { labels.push_back(t); cls.push_back(b.kind[t]); }
            for(auto& r:closed(m,labels,cls)) e.insert(r,M);
        }
        V all(M);
        for(int t=0;t<M;++t) all[t]=t;
        for(auto& r:closed(m,all,V(M,0))) if(!e.contains(r)) return false;
        return true;
    }
};
