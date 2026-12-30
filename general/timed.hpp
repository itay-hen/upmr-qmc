#pragma once
#include "sampler.hpp"

// A PMR word with event times: the exact lift of a closed word to continuous
// imaginary time, and the way back. Shared by the timed updates.
struct TimedWalk {
    using V=std::vector<int>;
    using Row=std::vector<double>;
    struct Event { double time; int t; };
    const Model& m;
    Sampler& s;
    long draws=0;
    explicit TimedWalk(Sampler& a):m(a.m),s(a) {}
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
};

// Union-find over space-time segments with accumulated log odds.
struct Bonds {
    std::vector<int> parent,rank;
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
