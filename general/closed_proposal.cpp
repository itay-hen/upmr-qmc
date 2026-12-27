#include "closed_proposal.hpp"
#include "spin_half.hpp"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <math.h>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

// Keep legacy divdiff, global names and sampler types private to this TU.
namespace pmr37 {
namespace aux {
#include "block.hpp"
#include "cluster.hpp"
#include "mixing.hpp"
}

static void init_dd() {
    static const bool ready=[](){aux::divdiff_init(); return true;}();
    (void)ready;
}
struct Proposal::Impl {
    aux::Model model;
    int native;
    std::unique_ptr<aux::Sampler> sampler;
    std::unique_ptr<aux::BlockUpdate> block;
    std::unique_ptr<aux::Trajectory> timed;
    std::unique_ptr<aux::SpaceTime> cluster;
    std::unique_ptr<aux::Mixing> mix;

    // Auxiliary Hamiltonian with zero diagonal and amplitude -1 on each
    // admissible shift. Complete missing inverse labels for directed hosts.
    Impl(const List& dims, std::vector<Shift> shifts):native(int(shifts.size())) {
        init_dd();
        auto& m=model;
        for(int d:dims) {
            if(d==0 || d==1 || d<-1000000 || d>1000000)
                throw std::invalid_argument("invalid component dimension");
            m.comps.push_back({d<0?'B':'S',std::abs(d),std::abs(d)-1,(std::abs(d)-1)*.5});
        }
        m.nc=int(dims.size());
        m.root0.assign(m.nc,0);
        if(m.nc==0) throw std::invalid_argument("empty root");
        for(int k=0;k<native;k++){
            auto& v=shifts[k];
            std::sort(v.begin(),v.end());
            int last=-1;
            for(auto& p:v) {
                if(p.first<=last || p.first>=m.nc)
                    throw std::invalid_argument("bad shift component");
                last=p.first;
                p.second=m.norm(last,p.second);
                if(!p.second || std::abs(p.second)>=m.comps[last].nval())
                    throw std::invalid_argument("bad shift amount");
            }
            if(v.empty() || !m.lab_of.emplace(v,k).second)
                throw std::invalid_argument("need unique nonidentity shifts");
        }
        for(int k=0;k<native;k++) {
            auto v=m.dneg(shifts[k]);
            if(m.lab_of.emplace(v,int(shifts.size())).second) shifts.push_back(v);
        }
        bool lift=false,exchange=false;
        for(const auto& v:shifts) {
            aux::CStr term;
            term.coef=-1.; term.disp=v; term.tag=0;
            int size=1;
            for(auto [i,x]:v) {
                int d=m.comps[i].nval();
                if(size<=16) size*=d;
                if(dims[i]>=0) continue;
                aux::LOp op;
                op.c=i;
                op.fac.assign(d,1.);
                for(int j=0;j<d;j++) op.nv.push_back(j+x>=0 && j+x<d?j+x:-1);
                term.ops.push_back(std::move(op));
            }
            if(term.ops.size()>16) throw std::invalid_argument("too many occupation operators");
            lift|=size<=16;
            m.labels.push_back({v,{int(m.hs.size())},m.lab_of.at(m.dneg(v)),0});
            m.hs.push_back(std::move(term));
            for(auto [i,x]:v) for(int j=0;j<m.nc;j++) if(i!=j && dims[i]==dims[j]) exchange=true;
        }
        sampler.reset(new aux::Sampler(m,1.,1));
        auto& s=*sampler;
        s.mv=aux::MoveSet::words();
        s.lkap=-std::log(double(m.nc));
        if(native) {
            int limit=shifts.size()>64?3:4;
            m.make_templates(limit,s.templ,s.tinv);
            s.make_groups("labels",limit);
            s.init_draw(true);
            block.reset(new aux::BlockUpdate(s));
            for(int j=0;j<m.nc;j++) if(m.comps[j].nval()<=64) block->add_block({j});
            if(!block->blocks.empty()) {
                s.mv.block=true;
                s.block_hook=[this](){block->move();};
            }
            if(lift) {
                timed.reset(new aux::Trajectory(s,16,1.));
                if(exchange) cluster.reset(new aux::SpaceTime(*timed,false,32,10000));
            }
        } else {
            s.mv=aux::MoveSet::none();
            s.mv.basis=true;
        }
        s.make_menu();
        mix.reset(new aux::Mixing(s));
        mix->width=2;
    }
};

Proposal::Proposal(const List& d,const std::vector<Shift>& v):impl(new Impl(d,v)) {}
Proposal::~Proposal()=default;

bool Proposal::draw(List& z,List& w,std::uint64_t seed,double& ratio) {
    auto& a=*impl;
    auto& s=*a.sampler;
    if(int(z.size())!=s.nc) throw std::invalid_argument("root length");
    for(int i=0;i<s.nc;i++) if(z[i]<0 || z[i]>=a.model.comps[i].nval()) return false;
    for(int t:w) if(t<0 || t>=a.native) return false;
    s.root=z; s.word=w;
    s.rng.seed(seed);
    s.full_rebuild();
    if(!s.closed) throw std::invalid_argument("requires a closed word");
    // A fixed power of a reversible mixture is reversible. Reject an
    // open endpoint. Never condition on its return within the step budget.
    // Each extra kernel is selected separately, including the cluster lift.
    switch(a.native?s.Ri(13):12) {
        case 0: if(a.timed) a.timed->run(1); break;
        case 1: if(a.cluster) a.cluster->run(0,1); break;
        case 2: a.mix->bridge(); break;
        case 3: if(!s.templ.empty()) a.mix->twice(); break;
        case 4: a.mix->tour(); break;
        case 5: a.mix->triangle(); break;
        default: for(int i=0;i<8;i++) s.step();
    }
    if(!s.closed || (s.root==z && s.word==w)) return false;
    for(int t:s.word) if(t>=a.native) return false;
    // The reference weight of every supported closed word is 1/q!.
    ratio=std::lgamma(s.word.size()+1.)-std::lgamma(w.size()+1.);
    z=s.root; w=s.word;
    return true;
}
}

#include "spin_half.inc"
