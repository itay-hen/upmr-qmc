#pragma once
#include "flip_cluster.hpp"
#include "trajectory.hpp"
#include "closure.hpp"
#include "momentum.hpp"
#include "multi.hpp"
#include "../bin_error.hpp"
#include <chrono>
#include <ctime>

// --timed: sample the timed walk directly. Root and path persist between
// draws and the word is never reinstalled, so no state table and no divided
// difference is built. Positive weights only. See flip/README.md.
struct TimedRun {
    using V=std::vector<int>;
    using Path=std::vector<TimedWalk::Event>;
    struct Item { const CStr* str; int owner,zc; double val; };   // str==nullptr: Z of component zc
    const Model& m;
    Sampler& s;
    FlipCluster* flip;
    Trajectory* traj;
    int nfreq;
    std::string grid_file;                      // --grid: momentum-resolved output
    V grid,grid_freqs;
    std::string multi_file;                     // --multi: products of up to four Fourier components
    std::vector<std::vector<std::string>> multi;
    int multi_freq=0;
    std::unique_ptr<Multi> multi_out;
    std::vector<Item> items;
    std::vector<V> incident;
    V owners;                                   // observable index of owner k>=2 (owner 0: energy, 1: Z of the flippable spins)
    std::vector<std::pair<int,int>> pairs;      // chi pairs as owners
    std::vector<std::string> pair_names;
    TimedRun(Sampler& a,FlipCluster* f,Trajectory* t,const std::vector<std::pair<std::string,std::string>>& chi,int nf)
        :m(a.m),s(a),flip(f),traj(t),nfreq(nf) {
        if(!flip && !traj) die("--timed needs --flip-hb or --path-hb");
        if(flip && flip->pinned && !traj) die("--timed with pinned labels needs --path-hb: the flip update alone is not ergodic");
        if(!Closure::complete(m,flip,traj)) die("--timed: these updates cannot reach every closed walk (a hop on more components than "
            "--path-cap allows, or a loop of hops longer than a path block); raise --path-cap, or run without --timed");
        if(nfreq<0 || nfreq>64) die("--timed-freq must lie in 0..64");
        std::mt19937_64 probe(1618033988ULL);
        V z;
        for(int trial=0;trial<500;++trial) {
            m.random_state(probe,z);
            for(int t=0;t<int(m.labels.size());++t) {
                cplx x=m.amp(t,z.data());
                if(std::fabs(x.imag())>1e-12 || x.real()>1e-12)
                    die("--timed needs positive walk weights: every hop amplitude must be real and nonpositive");
            }
        }
        incident.resize(m.nc);
        auto add=[&](const CStr* str,int owner,int zc) {
            V v;
            if(str) FlipCluster::support(v,*str); else v.push_back(zc);
            FlipCluster::unique(v);
            for(int c:v) incident[c].push_back(items.size());
            items.push_back({str,owner,zc,0});
        };
        for(int k:m.diag) add(&m.hs[k],0,-1);
        if(flip) for(int i=0;i<m.nc;++i) if(flip->flippable[i]) add(nullptr,1,i);
        owners={-1,-1};
        for(int j=0;j<int(m.obs.size());++j) if(m.obs[j].groups.empty() && !m.obs[j].diag.empty()) {
            for(int k:m.obs[j].diag) add(&m.os[k],owners.size(),-1);
            owners.push_back(j);
        }
        auto find=[&](const std::string& name) {
            for(int k=2;k<int(owners.size());++k) if(m.obs[owners[k]].name==name) return k;
            die("--timed: --chi needs diagonal observables, not "+name);
            return -1;
        };
        for(auto& p:chi) { pairs.push_back({find(p.first),find(p.second)}); pair_names.push_back(p.first+","+p.second); }
    }
    // The cluster estimator needs clusters whose two orientations always have equal weight. This holds if there are no
    // pinned events and no diagonal factor changes when all its spins flip. It must be decided from the model: keeping
    // only the draws that happen to have zero odds selects configurations and biases the average.
    static bool symmetric(const FlipCluster& f) {
        if(f.pinned) return false;
        const Model& m=f.m;
        for(auto& a:f.factors) {
            double states=1;
            for(int c:a.sites) states*=m.comps[c].nval();
            if(states>65536) return false;               // not checked: leave the estimator out
            V z(m.nc,0);
            for(long k=0;k<long(states);++k) {
                long x=k;
                for(int c:a.sites) { z[c]=x%m.comps[c].nval(); x/=m.comps[c].nval(); }
                double e=0,g=0,big=0;
                for(int j:a.terms) { double v=m.diagval(m.hs[j],z.data()); e+=v; big+=std::fabs(v); }
                for(int i:a.flips) z[i]^=1;
                for(int j:a.terms) g+=m.diagval(m.hs[j],z.data());
                if(std::fabs(e-g)>1e-12*big) return false;
            }
        }
        return true;
    }
    double value(const Item& it,const V& z) const {
        return it.str?m.diagval(*it.str,z.data()):2*z[it.zc]-1;
    }
    void setup_multi(int nbins,long per) {
        std::vector<std::string> names;
        V own;
        std::vector<V> lists;
        for(auto& l:multi) {
            lists.push_back({});
            for(auto& a:l) {
                int k=std::find(names.begin(),names.end(),a)-names.begin();
                if(k==int(names.size())) {
                    int o=a=="X_cut"?-1:a=="Z_flip"?1:0;
                    if(o && !flip) die("--multi: "+a+" needs --flip-hb");
                    for(int j=2;!o && j<int(owners.size());++j) if(m.obs[owners[j]].name==a) o=j;
                    if(!o) die("--multi takes diagonal observables, Z_flip and X_cut, not "+a);
                    names.push_back(a); own.push_back(o);
                }
                lists.back().push_back(k);
            }
        }
        multi_out.reset(new Multi(flip,lists,names,own,multi_freq,s.beta,flip && flip->want_improved));
        multi_out->open(multi_file,nbins,per);
    }
    // One pass over the path. integ[k] = int owner_k dtau; four[k][n-1] = int owner_k e^{i w_n tau} dtau.
    void measure(const V& root,const Path& path,std::vector<double>& out) {
        int no=owners.size();
        std::vector<double> integ(no,0),jump(no);
        std::vector<std::vector<cplx>> four(no,std::vector<cplx>(nfreq)),hopk(1,std::vector<cplx>(nfreq+1));
        V z=root;
        std::vector<double> last(items.size(),0);
        for(auto& it:items) it.val=value(it,z);
        double hops=0,hop2=0;
        const double w1=2*M_PI/s.beta;
        if(multi_out) multi_out->begin();
        for(auto& e:path) {
            std::fill(jump.begin(),jump.end(),0);
            auto& disp=m.labels[e.t].disp;
            for(auto d:disp) for(int k:incident[d.first]) {
                auto& it=items[k];
                integ[it.owner]+=it.val*(e.time-last[k]); last[k]=e.time;
            }
            m.apply(e.t,z.data());
            for(auto d:disp) for(int k:incident[d.first]) {
                auto& it=items[k];
                double x=value(it,z);
                jump[it.owner]+=it.val-x; it.val=x;
            }
            int cut=flip?flip->cutof[e.t]:-1;
            if(nfreq) for(int n=1;n<=nfreq;++n) {
                cplx ph=std::polar(1.0,n*w1*e.time);
                for(int k=1;k<no;++k) if(jump[k]!=0) four[k][n-1]+=jump[k]*ph/cplx(0,n*w1);
                if(cut>=0) hopk[0][n]+=ph/flip->g[cut];
            }
            if(multi_out) multi_out->event(e.time,jump,cut);
            if(cut>=0) { double x=1/flip->g[cut]; hops+=x; hop2+=x*x; }
        }
        if(z!=root) die("timed path is not closed");
        for(size_t k=0;k<items.size();++k) integ[items[k].owner]+=items[k].val*(s.beta-last[k]);
        if(multi_out) multi_out->finish(integ);
        out.clear();
        double q=path.size();
        out.push_back(integ[0]/s.beta-q/s.beta);
        out.push_back(q);
        for(int k=2;k<no;++k) out.push_back(integ[k]/s.beta);
        for(auto p:pairs) {
            out.push_back(integ[p.first]*integ[p.second]/s.beta);
            for(int n=0;n<nfreq;++n) out.push_back((four[p.first][n]*std::conj(four[p.second][n])).real()/s.beta);
        }
        if(flip) {
            out.push_back(hops/s.beta);
            out.push_back((hops*hops-hop2)/s.beta);
            for(int n=1;n<=nfreq;++n) out.push_back((std::norm(hopk[0][n])-hop2)/s.beta);
            out.push_back(integ[1]*integ[1]/s.beta);
        }
    }
    static double tau_int(const std::vector<double>& x) {
        int n=x.size(); if(n<100) return 0;
        double mean=0,var=0,vb=0; for(double v:x) mean+=v; mean/=n;
        for(double v:x) var+=(v-mean)*(v-mean); var/=n;
        int bs=std::max(1,n/50),nb=n/bs;
        for(int b=0;b<nb;++b) { double t=0; for(int i=0;i<bs;++i) t+=x[b*bs+i]; t/=bs; vb+=(t-mean)*(t-mean); }
        vb/=nb;
        return var>0?.5*vb*bs/var:0;
    }
    int run(long therm,long sweeps,int nbins,int flip_steps,int path_steps) {
        if(nbins<2 || sweeps<nbins) die("need at least two bins and one sweep per bin");
        V root=s.root;
        Path path;
        if(s.q()) { if(!s.closed) die("--timed starts from a closed word"); TimedWalk w(s); path=w.lift(); }
        std::vector<std::string> names={"E","q"};
        for(int k=2;k<int(owners.size());++k) names.push_back(m.obs[owners[k]].name);
        for(auto& p:pair_names) {
            names.push_back("chi["+p+"]");
            for(int n=1;n<=nfreq;++n) names.push_back("chi["+p+"]("+std::to_string(n)+")");
        }
        int i_imp=-1,i_zz=-1;
        if(flip) {
            names.push_back("X_cut"); names.push_back("chi[X_cut,X_cut]");
            for(int n=1;n<=nfreq;++n) names.push_back("chi[X_cut,X_cut]("+std::to_string(n)+")");
            i_zz=names.size(); names.push_back("chi[Z_flip,Z_flip]");
            i_imp=names.size(); names.push_back("chi_improved[Z_flip,Z_flip]");
            flip->want_improved=symmetric(*flip);
        }
        printf("# timed mode: E = (1/beta) int E_diag dtau - q/beta; <A> = (1/beta) int A dtau;\n"
               "# chi[A,B](n) = (1/beta) Re[A(w_n) conj B(w_n)], A(w) = int_0^beta A(tau) e^{i w tau} dtau, w_n = 2 pi n/beta;\n"
               "# n = 0 is int_0^beta <A(tau) B> dtau. No disconnected part is subtracted.\n");
        if(flip) printf("# X_cut = sum of X_i over spins with a cut label; Z_flip = sum of Z_i over two-level spins;\n"
                        "# chi_improved uses cluster lengths; it is given only if H has no pinned hops and no term odd under flipping all Z.\n");
        auto sweep=[&]() {
            double imp=0; int nimp=0;
            if(flip) for(int i=0;i<flip_steps;++i) {
                flip->record=multi_out && i==flip_steps-1;
                flip->update(root,path);
                if(flip->want_improved) { imp+=flip->improved; ++nimp; }
            }
            if(traj) for(int i=0;i<path_steps;++i) traj->update(traj->blocks[s.Ri(traj->blocks.size())],root,path);
            return std::make_pair(imp,nimp);
        };
        for(long sw=0;sw<therm;++sw) sweep();
        auto t0=std::chrono::steady_clock::now(); std::clock_t c0=std::clock();
        int nv=names.size();
        long per=sweeps/nbins,nimp_all=0;
        std::vector<std::vector<double>> bins(nbins,std::vector<double>(nv));
        std::vector<long> impn(nbins);
        std::vector<double> v,ser_e,ser_c;
        size_t qmax=0;
        std::unique_ptr<Momentum> grid_out;
        if(!grid.empty()) {
            if(!flip) die("--grid needs --flip-hb");
            grid_out.reset(new Momentum(*flip,grid,grid_freqs,s.beta,grid_file,nbins,per));
        }
        if(!multi.empty()) setup_multi(nbins,per);
        int i_tau=pairs.empty()?i_zz:2+int(owners.size())-2;
        for(int b=0;b<nbins;++b) {
            for(long sw=0;sw<per;++sw) {
                auto r=sweep();
                measure(root,path,v);
                if(grid_out) grid_out->measure(root,path);
                if(flip) { v.push_back(r.first); impn[b]+=r.second; nimp_all+=r.second; }
                for(int i=0;i<nv;++i) bins[b][i]+=v[i];
                ser_e.push_back(v[0]); if(i_tau>=0) ser_c.push_back(v[i_tau]);
                qmax=std::max(qmax,path.size());
            }
            if(grid_out) grid_out->end_bin(per);
            if(multi_out) multi_out->end_bin(per);
        }
        grid_out.reset(); multi_out.reset();
        double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        double cpus=double(std::clock()-c0)/CLOCKS_PER_SEC;
        for(int i=0;i<nv;++i) {
            std::vector<double> x;
            for(int b=0;b<nbins;++b) {
                if(i==i_imp) { if(impn[b]) x.push_back(bins[b][i]/impn[b]); }
                else x.push_back(bins[b][i]/per);
            }
            int n=x.size();
            if(n<2) continue;
            double mean=0,var=0; for(double y:x) mean+=y; mean/=n;
            for(double y:x) var+=(y-mean)*(y-mean);
            printf("RESULT %-28s %.10g %.3g\n",names[i].c_str(),mean,std::sqrt(var/(n-1.)/n)*bin_error_factor(x.data(),n));
        }
        if(flip) flip->report();
        if(traj) traj->report();
        long tot=per*nbins;
        printf("# timed sweeps %ld improved_draws %ld ms_per_sweep %.4f cpu_ms_per_sweep %.4f tau_int_E %.2f tau_int_%s %.2f q_max %zu\n",
               tot,nimp_all,1e3*secs/tot,1e3*cpus/tot,tau_int(ser_e),i_tau>=0?names[i_tau].c_str():"none",tau_int(ser_c),qmax);
        return 0;
    }
};
