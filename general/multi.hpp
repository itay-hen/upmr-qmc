#pragma once
#include "flip_cluster.hpp"
#include <set>

// Products of up to four Fourier components for --timed (--multi, see flip/README.md).
// A(n) = int_0^beta A(tau) e^{i w_n tau} dtau. For every requested list of operators the raw averages
// <A(n1) B(n2) ...>, n1+n2+...=0, are stored with those of all sublists of zero total frequency, from which
// flip/multi.py forms the cumulants. Two estimators:
//   walk:    diagonal A(n) from the path, X_cut from tagged hops, no hop used twice in one product
//   cluster: X_cut + (number of cut sites) from all cuts of the last flip draw, hops and virtual events alike, and
//            products of Z_flip averaged over the cluster orientations. Only if TimedRun::symmetric holds.
struct Multi {
    using V=std::vector<int>;
    using C=std::vector<cplx>;
    using Key=std::vector<std::pair<int,int>>;           // (operator, frequency), sorted
    static constexpr int B=16;                          // clusters per batch
    struct Moment { Key key; V d,x; int nz=0,pair[6]={},quad=-1; bool cluster=false; };
    const FlipCluster* f;
    int K,nx=0;                                          // largest frequency; largest number of X_cut in a product
    double beta;
    bool improved;
    std::vector<std::string> names;
    V owner;                                             // operator -> owner in TimedRun, -1: X_cut
    std::vector<Moment> moments;
    std::vector<C> diag,hop,cut;                         // [operator][n>=0]; [power-1][n>=0]
    C phase;
    V pa,pb,qa,qb;                                       // frequency pairs and quadruples needed from the clusters
    std::vector<double> sum,re,im,zr,zi,pr,pi;
    std::vector<cplx> P;
    std::vector<double> T;
    FILE* out=nullptr;
    static Key canonical(Key k) {
        Key c=k;
        for(auto& p:c) p.second=-p.second;
        std::sort(k.begin(),k.end()); std::sort(c.begin(),c.end());
        return std::min(k,c);
    }
    Multi(const FlipCluster* a,const std::vector<V>& lists,const std::vector<std::string>& nm,const V& own,int k,double b,bool imp)
        :f(a),K(k),beta(b),improved(imp),names(nm),owner(own) {
        if(K<0 || K>16) die("--multi-freq must lie in 0..16");
        std::set<Key> all;
        for(auto& l:lists) {
            int m=l.size();
            if(m<2 || m>4) die("--multi takes two to four operators");
            V n(m,-K);
            for(;;) {
                n[m-1]=0;
                for(int i=0;i<m-1;++i) n[m-1]-=n[i];
                if(std::abs(n[m-1])<=K) for(int mask=1;mask<(1<<m);++mask) {
                    Key s; int tot=0;
                    for(int i=0;i<m;++i) if(mask>>i&1) { s.push_back({l[i],n[i]}); tot+=n[i]; }
                    if(!tot) all.insert(canonical(s));
                }
                int i=0;
                while(i<m-1 && ++n[i]>K) n[i++]=-K;
                if(i==m-1) break;
            }
        }
        std::map<std::pair<int,int>,int> pid;
        std::map<V,int> qid;
        auto pair=[&](int x,int y) {
            if(x>y) std::swap(x,y);
            auto r=pid.insert({{x,y},int(pa.size())});
            if(r.second) { pa.push_back(K+x); pb.push_back(K+y); }
            return r.first->second;
        };
        for(auto& key:all) {
            Moment m; m.key=key; m.cluster=improved;
            V z;
            for(auto& p:key) {
                if(owner[p.first]<0) m.x.push_back(p.second);
                else { m.d.push_back(p.first); z.push_back(p.second); if(owner[p.first]!=1) m.cluster=false; }
            }
            nx=std::max(nx,int(m.x.size()));
            m.nz=z.size();
            if(m.cluster && m.nz==2) m.pair[0]=pair(z[0],z[1]);
            if(m.cluster && m.nz==4) {
                static const int o[6][2]={{0,1},{2,3},{0,2},{1,3},{0,3},{1,2}};
                for(int i=0;i<6;++i) m.pair[i]=pair(z[o[i][0]],z[o[i][1]]);
                auto r=qid.insert({z,int(qa.size())});
                if(r.second) { qa.push_back(m.pair[0]); qb.push_back(m.pair[1]); }
                m.quad=r.first->second;
            }
            moments.push_back(std::move(m));
        }
        diag.assign(names.size(),C(K+1)); hop.assign(nx,C(nx*K+1)); cut=hop;
        phase.resize(std::max(1,nx)*K+1);
        sum.assign(2*moments.size(),0);
    }
    ~Multi() { if(out) fclose(out); }
    Multi(const Multi&)=delete;
    void open(const std::string& file,int nbins,long per) {
        out=fopen(file.c_str(),"wb");
        if(!out) die("cannot write "+file);
        // Text: this line, one line per moment (cluster flag, then operator:frequency), DATA. Then for every bin float64
        // [walk, cluster][moment]; the second half is NaN where the flag is 0.
        fprintf(out,"UPMR-MULTI 1 beta %.17g sweeps_per_bin %ld bins %d moments %zu\n",beta,per,nbins,moments.size());
        for(auto& m:moments) {
            fprintf(out,"%d",int(m.cluster));
            for(auto& p:m.key) fprintf(out," %s:%d",names[p.first].c_str(),p.second);
            fprintf(out,"\n");
        }
        fprintf(out,"DATA\n");
    }
    void powers(double time,int top) {
        cplx e=std::polar(1.0,2*M_PI/beta*time);
        phase[0]=1;
        for(int n=1;n<=top;++n) phase[n]=phase[n-1]*e;
    }
    void add(std::vector<C>& p,double g) const {         // one event of amplitude g: p_k(n) += e^{i w_n t}/g^k
        double x=1;
        for(int k=0;k<nx;++k) { x/=g; for(size_t n=0;n<p[k].size();++n) p[k][n]+=x*phase[n]; }
    }
    void begin() {
        for(auto& a:diag) std::fill(a.begin(),a.end(),0);
        for(auto& a:hop) std::fill(a.begin(),a.end(),0);
    }
    // jump[owner] = value before minus value after a hop at this time
    void event(double time,const std::vector<double>& jump,int c) {
        powers(time,phase.size()-1);
        for(size_t j=0;j<names.size();++j) if(owner[j]>=0 && jump[owner[j]]!=0)
            for(int n=1;n<=K;++n) diag[j][n]+=jump[owner[j]]*phase[n]*cplx(0,-beta/(2*M_PI*n));
        if(c>=0) add(hop,f->g[c]);
    }
    static cplx at(const C& a,int n) { return n<0?std::conj(a[-n]):a[n]; }
    // sum over distinct events of prod_i e^{i w_{n_i} t_i}/g_i: multiply by one more power sum, remove coincidences
    static cplx distinct(const std::vector<C>& p,int* n,int* k,int m) {
        if(!m) return 1;
        int a=n[m-1],b=k[m-1];
        cplx r=distinct(p,n,k,m-1)*at(p[b-1],a);
        for(int i=0;i<m-1;++i) {
            n[i]+=a; k[i]+=b;
            r-=distinct(p,n,k,m-1);
            n[i]-=a; k[i]-=b;
        }
        return r;
    }
    static cplx tagged(const std::vector<C>& p,const V& x) {
        int n[4],k[4]={1,1,1,1};
        std::copy(x.begin(),x.end(),n);
        return distinct(p,n,k,x.size());
    }
    void finish(const std::vector<double>& integ) {
        for(size_t j=0;j<names.size();++j) if(owner[j]>=0) diag[j][0]=integ[owner[j]];
        for(size_t i=0;i<moments.size();++i) {
            auto& m=moments[i];
            cplx v=tagged(hop,m.x);
            int d=0;
            for(auto& p:m.key) if(owner[p.first]>=0) v*=at(diag[m.d[d++]],p.second);
            sum[i]+=v.real();
        }
        if(improved) clusters();
    }
    void clusters() {
        for(auto& a:cut) std::fill(a.begin(),a.end(),0);
        int nc=f->rec_length.size(),w=K+1,F=2*K+1,np=pa.size(),nq=qa.size();
        re.assign(size_t(nc)*w,0); im.assign(size_t(nc)*w,0);
        for(int i=0;i<nc;++i) re[size_t(i)*w]=f->rec_length[i];
        for(auto& e:f->rec) {
            powers(e.time,phase.size()-1);
            if(nx) add(cut,f->g[e.c]);
            if(!np || (e.a==e.b && e.va==e.vb)) continue;
            double *ra=&re[size_t(e.a)*w],*ia=&im[size_t(e.a)*w],*rb=&re[size_t(e.b)*w],*ib=&im[size_t(e.b)*w];
            for(int n=1;n<w;++n) {                      // segment a ends here, segment b starts
                double h=beta/(2*M_PI*n),x=h*phase[n].imag(),y=-h*phase[n].real();
                ra[n]+=e.va*x; ia[n]+=e.va*y; rb[n]-=e.vb*x; ib[n]-=e.vb*y;
            }
        }
        P.assign(np,0); T.assign(nq,0);
        zr.resize(F*B); zi.resize(F*B); pr.resize(np*B); pi.resize(np*B);
        if(np) for(int c0=0;c0<nc;c0+=B) {
            int nk=std::min(B,nc-c0);
            for(int n=0;n<w;++n) for(int x=0;x<B;++x) {
                double u=x<nk?re[size_t(c0+x)*w+n]:0,v=x<nk?im[size_t(c0+x)*w+n]:0;
                zr[(K+n)*B+x]=zr[(K-n)*B+x]=u; zi[(K+n)*B+x]=v; zi[(K-n)*B+x]=-v;
            }
            for(int j=0;j<np;++j) {
                const double *__restrict a1=&zr[pa[j]*B],*__restrict a2=&zi[pa[j]*B],*__restrict b1=&zr[pb[j]*B],*__restrict b2=&zi[pb[j]*B];
                double *__restrict c1=&pr[j*B],*__restrict c2=&pi[j*B],u=0,v=0;
                for(int x=0;x<B;++x) { c1[x]=a1[x]*b1[x]-a2[x]*b2[x]; c2[x]=a1[x]*b2[x]+a2[x]*b1[x]; u+=c1[x]; v+=c2[x]; }
                P[j]+=cplx(u,v);
            }
            for(int j=0;j<nq;++j) {
                const double *__restrict a1=&pr[qa[j]*B],*__restrict a2=&pi[qa[j]*B],*__restrict b1=&pr[qb[j]*B],*__restrict b2=&pi[qb[j]*B];
                double u=0;
                for(int x=0;x<B;++x) u+=a1[x]*b1[x]-a2[x]*b2[x];
                T[j]+=u;
            }
        }
        // Independent signs s_c with zero mean: <s s> pairs clusters, <s s s s> = three pairings - 2 (all four equal)
        for(size_t i=0;i<moments.size();++i) {
            auto& m=moments[i];
            if(!m.cluster || m.nz%2) continue;           // an odd number of Z_flip averages to zero
            cplx v=1;
            if(m.nz==2) v=P[m.pair[0]];
            if(m.nz==4) v=P[m.pair[0]]*P[m.pair[1]]+P[m.pair[2]]*P[m.pair[3]]+P[m.pair[4]]*P[m.pair[5]]-2*T[m.quad];
            if(!m.x.empty()) v*=tagged(cut,m.x);
            sum[moments.size()+i]+=v.real();
        }
    }
    void end_bin(long per) {
        for(size_t i=0;i<sum.size();++i) sum[i]=i<moments.size() || moments[i-moments.size()].cluster?sum[i]/per:NAN;
        if(fwrite(sum.data(),sizeof(double),sum.size(),out)!=sum.size() || fflush(out)) die("cannot write the --multi file");
        std::fill(sum.begin(),sum.end(),0);
    }
};
