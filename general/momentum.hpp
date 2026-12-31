#pragma once
#include "flip_cluster.hpp"
#include <cstdint>

// Momentum- and frequency-resolved susceptibilities for --timed on a periodic grid (--grid, see flip/README.md).
// Component i sits at the mixed-radix coordinates of i, last coordinate fastest. With r_i the position of i:
//   ZZ(k,n) = |sum_i e^{-i k r_i} int_0^beta Z_i(tau) e^{i w_n tau} dtau|^2 / (beta N)
//   XX(k,n) = (|sum_hops e^{i w_n tau - i k r} / g|^2 - sum_hops 1/g^2) / (beta N)
struct Momentum {
    using V=std::vector<int>;
    using C=std::vector<cplx>;
    const FlipCluster& f;
    V dims,freqs;
    int n,nw;
    double beta;
    std::vector<C> z,x;                    // [frequency][site]
    std::vector<double> sum,start,phases;  // sum: [operator][frequency][momentum] of the current bin
    std::vector<C> root;                   // per dimension: e^{-2 pi i j/L}
    C line,tmp;
    FILE* out=nullptr;
    Momentum(const FlipCluster& a,const V& d,const V& w,double b,const std::string& file,int nbins,long per)
        :f(a),dims(d),freqs(w),n(a.n),nw(w.size()),beta(b) {
        long size=1;
        for(int L:dims) { if(L<1 || L>n) die("bad --grid"); size*=L; if(size>n) break; }
        if(dims.empty() || size!=n) die("--grid must have as many sites as there are components");
        for(int i=0;i<n;++i) if(f.cutlab[i]<0) die("--grid needs a cut label on every component");
        if(freqs.empty()) die("bad --grid-freq");
        for(int k:freqs) if(k<0) die("bad --grid-freq");
        z.assign(nw,C(n)); x=z; sum.assign(2*size_t(nw)*n,0); start.assign(n,0);
        for(int L:dims) {
            C r(L);
            for(int j=0;j<L;++j) r[j]=std::polar(1.0,-2*M_PI*j/L);
            root.push_back(r);
        }
        out=fopen(file.c_str(),"wb");
        if(!out) die("cannot write "+file);
        // Text line, then for every bin float32 [operator Z,X][frequency][momentum], momentum indexed like sites.
        fprintf(out,"UPMR-GRID 1 beta %.17g sweeps_per_bin %ld bins %d dims",beta,per,nbins);
        for(int L:dims) fprintf(out," %d",L);
        fprintf(out," freqs");
        for(int k:freqs) fprintf(out," %d",k);
        fprintf(out,"\n");
    }
    ~Momentum() { if(out) fclose(out); }
    Momentum(const Momentum&)=delete;
    // Discrete Fourier transform of one line: radix 2 while the length is even, direct sums for the odd part.
    void fft(cplx* a,cplx* b,int L,int stride,const C& r) {
        if(L%2) {
            if(L==1) return;
            for(int k=0;k<L;++k) { b[k]=0; for(int j=0;j<L;++j) b[k]+=a[j]*r[size_t(j)*k%L*stride]; }
            std::copy(b,b+L,a);
            return;
        }
        int h=L/2;
        for(int j=0;j<h;++j) { b[j]=a[2*j]; b[h+j]=a[2*j+1]; }
        fft(b,a,h,2*stride,r); fft(b+h,a+h,h,2*stride,r);
        for(int k=0;k<h;++k) { cplx t=r[size_t(k)*stride]*b[h+k]; a[k]=b[k]+t; a[k+h]=b[k]-t; }
    }
    void transform(C& a) {
        int stride=n;
        for(size_t d=0;d<dims.size();++d) {
            int L=dims[d]; stride/=L;
            line.resize(L); tmp.resize(L);
            for(int i=0;i<n;++i) if(i/stride%L==0) {
                for(int j=0;j<L;++j) line[j]=a[i+j*stride];
                fft(line.data(),tmp.data(),L,1,root[d]);
                for(int j=0;j<L;++j) a[i+j*stride]=line[j];
            }
        }
    }
    void measure(const V& r,const FlipCluster::Path& path) {
        for(int w=0;w<nw;++w) { std::fill(z[w].begin(),z[w].end(),0); std::fill(x[w].begin(),x[w].end(),0); }
        std::fill(start.begin(),start.end(),0);
        V s=r;
        double hop2=0;
        const double w1=2*M_PI/beta;
        for(auto& e:path) {
            int c=f.cutof[e.t];
            double g=c>=0?1/f.g[c]:0;
            hop2+=g*g;
            for(int w=0;w<nw;++w) {
                cplx ph=freqs[w]?std::polar(1.0,freqs[w]*w1*e.time):cplx(1);
                if(c>=0) x[w][c]+=g*ph;
                for(auto d:f.m.labels[e.t].disp) {
                    int i=d.first,v=2*s[i]-1;       // every component is a two-level spin, so the hop flips it
                    // int Z e^{iw tau}: a jump v -> -v at time t adds 2 v e^{iwt}/(iw); at n=0 add the finished segment
                    if(freqs[w]) z[w][i]+=2.0*v*ph/cplx(0,freqs[w]*w1);
                    else z[w][i]+=v*(e.time-start[i]);
                }
            }
            for(auto d:f.m.labels[e.t].disp) start[d.first]=e.time;
            f.m.apply(e.t,s.data());
        }
        for(int w=0;w<nw;++w) {
            if(!freqs[w]) for(int i=0;i<n;++i) z[w][i]+=(2*s[i]-1)*(beta-start[i]);
            transform(z[w]); transform(x[w]);
            double* a=&sum[size_t(w)*n]; double* b=&sum[size_t(nw+w)*n];
            for(int k=0;k<n;++k) { a[k]+=std::norm(z[w][k])/(beta*n); b[k]+=(std::norm(x[w][k])-hop2)/(beta*n); }
        }
    }
    void end_bin(long per) {
        std::vector<float> v(sum.size());
        for(size_t i=0;i<v.size();++i) v[i]=sum[i]/per;
        if(fwrite(v.data(),sizeof(float),v.size(),out)!=v.size() || fflush(out)) die("cannot write the --grid file");
        std::fill(sum.begin(),sum.end(),0);
    }
};
