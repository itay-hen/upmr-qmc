#include "spin_half.hpp"
#include <cmath>
#include <ctime>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace pmr37;

int main(int argc,char** argv) {
    if(argc!=5 && argc!=6) return 1;
    const bool signed_bond=argc==6 && std::string(argv[5])=="signed";
    int arm=std::stoi(argv[1]), n=std::stoi(argv[2]), count=std::stoi(argv[3]);
    auto seed=std::stoull(argv[4]);
    if(n<3 || arm< -1 || arm>int(Move::mixture)+5) return 1;
    SpinModel m(n);
    for(int i=0;i<n;i++){
        int j=(i+1)%n;
        m.diagonal.push_back({-.68-.04*(i%3),{i,j}});
        m.diagonal.push_back({.18-.13*(i%3),{i}});
        m.hop({i},-.85-.07*(i%3));
        double sign=signed_bond && i==0 ? -1. : 1.;
        m.hop({i,j},-.46*sign);
        // -0.16 YY is +0.16 ZZ on the departure state, then XX.
        m.hopping.back().push_back({.16*sign,{i,j}});
    }
    const double b=1.15;
    SpinHalf s(m,b,-1,seed);
    std::mt19937_64 gen(seed+100000);
    const Move background[]={Move::basis,Move::swap,Move::pair,Move::subcycle};
    int changed=0;
    int method=arm-int(Move::mixture);
    // The two opt-in kernels follow the host comparison arms in the CSV.
    if(method>3) { arm-=3; method=0; }
    std::unique_ptr<Proposal> old;
    std::unique_ptr<SpinHalf> spin;
    if(method==1) {
        std::vector<Shift> labels;
        for(auto sites:m.flips) {
            Shift v;
            for(int j:sites) v.push_back({j,1});
            labels.push_back(v);
        }
        old.reset(new Proposal(List(n,2),labels));
    } else if(method>1) spin.reset(new SpinHalf(m,b));
    auto sweep=[&](bool inspect){
        // Host replay benchmark. Seven ordinary attempts followed by
        // one imported transition, with identical host and measurements.
        if(method>0) {
            for(int j=0;j<7;++j) s.step(background[gen()%4]);
            auto root=s.state(),word=s.word();
            double ratio;
            if(old) {
                if(!old->draw(root,word,gen(),ratio)) return;
                auto z=s.state(),w=s.word();
                double before=s.log_weight();
                if(!s.load(root,word)) return;
                if(std::log(std::generate_canonical<double,53>(gen))>=s.log_weight()-before+ratio) {
                    if(!s.load(z,w)) throw std::runtime_error("failed rollback");
                    return;
                }
            } else {
                if(!spin->draw(root,word,gen(),ratio,method==3?Move::timed:Move::mixture)) return;
                if(!s.load(root,word)) throw std::runtime_error("unsupported endpoint");
            }
            if(inspect) ++changed;
            return;
        }
        if(arm==int(Move::mixture)){
            List z,w;
            if(inspect){z=s.state();w=s.word();}
            for(int j=0;j<7;++j) s.step();
            if(inspect && (z!=s.state() || w!=s.word())) ++changed;
            return;
        }
        for(int j=0;j<6;++j) s.step(background[gen()%4]);
        if(arm==int(Move::rotation)) s.step(Move::worm);
        List z,w;
        if(inspect){z=s.state();w=s.word();}
        s.step(arm<0 ? background[gen()%4] : Move(arm));
        if(inspect && (z!=s.state() || w!=s.word())) ++changed;
    };
    for(int i=0;i<4000;++i) {
        sweep(true);
        if(i%79==0 && !(s.check()<1e-7)) return 2;
    }
    std::vector<double> values(size_t(count)*4);
    auto start=std::clock();
    for(int i=0;i<count;++i) {
        sweep(false);
        if(!s.closed()) continue;
        auto phase=s.phase();
        double sign=signed_bond && phase.real()<0 ? -1. : 1.;
        if(std::abs(phase-std::complex<double>(sign,0))>1e-7) return 3;
        double q=s.word().size(), d=s.diagonal(), e=d-q/b;
        values[4*i]=sign*e;
        values[4*i+1]=signed_bond ? sign : s.energy2();
        values[4*i+2]=sign*(2*s.state()[0]-1);
        values[4*i+3]=sign*q;
    }
    double elapsed=double(std::clock()-start)/CLOCKS_PER_SEC;
    if(!(s.check()<1e-7)) return 4;
    double summary[]={elapsed,double(changed)};
    std::cout.write((char*)summary,sizeof summary);
    std::cout.write((char*)values.data(),values.size()*sizeof(double));
}
