#include "spin_half.hpp"
#include <bitset>
#include <cmath>
#include <iostream>
#include <numeric>
using namespace pmr37;
using C=std::complex<double>;
void require(bool ok){ if(!ok) throw std::runtime_error("spin check failed"); }
int main(){
    // Matrix elements on arrival. A Y hop changes sign when the bit
    // is moved back to the departing state.
    std::bitset<2> p[]={1,2,3}, dz[]={0}, hz[3][1]={{1},{0},{0}};
    int sizes[]={1,1,1};
    double d0[]={0.};
    C c[3][1]={{C(0,-1)},{1.},{1.}};
    auto model=spin_model(2,3,p,1,dz,d0,sizes,hz,c);
    require(!model.is_real());
    SpinHalf s(model,1.);
    require(s.load({0,0},{0,1,2}));
    require(std::abs(s.phase()-C(0,1))<1e-12);
    require(std::abs(s.log_weight()+std::log(6.))<1e-12);
    require(!s.load({0,1},{0}) && !s.load({0,0},{-1,-1}));
    require(s.closed() && s.word()==List({0,1,2}));
    auto t=s.times();
    require(t.size()==3 && t[0]>=0 && t[0]<=t[1] && t[1]<=t[2] && t[2]<=1);
    // A diagonal table on discontiguous sites extending beyond two lanes.
    SpinModel wide(129);
    wide.diagonal_table({128,63},{.5,-1.5,2.5,-3.});
    wide.hop({0,64,128},-1.);
    SpinHalf a(wide,.6);
    List z(129);
    z[128]=1;
    require(a.load(z,{0,0}) && a.diagonal()==2.5 && a.check()<1e-9);
    z[63]=1;
    require(a.load(z,{0,0}) && a.diagonal()==-3. && a.check()<1e-9);
    // Fixed one-particle XX sector, with exact matrix-element zeros.
    SpinModel xx(3);
    for(int i=0;i<3;i++){
        int j=(i+1)%3;
        xx.hop({i,j},-.5);
        xx.hopping.back().push_back({.5,{i,j}});
    }
    SpinHalf b(xx,.9,1,11);
    require(!b.load({1,0,0},{1,1}) && !b.load({0,0,0},{}));
    int visited=0;
    for(int k=0;k<12000;k++){
        b.step();
        require(std::accumulate(b.state().begin(),b.state().end(),0)==1);
        if(k%37==0) require(b.check()<1e-8);
        if(b.closed()) for(int i=0;i<3;i++) visited|=b.state()[i]<<i;
    }
    require(visited==7);
    // Check the proposal ratio against the physical divided difference
    // on the simplest nontrivial walk, with a nonunit hopping amplitude.
    SpinModel one(1);
    one.hop({0},-.37);
    SpinHalf u(one,1.7);
    int insertions=0;
    for(int k=1;k<=1000;k++){
        List r={0},w;
        double lr;
        if(!u.draw(r,w,k,lr,Move::pair)) continue;
        require(w==List({0,0}));
        require(std::abs(lr-std::log(2/std::pow(.37*1.7,2)))<1e-9);
        ++insertions;
    }
    require(insertions>0);
    std::cout<<"PASS phase, time lift, 129 spins, fixed particle number, forbidden hops, physical ratio\n";
}
