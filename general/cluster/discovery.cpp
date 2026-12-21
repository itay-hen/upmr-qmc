#include "../cluster.hpp"
#include <cassert>
#include <iostream>

// A chain of pairs with two pairwise supports and a four-site support per link.
// No geometry or preferred map is supplied to SpaceTime.
static void check(int length, int budget, bool exhaustive) {
    Model m;
    m.comps.assign(2*length,Comp{'S',2,0,.5});
    for(int i=0;i<2*length-2;i+=2) {
        for(int j=i;j<i+2;++j)
            m.rawH.push_back({-1.,{{O_X,j},{O_X,j+2}},"two"});
        m.rawH.push_back({-1.,{{O_X,i},{O_X,i+1},{O_X,i+2},{O_X,i+3}},"four"});
    }
    m.finalize();
    Sampler s(m,1.,42);
    Trajectory t(s,16,1.);
    SpaceTime original(t,false,128,budget,false), refined(t,false,128,budget);
    assert(!refined.partial_menu && refined.menu.size()==3);
    assert(refined.searched < budget);
    if(exhaustive) {
        assert(original.searched < budget && original.menu.size()==refined.menu.size());
        for(size_t i=0;i<original.menu.size();++i) {
            assert(original.menu[i].p==refined.menu[i].p);
            assert(original.menu[i].label==refined.menu[i].label);
        }
    } else {
        assert(original.searched==budget && original.menu.size()<refined.menu.size());
    }
    std::cout<<"length "<<length<<" degree nodes/maps "<<original.searched<<"/"<<original.menu.size()
             <<" refined "<<refined.searched<<"/"<<refined.menu.size()<<std::endl;
}
int main() {
    divdiff_init();
    check(8,50000,true);
    check(64,500,false);
}
