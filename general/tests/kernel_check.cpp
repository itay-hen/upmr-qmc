// Compares the incremental divided-difference engine (divdiff.hpp) with the balanced Opitz kernel (edd.h).
#include "../divdiff.hpp"
#include "../edd.h"
#include <random>
#include <vector>
#include <cstdio>
int main(){
  divdiff_init(); std::mt19937_64 rng(5); double worst=0; int nt=0;
  for (int trial=0; trial<400; trial++){
    int q = 1 + rng()%420; double beta = std::vector<double>{0.5,2,5,10,20}[rng()%5];
    double spread = std::vector<double>{0.1,1,5,20}[rng()%4]; if (beta*spread>150) spread=150/beta;
    int ndist = 1 + rng()%8; std::vector<double> lev(ndist); for(auto&x:lev) x = spread*std::uniform_real_distribution<double>(-1,1)(rng);
    std::vector<double> E(q+1); for(auto&x:E) x = lev[rng()%ndist];
    double ref = log_edd(E, beta);
    divdiff D(16, 4);  // grows itself
    std::vector<double> u(q+1); for(int i=0;i<=q;i++) u[i] = -beta*E[i];
    // incremental adds, then random removals and re-adds
    for(int i=0;i<=q;i++) D.AddElement(u[i]);
    for(int k=0;k<20 && q>2;k++){ int j=rng()%(q+1); double v=u[j]; D.RemoveValue(v); D.AddElement(v); }
    double lg = D.divdiffs[q].logabs() - std::lgamma(q+1.0) + q*std::log(beta);
    double err = std::fabs(lg-ref)/std::max(1.0,std::fabs(ref));
    worst = std::max(worst, err); nt++;
    if (err > 1e-9) printf("q=%d beta=%g spread=%g ref=%.12g got=%.12g\n", q, beta, spread, ref, lg);
  }
  printf("trials %d worst relative error in log|F| = %.3g\n", nt, worst);
}
