// log_dd (opitz.hpp, double precision) against the Gupta-Barash-Hen engine (divdiff.hpp), including extreme ranges.
#include "../divdiff.hpp"
#include "../opitz.hpp"
#include <random>
#include <chrono>
int main(){
  divdiff_init(); std::mt19937_64 rng(7); double worst=0; OpitzScratch W; double t_o=0, t_g=0;
  for (int trial=0; trial<3000; trial++){
    int q = 1 + rng()%500; double beta = std::vector<double>{0.1,1,4,10,30,100}[rng()%6];
    double spread = std::vector<double>{0.01,0.5,3,10,40}[rng()%5];
    int nd = 1 + rng()%12; std::vector<double> lev(nd); for(auto&x:lev) x = spread*std::uniform_real_distribution<double>(-1,1)(rng);
    std::vector<double> E(q+1); for(auto&x:E) x = lev[rng()%nd];
    auto t0=std::chrono::steady_clock::now();
    double a = log_dd(&E[0], q+1, beta, W);
    auto t1=std::chrono::steady_clock::now();
    divdiff D(16,4); std::vector<double> u(q+1); for(int i=0;i<=q;i++) u[i]=-beta*E[i]; D.Build(&u[0], q+1);
    double b = D.divdiffs[q].logabs()-std::lgamma(q+1.0)+q*std::log(beta);
    auto t2=std::chrono::steady_clock::now();
    t_o += std::chrono::duration<double>(t1-t0).count(); t_g += std::chrono::duration<double>(t2-t1).count();
    double err = std::fabs(a-b)/std::max(1.0,std::fabs(b)); worst=std::max(worst,err);
    if (err>1e-10) printf("q=%d beta=%g spread=%g opitz=%.14g gbh=%.14g\n",q,beta,spread,a,b);
  }
  printf("3000 trials (q<=500, beta*spread<=8000): worst relative difference %.2e; time opitz %.3fs, gbh full build %.3fs\n", worst, t_o, t_g);
}
