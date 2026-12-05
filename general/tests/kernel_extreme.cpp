#include "../divdiff.hpp"
#include <cstdio>
#include <vector>
#include <random>
int main(int argc,char**argv){ divdiff_init(); std::mt19937_64 rng(atoi(argv[1]));
  int q=atoi(argv[2]); double beta=atof(argv[3]), spread=atof(argv[4]);
  std::vector<double> E(q+1); for(auto&x:E) x=spread*(int(rng()%7)-3)/3.0;
  divdiff D(16,4); for(int i=0;i<=q;i++) D.AddElement(-beta*E[i]);
  for(int k=0;k<30;k++){ int j=rng()%(q+1); double v=-beta*E[j]; D.RemoveValue(v); D.AddElement(v);}
  printf("%.15g\n", D.divdiffs[q].logabs()-std::lgamma(q+1.0)+q*std::log(beta));
  for(double e:E) printf("%.17g ",e); printf("\n"); }
