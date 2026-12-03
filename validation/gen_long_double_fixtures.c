// Generates crates/treewas/tests/fixtures/rstats/long_double_vectors.txt.gz: sums of random doubles accumulated in x87 long double (as R colSums/sum),
// to validate rstats::LongDouble.  Run:  gcc -O0 -o ld validation/gen_long_double_fixtures.c && ./ld | gzip -9 > crates/treewas/tests/fixtures/rstats/long_double_vectors.txt.gz
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
// generate random sequences, print sums as hex bits
static uint64_t s=88172645463325252ULL;
static uint64_t rnd(){ s^=s<<13; s^=s>>7; s^=s<<17; return s; }
int main(){
  for(int t=0;t<800;t++){
    int n = 1 + rnd()%80; int mode = rnd()%4;
    long double acc=0; printf("%d",n);
    for(int i=0;i<n;i++){
      double x = (double)(rnd()>>11)/9007199254740992.0; // [0,1)
      if(mode==1) x = x*x*x;
      if(mode==2) x = (x-0.5)*1e-3 * (1<<(rnd()%20));
      if(mode==3) x = (1.0-x)*(1.0/3.0);
      if(rnd()%3==0) x=-x;
      printf(" %016llx", *(unsigned long long*)&x);
      acc += x;
    }
    double r=(double)acc; printf(" = %016llx\n", *(unsigned long long*)&r);
  }
}
