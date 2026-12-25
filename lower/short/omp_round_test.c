/* Reproducer: GCC 13.3, gcc -O2 -frounding-math -fopenmp omp_round_test.c.  Inside the parallel region the two
   divisions under FE_DOWNWARD and FE_UPWARD come out equal (one division, reused), although the operands are
   volatile.  The serial block below gives the two different results, as it should. */
#include <stdio.h>
#include <fenv.h>
int main(){
  #pragma omp parallel num_threads(2)
  { volatile double one=1.0, three=3.0, d, u;
    fesetround(FE_DOWNWARD); d=one/three; int m1=fegetround();
    fesetround(FE_UPWARD); u=one/three; int m2=fegetround();
    #pragma omp critical
    printf("down %a up %a modes %d %d (DOWN=%d UP=%d)\n",(double)d,(double)u,m1,m2,FE_DOWNWARD,FE_UPWARD); }
  { volatile double one=1.0, three=3.0, d, u;
    fesetround(FE_DOWNWARD); d=one/three; fesetround(FE_UPWARD); u=one/three; printf("serial down %a up %a\n",(double)d,(double)u); }
}
