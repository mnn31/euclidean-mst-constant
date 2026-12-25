/* Outward rounding without changing the rounding mode.
   All arithmetic runs in the default round-to-nearest mode.  The result r of one IEEE operation is within half an
   ulp of the exact value, so up(r) = nextafter(r, +inf) is >= the exact value and dn(r) = nextafter(r, -inf) is
   <= it.  No fesetround is used, so no compiler optimisation can mix rounding modes.  (GCC 13 at -O2 with
   -frounding-math was seen to reuse a division across fesetround calls, and to drop volatile locals inside
   OpenMP regions.)  Build with -ffp-contract=off, so that no a*b+c is fused before up/dn sees it.
   The fast path steps the bit pattern of a positive normal double; every other case calls nextafter. */
#include <math.h>
#include <stdint.h>
#include <string.h>
static inline double up(double x){ if(x>0x1p-1000 && x<0x1p1000){ uint64_t u; memcpy(&u,&x,8); u++; memcpy(&x,&u,8); return x; } return nextafter(x, INFINITY); }
static inline double dn(double x){ if(x>0x1p-1000 && x<0x1p1000){ uint64_t u; memcpy(&u,&x,8); u--; memcpy(&x,&u,8); return x; } return nextafter(x,-INFINITY); }
