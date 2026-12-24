/* Float Monte Carlo of the C_3 and C_4 tail terms (not a certificate).
   C_k(r) = (1/k) P_Palm(|C(0)| = k) in the graph of edges < r on a unit-intensity Poisson process in the plane.
   Scaling w = y / r:  T_k = int_R^{12/5} C_k(r) dr = (1/(k (k-1)!)) int 1{conn_1(0,w)} G_{2k-2}(A(0,w)) dw,
   A = area of the union of unit discs, G_m(A) = int_R^{12/5} rho^m e^{-A rho^2} d rho.
   Root decompositions (mass transport):
     k = 3: int 1{conn} = int_{|w1|,|w2|<1} (1 + 2 1{|w1-w2|>1})          (triangle, or path with 0 in the middle)
     k = 4: int 1{conn} = 4 int 1{MST = star at 0} + 2 * 3! int_{roles a,b,c} 1{MST = path a-0-b-c}  (labelled integral = 3! x role integral)
   Also reports the "tree bound" A <= pi + sum over MST edges of h(d), h(d) = pi - lens(d), for k = 4. */
#include "../d3steiner/rej3d_funcs.h"
#include <stdio.h>
#include <stdlib.h>
static double Rlo = 1.13, Rhi = 2.4;
static double G(int m, double A) { int n = 400; double h = (Rhi - Rlo) / n, s = 0;   /* Simpson */
  for (int i = 0; i <= n; i++) { double r = Rlo + i * h, f = pow(r, m) * exp(-A * r * r); s += f * ((i == 0 || i == n) ? 1 : (i % 2 ? 4 : 2)); }
  return s * h / 3; }
/* G tables for speed: A in [pi, 4 pi] */
static double GT[2][30001]; static double A0 = 3.14159265358979, dA = 3 * 3.14159265358979 / 30000;
static double Gi(int which, double A) { double x = (A - A0) / dA; int i = (int)x; if (i < 0) i = 0; if (i >= 30000) i = 29999; double f = x - i; return GT[which][i] * (1 - f) + GT[which][i + 1] * f; }
static double lensA(double d) { return d >= 2 ? 0 : 2 * acos(d / 2) - d / 2 * sqrt(4 - d * d); }
static double uarea(int n, double *x, double *y) { double r[8]; for (int i = 0; i < n; i++) r[i] = 1; return union_area(n, x, y, r); }
static void udisc(double *x, double *y) { double a, b; do { a = 2 * U01() - 1; b = 2 * U01() - 1; } while (a * a + b * b >= 1); *x = a; *y = b; }
static double D(double ax, double ay, double bx, double by) { return hypot(ax - bx, ay - by); }
int main(int argc, char **argv) {
  long N = atol(argv[1]); rs += atol(argv[2]) * 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i <= 30000; i++) { GT[0][i] = G(4, A0 + i * dA); GT[1][i] = G(6, A0 + i * dA); }
  double s3 = 0, s3q = 0;
  for (long k = 0; k < N; k++) { double x[3] = {0}, y[3] = {0}; udisc(&x[1], &y[1]); udisc(&x[2], &y[2]);
    double w = (D(x[1], y[1], x[2], y[2]) > 1 ? 3 : 1) * Gi(0, uarea(3, x, y)) * M_PI * M_PI; s3 += w; s3q += w * w; }
  double m3 = s3 / N / 6, e3 = sqrt((s3q / N - (s3 / N) * (s3 / N)) / N) / 6;
  double ss = 0, ssq = 0, st = 0, sp = 0, spq = 0, spt = 0, s3b = 0, sp3 = 0;
  for (long k = 0; k < N; k++) {
    /* star at 0: three leaves uniform in the unit disc; MST = star iff |wi - wj| > max(|wi|, |wj|) */
    double x[4] = {0}, y[4] = {0}; for (int i = 1; i < 4; i++) udisc(&x[i], &y[i]);
    int ok = 1; for (int i = 1; i < 4 && ok; i++) for (int j = i + 1; j < 4; j++) if (!(D(x[i], y[i], x[j], y[j]) > fmax(hypot(x[i], y[i]), hypot(x[j], y[j])))) { ok = 0; break; }
    if (ok) { double w = Gi(1, uarea(4, x, y)) * M_PI * M_PI * M_PI, Ab = M_PI; for (int i = 1; i < 4; i++) Ab += M_PI - lensA(hypot(x[i], y[i]));
      ss += w; ssq += w * w; st += Gi(1, Ab) * M_PI * M_PI * M_PI; s3b += Gi(1, uarea(3, x, y) + M_PI - lensA(hypot(x[3], y[3]))) * M_PI * M_PI * M_PI; }
    /* path a - 0 - b - c: a, b uniform in the unit disc, c = b + uniform unit disc. MST = path iff
       |ab| > max(|a|,|b|), |0c| > max(|b|,|bc|), |ac| > max(|a|,|b|,|bc|) */
    double ax, ay, bx, by, cx, cy, ux, uy; udisc(&ax, &ay); udisc(&bx, &by); udisc(&ux, &uy); cx = bx + ux; cy = by + uy;
    double ra = hypot(ax, ay), rb = hypot(bx, by), rc = hypot(ux, uy);
    if (D(ax, ay, bx, by) > fmax(ra, rb) && hypot(cx, cy) > fmax(rb, rc) && D(ax, ay, cx, cy) > fmax(fmax(ra, rb), rc)) {
      double X[4] = {0, ax, bx, cx}, Y[4] = {0, ay, by, cy};
      double w = Gi(1, uarea(4, X, Y)) * M_PI * M_PI * M_PI; sp += w; spq += w * w;
      { double X3[3] = {0, ax, bx}, Y3[3] = {0, ay, by}; sp3 += Gi(1, uarea(3, X3, Y3) + M_PI - lensA(rc)) * M_PI * M_PI * M_PI; }
      spt += Gi(1, M_PI + (M_PI - lensA(ra)) + (M_PI - lensA(rb)) + (M_PI - lensA(rc))) * M_PI * M_PI * M_PI; } }
  double ms = ss / N, mp = sp / N, es = sqrt((ssq / N - ms * ms) / N), ep = sqrt((spq / N - mp * mp) / N);
  double T4 = (4 * ms + 12 * mp) / 24, E4 = sqrt(16 * es * es + 144 * ep * ep) / 24, T4t = (4 * st / N + 12 * spt / N) / 24;
  printf("N=%ld  T3 = %.8f +- %.8f   T4 = %.8f +- %.8f  (star part %.8f, path part %.8f)   T4 tree-bound = %.8f  T4 (3-disc + leaf) bound = %.8f\n",
         N, m3, e3, T4, E4, 4 * ms / 24, 12 * mp / 24, T4t, (4 * s3b / N + 12 * sp3 / N) / 24);
  return 0; }
