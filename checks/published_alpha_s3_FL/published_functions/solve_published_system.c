/* solve_published_system.c: solves the published system along the path */
/* solve_published_system.c (2026-12-31) = y204_solve.c in two stages (kernel tables per piece in parallel jobs; iteration in 80-bit precision with residual corrections in quadruple precision)
   usage: y213_solve <in> <out> <nodes> kern <k> <n> <dir> | y213_solve <in> <out> <nodes> run 0 0 <dir>;  y204_solve.c: Y' = (x' Ax + z' Az) Y along a piecewise straight path in the segment parameter s (complex detours around real poles),
   x = xP + s dx, z = zP + s dz; quadruple precision; per piece: Chebyshev nodes and Picard iteration with the cumulative integration matrix.
   input file (text): see prepare_published_system.py.  usage: y204_solve <in> <out> <nodes>.  gcc -O2 -fopenmp y204_solve.c -lquadmath -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <quadmath.h>
#include <omp.h>
long double cabsl(long double _Complex);
typedef __float128 Q; typedef __complex128 C;
typedef long double L; typedef _Complex long double CL; typedef struct { int a, b; Q c; } T3;
static int cmp3(const void *x, const void *y) { const T3 *p = x, *q = y; return p->a != q->a ? p->a - q->a : p->b - q->b; }
static char buf[1 << 16];
static Q rq(FILE *f) { if (fscanf(f, "%65535s", buf) != 1) { puts("FAIL: input ended"); exit(1); } return strtoflt128(buf, NULL); }
static long rl(FILE *f) { long v; if (fscanf(f, "%ld", &v) != 1) { puts("FAIL: input ended"); exit(1); } return v; }
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int m = atoi(argv[3]); double t0 = omp_get_wtime();
  Q xP = rq(f), dx = rq(f), zP = rq(f), dz = rq(f); long N = rl(f), nk = rl(f), np = rl(f), nt = rl(f), nd = rl(f), npc = rl(f), dmax = rl(f);
  C *Y = malloc(N * sizeof(C)); for (long i = 0; i < N; i++) { Q a = rq(f), b = rq(f); Y[i] = a + b * 1.0iQ; }
  long *po = malloc((np + 1) * 8), *kn = malloc(nk * 8), *kd = malloc(nk * 8); int *e1 = malloc(nt * 4), *e2 = malloc(nt * 4); Q *cf = malloc(nt * sizeof(Q));
  po[0] = 0; for (long i = 0, c = 0; i < np; i++) { long n = rl(f); for (long j = 0; j < n; j++, c++) { e1[c] = rl(f); e2[c] = rl(f); cf[c] = rq(f); } po[i + 1] = c; }
  for (long i = 0; i < nk; i++) { kn[i] = rl(f); kd[i] = rl(f); }
  long *ro = malloc((N + 1) * 8), *di = malloc(nd * 8), *dk = malloc(nd * 8); int *da = malloc(nd * 4); Q *dw = malloc(nd * sizeof(Q));
  ro[0] = 0; for (long i = 0, c = 0; i < N; i++) { long n = rl(f); for (long j = 0; j < n; j++, c++) { da[c] = rl(f); di[c] = rl(f); dk[c] = rl(f); dw[c] = rq(f); } ro[i + 1] = c; }
  C *pc = malloc((npc + 1) * sizeof(C)); for (long i = 0; i <= npc; i++) { Q a = rq(f), b = rq(f); pc[i] = a + b * 1.0iQ; }
  fclose(f); printf("input read %.0f s; threads %d\n", omp_get_wtime() - t0, omp_get_max_threads()); fflush(stdout);
  /* Chebyshev first-kind nodes on tau in [0,1], cumulative matrix QQ, end weights wE */
  Q *tau = malloc(m * sizeof(Q)), *QQ = calloc(m * m, sizeof(Q)), *wE = calloc(m, sizeof(Q)), *xn = malloc(m * sizeof(Q));
  for (int i = 0; i < m; i++) { xn[i] = cosq(M_PIq * (2 * i + 1) / (2 * m)); tau[i] = (1 + xn[i]) / 2; }
  for (int j = 0; j < m; j++) { Q *a = calloc(m + 2, sizeof(Q)), *c = calloc(m + 2, sizeof(Q)); Q th = M_PIq * (2 * j + 1) / (2 * m);
    for (int k = 0; k < m; k++) a[k] = (k ? 2.0Q : 1.0Q) / m * cosq(k * th);
    for (int k = 1; k <= m; k++) c[k] = ((k == 1 ? 2 * a[0] : a[k - 1]) - (k + 1 < m ? a[k + 1] : 0)) / (2 * k);
    Q s = 0; for (int k = 1; k <= m; k++) s += (k % 2 ? -1 : 1) * c[k]; c[0] = -s;
    for (int i = 0; i < m; i++) { Q v = 0; for (int k = 0; k <= m; k++) v += c[k] * cosq(k * M_PIq * (2 * i + 1) / (2 * m)); QQ[i * m + j] = v / 2; }
    Q v = 0; for (int k = 0; k <= m; k++) v += c[k]; wE[j] = v / 2; free(a); free(c); }
  int kern = !strcmp(argv[4], "kern"); long k0 = atol(argv[5]), kst = atol(argv[6]); char fn[4096];
  C *K = malloc(nk * m * sizeof(C)); Q worst = 0;
  if (kern) {
    { T3 *t = malloc(nt * sizeof(T3)); for (long c = 0; c < nt; c++) { t[c].a = e1[c]; t[c].b = e2[c]; t[c].c = cf[c]; }          /* terms of a polynomial ordered by the first power */
#pragma omp parallel for schedule(dynamic, 256)
      for (long i = 0; i < np; i++) qsort(t + po[i], po[i + 1] - po[i], sizeof(T3), cmp3);
      for (long c = 0; c < nt; c++) { e1[c] = t[c].a; e2[c] = t[c].b; cf[c] = t[c].c; } free(t); }
    for (long p = k0 - 1; p < npc; p += kst) { C s0 = pc[p], ds = pc[p + 1] - pc[p]; int re = cimagq(s0) == 0 && cimagq(ds) == 0;
#pragma omp parallel
      { C *pv = malloc(np * sizeof(C)), *A = malloc((dmax + 1) * sizeof(C)), *B = malloc((dmax + 1) * sizeof(C)); Q *Ar = malloc((dmax + 1) * sizeof(Q)), *Br = malloc((dmax + 1) * sizeof(Q));
#pragma omp for schedule(dynamic, 1)
        for (int q = 0; q < m; q++) { C s = s0 + ds * tau[q], a = 2 * (xP + s * dx), b = 1 - (zP + s * dz); A[0] = B[0] = 1; for (long d = 1; d <= dmax; d++) { A[d] = A[d - 1] * a; B[d] = B[d - 1] * b; }
          for (long d = 0; d <= dmax; d++) { Ar[d] = crealq(A[d]); Br[d] = crealq(B[d]); }
          if (re) for (long i = 0; i < np; i++) { Q v = 0; for (long c = po[i]; c < po[i + 1];) { int e = e1[c]; Q u = 0; for (; c < po[i + 1] && e1[c] == e; c++) u += cf[c] * Br[e2[c]]; v += u * Ar[e]; } pv[i] = v; }
          else for (long i = 0; i < np; i++) { C v = 0; for (long c = po[i]; c < po[i + 1];) { int e = e1[c]; Q ur = 0, ui = 0; for (; c < po[i + 1] && e1[c] == e; c++) { ur += cf[c] * crealq(B[e2[c]]); ui += cf[c] * cimagq(B[e2[c]]); } v += (ur + ui * 1.0iQ) * A[e]; } pv[i] = v; }
          for (long i = 0; i < nk; i++) K[i * m + q] = pv[kn[i]] / pv[kd[i]]; }
        free(pv); free(A); free(B); free(Ar); free(Br); }
      sprintf(fn, "%s/K_%ld.tmp", argv[7], p); FILE *g = fopen(fn, "wb"); if (!g || fwrite(K, sizeof(C), nk * m, g) != (size_t)(nk * m) || fclose(g)) { puts("FAIL: write"); return 1; }
      char f2[4096]; sprintf(f2, "%s/K_%ld.bin", argv[7], p); rename(fn, f2); printf("kernels of piece %ld/%ld real path %d  [%.0f s]\n", p + 1, npc, re, omp_get_wtime() - t0); fflush(stdout); }
    puts("done"); return 0; }
  CL *KL = malloc(nk * m * sizeof(CL)), *DL = malloc(N * m * sizeof(CL)), *EL = malloc(N * m * sizeof(CL)), *RL = malloc(N * m * sizeof(CL)); L *QL = malloc(m * m * sizeof(L));
  C *Ye = malloc(N * sizeof(C)), *G = malloc(N * m * sizeof(C)), *H = malloc(N * m * sizeof(C)); for (int i = 0; i < m * m; i++) QL[i] = QQ[i];
  for (long p = 0; p < npc; p++) { C ds = pc[p + 1] - pc[p]; C wd[2] = {dx * ds, dz * ds}; CL wl[2] = {wd[0], wd[1]};
    sprintf(fn, "%s/K_%ld.bin", argv[7], p); FILE *g = fopen(fn, "rb"); if (!g || fread(K, sizeof(C), nk * m, g) != (size_t)(nk * m)) { printf("FAIL: kernels of piece %ld\n", p + 1); return 1; } fclose(g);
#pragma omp parallel for
    for (long i = 0; i < nk * m; i++) KL[i] = K[i];
#pragma omp parallel for
    for (long i = 0; i < N; i++) for (int q = 0; q < m; q++) RL[i * m + q] = DL[i * m + q] = Y[i];
    int its[3]; L lch[3];
    for (int stage = 0; stage < 3; stage++) {          /* solve D = R + QQ.(K D) in 80-bit precision; stage 0: R = Y; stage 1: R = residual of the result of stage 0 (quadruple) */
      if (stage) {
#pragma omp parallel for schedule(dynamic, 16)
        for (long i = 0; i < N; i++) for (int q = 0; q < m; q++) G[i * m + q] = (stage == 1 ? 0 : G[i * m + q]) + (C)DL[i * m + q];
#pragma omp parallel for schedule(dynamic, 16)
        for (long i = 0; i < N; i++) { C F[128]; for (int q = 0; q < m; q++) F[q] = 0;
          for (long c = ro[i]; c < ro[i + 1]; c++) { C w = dw[c] * wd[da[c]]; C *k = K + dk[c] * m, *g_ = G + di[c] * m; for (int q = 0; q < m; q++) F[q] += w * (k[q] * g_[q]); }
          for (int q = 0; q < m; q++) { C v = Y[i]; for (int r = 0; r < m; r++) v += QQ[q * m + r] * F[r]; RL[i * m + q] = DL[i * m + q] = v - G[i * m + q]; H[i * m + q] = F[q]; } }
      }
      L ch = 1, chp = 1e30L; int it;
      for (it = 0; it < 400; it++) { ch = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(max : ch)
        for (long i = 0; i < N; i++) { CL F[128]; for (int q = 0; q < m; q++) F[q] = 0;
          for (long c = ro[i]; c < ro[i + 1]; c++) { CL w = (L)dw[c] * wl[da[c]]; CL *k = KL + dk[c] * m, *g_ = DL + di[c] * m; for (int q = 0; q < m; q++) F[q] += w * (k[q] * g_[q]); }
          for (int q = 0; q < m; q++) { CL v = RL[i * m + q]; for (int r = 0; r < m; r++) v += QL[q * m + r] * F[r]; L sc = stage ? 1 + cabsl((CL)Y[i]) : 1 + cabsl(v), d = cabsl(v - DL[i * m + q]) / sc; if (d > ch) ch = d; EL[i * m + q] = v; } }
        CL *tmp = DL; DL = EL; EL = tmp; if (ch < (stage ? 1e-29L : 3e-18L) || (it > 3 && ch < (stage ? 1e-13L : 1e-3L) && ch > 0.7L * chp)) break; chp = ch; }
      its[stage] = it + 1; lch[stage] = ch; }
    Q tail = 0; L big = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(max : tail, big)
    for (long i = 0; i < N; i++) { C F[128], lc = 0, e = Y[i]; for (int q = 0; q < m; q++) F[q] = H[i * m + q];
      for (long c = ro[i]; c < ro[i + 1]; c++) { CL w = (L)dw[c] * wl[da[c]]; CL *k = KL + dk[c] * m, *g_ = DL + di[c] * m; for (int q = 0; q < m; q++) F[q] += (C)(w * (k[q] * g_[q])); }
      for (int q = 0; q < m; q++) { e += wE[q] * F[q]; L d = cabsl(DL[i * m + q]) / (1 + cabsl((CL)Y[i])); if (d > big) big = d; lc += 2 * cosq((m - 1) * M_PIq * (2 * q + 1) / (2 * m)) / m * (G[i * m + q] + (C)DL[i * m + q]); }
      Q d = cabsq(lc) / (1 + cabsq(e)); if (d > tail) tail = d; Ye[i] = e; }
    for (long i = 0; i < N; i++) Y[i] = Ye[i];
    { sprintf(fn, "%s.chk", argv[2]); FILE *h = fopen(fn, "wb"); fwrite(&p, sizeof(long), 1, h); fwrite(Y, sizeof(C), N, h); fclose(h); }          /* state after piece p + 1 */
    if (tail > worst) worst = tail; printf("piece %ld/%ld to s = %.6f %+.6fi: iterations %d %d %d, last changes %.1Le %.1Le %.1Le, correction %.1Le, last Chebyshev coefficient %.1e  [%.0f s]\n", p + 1, npc, (double)crealq(pc[p + 1]), (double)cimagq(pc[p + 1]), its[0], its[1], its[2], lch[0], lch[1], lch[2], big, (double)tail, omp_get_wtime() - t0); fflush(stdout); }
  FILE *o = fopen(argv[2], "w"); for (long i = 0; i < N; i++) { char a[64], b[64]; quadmath_snprintf(a, 64, "%.32Qe", crealq(Y[i])); quadmath_snprintf(b, 64, "%.32Qe", cimagq(Y[i])); fprintf(o, "%s %s\n", a, b); }
  fclose(o); printf("done; worst last Chebyshev coefficient %.1e\n", (double)worst); return 0; }
