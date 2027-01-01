/* published_system_kernels.c: tables of the coefficients along the path */
/* published_system_kernels.c (2026-12-31): kernel tables for y213_solve run; the polynomials are evaluated with exact integer coefficients in fixed point (640 binary digits) because up to 32 digits cancel in them;
   the quotients are written in quadruple precision.  usage: y214_kern <kern.in> <nodes> <k> <n> <dir>;  gcc -O2 -fcx-limited-range -fopenmp published_system_kernels.c -lgmp -lquadmath -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <quadmath.h>
#include <omp.h>
#include <gmp.h>
#define FB 640
typedef __float128 Q; typedef __complex128 C;
static char buf[1 << 16];
static void rs(FILE *f) { if (fscanf(f, "%65535s", buf) != 1) { puts("FAIL: input ended"); exit(1); } }
static Q rq(FILE *f) { rs(f); return strtoflt128(buf, NULL); }
static long rl(FILE *f) { long v; if (fscanf(f, "%ld", &v) != 1) { puts("FAIL: input ended"); exit(1); } return v; }
static void fix(mpz_t r, Q v) {          /* exact value of v in fixed point (|v| < 2^60) */
  int e; Q m = frexpq(v, &e); int neg = m < 0; if (neg) m = -m; mpz_set_ui(r, 0); for (int k = 0; k < 4; k++) { m = ldexpq(m, 30); unsigned long d = (unsigned long)m; m -= d; mpz_mul_2exp(r, r, 30); mpz_add_ui(r, r, d); }
  long sh = FB + e - 120; if (sh >= 0) mpz_mul_2exp(r, r, sh); else mpz_tdiv_q_2exp(r, r, -sh); if (neg) mpz_neg(r, r); }
static Q flt(mpz_t v, mpz_t w) { if (!mpz_sgn(v)) return 0; long n = mpz_sizeinbase(v, 2), sh = n > 124 ? n - 124 : 0; mpz_tdiv_q_2exp(w, v, sh); Q r = 0; for (long k = (long)mpz_size(w) - 1; k >= 0; k--) r = ldexpq(r, 64) + (Q)mpz_getlimbn(w, k); if (mpz_sgn(v) < 0) r = -r; return ldexpq(r, sh - FB); }
static void mulf(mpz_t r, mpz_t a, mpz_t b) { mpz_mul(r, a, b); mpz_tdiv_q_2exp(r, r, FB); }
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int m = atoi(argv[2]); long k0 = atol(argv[3]), kst = atol(argv[4]); double t0 = omp_get_wtime(); char fn[4096], f2[4096];
  Q xP = rq(f), dx = rq(f), zP = rq(f), dz = rq(f); long np = rl(f), nt = rl(f), nk = rl(f), npc = rl(f), dmax = rl(f);
  long *po = malloc((np + 1) * 8), *kn = malloc(nk * 8), *kd = malloc(nk * 8); unsigned char *e1 = malloc(nt), *e2 = malloc(nt); mpz_t *cf = malloc(nt * sizeof(mpz_t)); Q *den = malloc(np * sizeof(Q)); if (dmax > 250) { puts("FAIL: degree"); return 1; }
  po[0] = 0; for (long i = 0, c = 0; i < np; i++) { long n = rl(f); den[i] = rq(f); for (long j = 0; j < n; j++, c++) { e1[c] = rl(f); e2[c] = rl(f); rs(f); if (mpz_init_set_str(cf[c], buf, 10)) { puts("FAIL: coefficient"); return 1; } } po[i + 1] = c; }
  for (long i = 0; i < nk; i++) { kn[i] = rl(f); kd[i] = rl(f); }
  C *pc = malloc((npc + 1) * sizeof(C)); for (long i = 0; i <= npc; i++) { Q a = rq(f), b = rq(f); pc[i] = a + b * 1.0iQ; } fclose(f); printf("input read %.0f s\n", omp_get_wtime() - t0); fflush(stdout);
  Q *tau = malloc(m * sizeof(Q)); for (int i = 0; i < m; i++) tau[i] = (1 + cosq(M_PIq * (2 * i + 1) / (2 * m))) / 2;
  C *K = malloc(nk * m * sizeof(C));
  for (long p = k0 - 1; p < npc; p += kst) { Q sr = crealq(pc[p]), si = cimagq(pc[p]), dr = crealq(pc[p + 1]) - sr, di = cimagq(pc[p + 1]) - si; int re = si == 0 && di == 0;
#pragma omp parallel
    { mpz_t Ar[256], Ai[256], Br[256], Bi[256], u, v, w, t1, t2, ur, ui, vr, vi, X[2], Z[2], S[2]; for (int d = 0; d <= dmax; d++) { mpz_inits(Ar[d], Ai[d], Br[d], Bi[d], NULL); } mpz_inits(u, v, w, t1, t2, ur, ui, vr, vi, X[0], X[1], Z[0], Z[1], S[0], S[1], NULL);
      C *pv = malloc(np * sizeof(C));
#pragma omp for schedule(dynamic, 1)
      for (int q = 0; q < m; q++) {
        fix(t1, tau[q]); fix(u, dr); mulf(S[0], u, t1); fix(u, sr); mpz_add(S[0], S[0], u); fix(u, di); mulf(S[1], u, t1); fix(u, si); mpz_add(S[1], S[1], u);     /* s, then 2x and 1 - z on the path */
        fix(t2, dx); mulf(X[0], S[0], t2); mulf(X[1], S[1], t2); fix(u, xP); mpz_add(X[0], X[0], u); mpz_mul_2exp(X[0], X[0], 1); mpz_mul_2exp(X[1], X[1], 1);
        fix(t2, dz); mulf(Z[0], S[0], t2); mulf(Z[1], S[1], t2); fix(u, zP); mpz_add(Z[0], Z[0], u); mpz_set_ui(u, 1); mpz_mul_2exp(u, u, FB); mpz_sub(Z[0], u, Z[0]); mpz_neg(Z[1], Z[1]);
        mpz_set(Ar[0], u); mpz_set(Br[0], u); mpz_set_ui(Ai[0], 0); mpz_set_ui(Bi[0], 0);
        for (int d = 1; d <= dmax; d++) { mulf(t1, Ar[d - 1], X[0]); mulf(t2, Ai[d - 1], X[1]); mpz_sub(Ar[d], t1, t2); mulf(t1, Ar[d - 1], X[1]); mulf(t2, Ai[d - 1], X[0]); mpz_add(Ai[d], t1, t2);
          mulf(t1, Br[d - 1], Z[0]); mulf(t2, Bi[d - 1], Z[1]); mpz_sub(Br[d], t1, t2); mulf(t1, Br[d - 1], Z[1]); mulf(t2, Bi[d - 1], Z[0]); mpz_add(Bi[d], t1, t2); }
        for (long i = 0; i < np; i++) { mpz_set_ui(vr, 0); mpz_set_ui(vi, 0);          /* v = Sum_p A^p Sum_q c B^q; the products are kept with 2 FB digits */
          for (long c = po[i]; c < po[i + 1];) { int e = e1[c]; mpz_set_ui(ur, 0); mpz_set_ui(ui, 0);
            for (; c < po[i + 1] && e1[c] == e; c++) { mpz_addmul(ur, cf[c], Br[e2[c]]); if (!re) mpz_addmul(ui, cf[c], Bi[e2[c]]); }
            mpz_addmul(vr, ur, Ar[e]); if (!re) { mpz_submul(vr, ui, Ai[e]); mpz_addmul(vi, ur, Ai[e]); mpz_addmul(vi, ui, Ar[e]); } }
          mpz_tdiv_q_2exp(vr, vr, FB); mpz_tdiv_q_2exp(vi, vi, FB); pv[i] = (flt(vr, w) + flt(vi, w) * 1.0iQ) / den[i]; }
        for (long i = 0; i < nk; i++) K[i * m + q] = re ? (C)(crealq(pv[kn[i]]) / crealq(pv[kd[i]])) : pv[kn[i]] / pv[kd[i]]; }
      free(pv); }
    sprintf(fn, "%s/K_%ld.tmp", argv[5], p); FILE *g = fopen(fn, "wb"); if (!g || fwrite(K, sizeof(C), nk * m, g) != (size_t)(nk * m) || fclose(g)) { puts("FAIL: write"); return 1; }
    sprintf(f2, "%s/K_%ld.bin", argv[5], p); rename(fn, f2); printf("kernels of piece %ld/%ld real path %d  [%.0f s]\n", p + 1, npc, re, omp_get_wtime() - t0); fflush(stdout); }
  puts("done"); return 0; }
