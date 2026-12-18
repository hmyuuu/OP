/* Exhaustive search for differentially 1-uniform (d1u) maps f: A -> B of finite abelian groups.
 *
 * f is d1u  <=>  the graph P = {(x, f(x))} is a Sidon set in G = A x B:
 * all differences p - p' (p != p' in P) are distinct.
 *
 * Complete depth-first search with forward checking. A point Q is "forbidden" (cnt[Q] > 0)
 * when adding it to the current partial graph S would break the Sidon property. When a point P
 * is added to S (old points p_1..p_k, used differences U), the rules are:
 *   (a) forbid P + u for every u in U_new (U plus the new differences +-(P - p_i)),
 *       and P + t for every t in G with 2t = 0, t != 0      [Q - P would repeat a difference]
 *   (b) forbid p_j + delta for every old p_j and new difference delta   [Q - p_j = delta]
 *   (c) forbid every Q with 2Q = P + p_i                     [Q - P = p_i - Q]
 * By induction every Q with cnt[Q] == 0 in an unassigned column can be added.
 * Variable order: the unassigned column with the fewest available values (MRV).
 *
 * Symmetry breaking (each solution class keeps at least one member):
 *   f(0) = 0                       (translation in B)
 *   if B = Z_n and |A| > n - phi(n): f(e1) = 1, e1 = element 1 of A. (D_{e1} f takes |A| distinct values,
 *       so one is a unit w at some t; g(x) = w^{-1}(f(x+t) - f(t)) is d1u with g(0) = 0, g(e1) = 1.)
 *   else if B = Z_n: f(e1) = 0 or a divisor of n (orbits of Aut(Z_n) acting by f -> u f).
 * Only a completed UNSAT run proves exclusion. The time limit is CPU time, checked every 65536 nodes.
 * Limits: at most 8 cyclic factors per group, |A| <= 60.
 *
 * Usage: d1u_exact "n1,n2,.." "m1,m2,.." max_seconds
 * Output: one JSON line. status: SAT (f given), UNSAT (search complete), TIMEOUT.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int parse(const char *s, int *ns) {
    int k = 0; const char *p = s;
    while (*p) { ns[k++] = atoi(p); while (*p && *p != ',') p++; if (*p) p++; }
    return k;
}

static int kA, kB, An[8], Bn[8], dA, nB, N;
static int *addA, *addB, *addG, *negG;
static int *halfStart, *halfList;   /* CSR: Q with 2Q = s */
static int *T2, nT2;
static int *cnt, *avail, *colAssigned;
static char *used;
static int *usedList, nUsed;
static int *pts, k;
static int *fstack, fsp, fcap;
static int brN[64], brI[64];
static long nodes; static clock_t t0; static double maxsec; static int timedOut;

static void tables(int kk, int *ns, int n, int **add) {
    *add = malloc(sizeof(int) * n * n);
    int ci[8], cj[8];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int t = i; for (int q = kk - 1; q >= 0; q--) { ci[q] = t % ns[q]; t /= ns[q]; }
        t = j; for (int q = kk - 1; q >= 0; q--) { cj[q] = t % ns[q]; t /= ns[q]; }
        int r = 0; for (int q = 0; q < kk; q++) r = r * ns[q] + (ci[q] + cj[q]) % ns[q];
        (*add)[i * n + j] = r;
    }
}

static inline int gadd(int g, int h) { return addG[(size_t)g * N + h]; }
static inline int gsub(int g, int h) { return addG[(size_t)g * N + negG[h]]; }

static void forbid(int g) {
    if (fsp == fcap) { fcap *= 2; fstack = realloc(fstack, sizeof(int) * fcap); }
    fstack[fsp++] = g;
    if (cnt[g]++ == 0) avail[g / nB]--;
}

static void undo_to(int sp) {
    while (fsp > sp) {
        int g = fstack[--fsp];
        if (--cnt[g] == 0) avail[g / nB]++;
    }
}

/* add point P; returns stack marks for undo */
static void add_point(int P, int *sp_out, int *nu_out) {
    *sp_out = fsp; *nu_out = nUsed;
    int oldk = k, firstNew = nUsed;
    for (int i = 0; i < oldk; i++) {
        int d1 = gsub(P, pts[i]), d2 = negG[d1];
        if (used[d1] || used[d2]) { fprintf(stderr, "internal error: reused difference\n"); exit(2); }
        used[d1] = 1; usedList[nUsed++] = d1;
        if (d2 != d1) { used[d2] = 1; usedList[nUsed++] = d2; }
        else { fprintf(stderr, "internal error: order-2 difference\n"); exit(2); }
    }
    colAssigned[P / nB] = 1;
    /* (a) */
    for (int u = 0; u < nUsed; u++) forbid(gadd(P, usedList[u]));
    for (int t = 0; t < nT2; t++) forbid(gadd(P, T2[t]));
    /* (b) */
    for (int u = firstNew; u < nUsed; u++)
        for (int j = 0; j < oldk; j++) forbid(gadd(pts[j], usedList[u]));
    /* (c) */
    for (int i = 0; i < oldk; i++) {
        int s = gadd(P, pts[i]);
        for (int h = halfStart[s]; h < halfStart[s + 1]; h++) forbid(halfList[h]);
    }
    pts[k++] = P;
}

static void remove_point(int sp, int nu) {
    int P = pts[--k];
    undo_to(sp);
    while (nUsed > nu) used[usedList[--nUsed]] = 0;
    colAssigned[P / nB] = 0;
}

static int rec(void) {
    if (k == dA) return 1;
    if ((++nodes & 0xFFFF) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > maxsec) { timedOut = 1; return 0; }
    int best = -1, bestv = 1 << 30;
    for (int x = 0; x < dA; x++)
        if (!colAssigned[x] && avail[x] < bestv) { bestv = avail[x]; best = x; if (bestv == 0) break; }
    if (bestv == 0) return 0;
    brN[k] = bestv; brI[k] = 0;
    for (int y = 0; y < nB; y++) {
        int Q = best * nB + y;
        if (cnt[Q]) continue;
        int sp, nu;
        add_point(Q, &sp, &nu);
        if (rec()) return 1;
        remove_point(sp, nu);
        if (timedOut) return 0;
        brI[k]++;
    }
    return 0;
}

/* Knuth-style estimate of the fraction of the tree already searched (top 10 levels of the current path). */
static double progress(void) {
    double frac = 0, w = 1;
    for (int l = 1; l < 11 && l < dA && brN[l] > 0; l++) { frac += w * brI[l] / brN[l]; w /= brN[l]; }
    return frac;
}

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: d1u_exact A B max_seconds\n"); return 1; }
    for (const char *p = argv[1]; *p; p++) if (*p == ',') kA++;
    for (const char *p = argv[2]; *p; p++) if (*p == ',') kB++;
    if (kA >= 8 || kB >= 8) { fprintf(stderr, "at most 8 factors per group\n"); return 1; }
    kA = parse(argv[1], An); kB = parse(argv[2], Bn); maxsec = atof(argv[3]);
    dA = 1; for (int i = 0; i < kA; i++) { if (An[i] < 1) { fprintf(stderr, "bad factor\n"); return 1; } dA *= An[i]; }
    nB = 1; for (int i = 0; i < kB; i++) { if (Bn[i] < 1) { fprintf(stderr, "bad factor\n"); return 1; } nB *= Bn[i]; }
    if (dA < 2 || dA > 60 || (long)dA * nB > 4000) { fprintf(stderr, "need 2 <= |A| <= 60 and |A||B| <= 4000\n"); return 1; }
    N = dA * nB;
    tables(kA, An, dA, &addA); tables(kB, Bn, nB, &addB);
    addG = malloc(sizeof(int) * (size_t)N * N); negG = malloc(sizeof(int) * N);
    for (int g = 0; g < N; g++) for (int h = 0; h < N; h++)
        addG[(size_t)g * N + h] = addA[(g / nB) * dA + h / nB] * nB + addB[(g % nB) * nB + h % nB];
    for (int g = 0; g < N; g++) for (int h = 0; h < N; h++) if (addG[(size_t)g * N + h] == 0) { negG[g] = h; break; }
    /* half table */
    int *cntHalf = calloc(N + 1, sizeof(int));
    for (int q = 0; q < N; q++) cntHalf[gadd(q, q) + 1]++;
    halfStart = malloc(sizeof(int) * (N + 1)); halfStart[0] = 0;
    for (int s = 0; s < N; s++) halfStart[s + 1] = halfStart[s] + cntHalf[s + 1];
    halfList = malloc(sizeof(int) * N); int *fill = calloc(N, sizeof(int));
    for (int q = 0; q < N; q++) { int s = gadd(q, q); halfList[halfStart[s] + fill[s]++] = q; }
    T2 = malloc(sizeof(int) * N); nT2 = 0;
    for (int t = 1; t < N; t++) if (gadd(t, t) == 0) T2[nT2++] = t;
    cnt = calloc(N, sizeof(int)); avail = malloc(sizeof(int) * dA); colAssigned = calloc(dA, sizeof(int));
    for (int x = 0; x < dA; x++) avail[x] = nB;
    used = calloc(N, 1); usedList = malloc(sizeof(int) * (size_t)dA * dA * 2 + 8);
    pts = malloc(sizeof(int) * dA); fcap = 1 << 16; fstack = malloc(sizeof(int) * fcap);
    /* symmetry breaking */
    /* If B = Z_n and dA > n - phi(n), D_{e1} f hits a unit w at some t; then
     * g(x) = w^{-1} (f(x+t) - f(t)) is d1u with g(0) = 0, g(e1) = 1. Otherwise use gcd representatives. */
    int normalized = 0;
    if (kB == 1 && dA >= 2) {
        int phi = 0; for (int y = 1; y < nB; y++) { int a = y, b = nB; while (b) { int t = a % b; a = b; b = t; } if (a == 1) phi++; }
        if (dA > nB - phi) { for (int y = 0; y < nB; y++) if (y != 1) forbid(1 * nB + y); normalized = 2; }
        else { for (int y = 1; y < nB; y++) if (nB % y != 0) forbid(1 * nB + y); normalized = 1; }
    }
    int sp0, nu0;
    t0 = clock();
    add_point(0, &sp0, &nu0);  /* f(0) = 0 */
    int ok = rec();
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("{\"A\":\"%s\",\"B\":\"%s\",\"normalization\":%d,\"status\":\"%s\",\"nodes\":%ld,\"seconds\":%.2f", argv[1], argv[2], normalized,
           ok ? "SAT" : (timedOut ? "TIMEOUT" : "UNSAT"), nodes, dt);
    if (ok) {
        int *f = malloc(sizeof(int) * dA);
        for (int i = 0; i < dA; i++) f[pts[i] / nB] = pts[i] % nB;
        printf(",\"f_index\":[");
        for (int x = 0; x < dA; x++) printf("%d%s", f[x], x + 1 < dA ? "," : "");
        printf("]");
    }
    if (timedOut) printf(",\"progress_estimate\":%.3g", progress());
    printf("}\n");
    return 0;
}
