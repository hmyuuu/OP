/* Local search (min-conflicts + tabu) for d1u maps f: A -> B of finite abelian groups.
 * Cost = number of colliding pairs: sum over a != 0, c of C(cnt[a][c], 2),
 * cnt[a][c] = #{x : f(x+a) - f(x) = c}. Cost 0 <=> f is d1u.
 *
 * Usage: d1u_ls "n1,n2,.." "m1,m2,.." seed max_seconds
 * Prints f (as element indices of B in lexicographic order) when found.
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

static int nA, nB, kA, kB, A[8], B[8];
static int *addA, *subA, *addB, *subB;

static void tables(int k, int *ns, int n, int **add, int **sub) {
    *add = malloc(sizeof(int) * n * n); *sub = malloc(sizeof(int) * n * n);
    int ci[8], cj[8], cr[8];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int t = i; for (int q = k - 1; q >= 0; q--) { ci[q] = t % ns[q]; t /= ns[q]; }
        t = j; for (int q = k - 1; q >= 0; q--) { cj[q] = t % ns[q]; t /= ns[q]; }
        int r = 0; for (int q = 0; q < k; q++) { cr[q] = (ci[q] + cj[q]) % ns[q]; r = r * ns[q] + cr[q]; }
        (*add)[i * n + j] = r;
        r = 0; for (int q = 0; q < k; q++) { cr[q] = (ci[q] - cj[q] + ns[q]) % ns[q]; r = r * ns[q] + cr[q]; }
        (*sub)[i * n + j] = r;
    }
}

int main(int argc, char **argv) {
    kA = parse(argv[1], A); kB = parse(argv[2], B);
    nA = 1; for (int i = 0; i < kA; i++) nA *= A[i];
    nB = 1; for (int i = 0; i < kB; i++) nB *= B[i];
    unsigned seed = (unsigned)atoi(argv[3]); double maxsec = atof(argv[4]);
    srand(seed);
    tables(kA, A, nA, &addA, &subA); tables(kB, B, nB, &addB, &subB);
    int *f = malloc(sizeof(int) * nA), *cnt = calloc((size_t)nA * nB, sizeof(int));
    long *tabu = calloc((size_t)nA * nB, sizeof(long));
    for (int x = 0; x < nA; x++) f[x] = rand() % nB;
    long cost = 0;
    for (int a = 1; a < nA; a++) for (int x = 0; x < nA; x++) {
        int c = subB[f[addA[x * nA + a]] * nB + f[x]];
        cost += cnt[a * nB + c]++;
    }
    clock_t t0 = clock(); long it = 0; long best = cost;
    int *bx = malloc(sizeof(int) * nA * nB), *bv = malloc(sizeof(int) * nA * nB);
    while (cost > 0) {
        it++;
        if ((it & 255) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > maxsec) break;
        /* evaluate all moves (x, v) */
        long bestd = 1L << 60; int nb = 0;
        for (int x = 0; x < nA; x++) {
            int old = f[x];
            for (int v = 0; v < nB; v++) {
                if (v == old) continue;
                long dlt = 0;
                /* remove old contributions and add new ones, careful with a where x+a and x-a coincide */
                for (int a = 1; a < nA; a++) {
                    int xp = addA[x * nA + a];          /* x + a : pair (x -> x+a), D_a f(x) = f(x+a) - f(x) */
                    int xm = subA[x * nA + a];          /* x - a : pair (x-a -> x), D_a f(x-a) = f(x) - f(x-a) */
                    int *C = cnt + a * nB;
                    int c1o = subB[f[xp] * nB + old], c1n = subB[f[xp] * nB + v];
                    int c2o = subB[old * nB + f[xm]], c2n = subB[v * nB + f[xm]];
                    if (xp == x) continue; /* a = 0 impossible */
                    /* simulate on counts: remove c1o, c2o; add c1n, c2n */
                    C[c1o]--; dlt -= C[c1o];
                    C[c2o]--; dlt -= C[c2o];
                    dlt += C[c1n]; C[c1n]++;
                    dlt += C[c2n]; C[c2n]++;
                    C[c2n]--; C[c1n]--; C[c2o]++; C[c1o]++;
                }
                int is_tabu = tabu[x * nB + v] > it;
                if (is_tabu && cost + dlt >= best) continue;
                if (dlt < bestd) { bestd = dlt; nb = 0; }
                if (dlt == bestd) { bx[nb] = x; bv[nb] = v; nb++; }
            }
        }
        if (nb == 0) continue;
        int pick = rand() % nb; int x = bx[pick], v = bv[pick], old = f[x];
        for (int a = 1; a < nA; a++) {
            int xp = addA[x * nA + a], xm = subA[x * nA + a];
            int *C = cnt + a * nB;
            C[subB[f[xp] * nB + old]]--; C[subB[old * nB + f[xm]]]--;
        }
        f[x] = v;
        for (int a = 1; a < nA; a++) {
            int xp = addA[x * nA + a], xm = subA[x * nA + a];
            int *C = cnt + a * nB;
            C[subB[f[xp] * nB + v]]++; C[subB[v * nB + f[xm]]]++;
        }
        tabu[x * nB + old] = it + 3 + rand() % 10;
        cost += bestd;
        if (cost < best) best = cost;
    }
    /* recompute cost from scratch for safety */
    memset(cnt, 0, sizeof(int) * nA * nB); long chk = 0;
    for (int a = 1; a < nA; a++) for (int x = 0; x < nA; x++) {
        int c = subB[f[addA[x * nA + a]] * nB + f[x]];
        chk += cnt[a * nB + c]++;
    }
    printf("{\"A\":\"%s\",\"B\":\"%s\",\"seed\":%u,\"iters\":%ld,\"seconds\":%.1f,\"cost\":%ld,\"best\":%ld",
           argv[1], argv[2], seed, it, (double)(clock() - t0) / CLOCKS_PER_SEC, chk, best);
    if (chk == 0) { printf(",\"f_index\":["); for (int x = 0; x < nA; x++) printf("%d%s", f[x], x + 1 < nA ? "," : ""); printf("]"); }
    printf("}\n");
    return 0;
}
