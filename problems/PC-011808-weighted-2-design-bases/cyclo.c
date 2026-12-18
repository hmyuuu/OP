/* Complete backtracking search for cyclotomic d1u maps f: Z_d -> (F_q, +), q PRIME.
 * Same structure and conditions as cyclo.py:
 *   e = d/h, zeta = g^{(q-1)/h}, f(eps + j e) = c_eps zeta^j, c_0 = 1.
 *   d1u  <=>  for every a != 0 the e numbers lambda_{eps,a} = c_{eps'} zeta^{j'} - c_eps
 *            are nonzero and lie in distinct cosets of <zeta>.
 * Usage: cyclo_c d q h max_seconds
 * Output: JSON line; "complete": true means the whole space was searched.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static int d, q, h, e, zl, ncos;
static int *logt, *expt;        /* log/exp tables mod q */
static int *ep_, *jp_;          /* trans[a][eps] */
static int *cons, *ncons_by;    /* constraints grouped by last index */
static int **cl; static int *cln;
static int *c; static unsigned char *used;
static long nodes; static clock_t t0; static double maxsec; static int timed_out, found;

static int rec(int i) {
    if (found) return 1;
    if ((nodes & 4095) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > maxsec) { timed_out = 1; return 0; }
    if (i == e) { found = 1; return 1; }
    int lo = (i == 0) ? 0 : 0, hi = (i == 0) ? 1 : q - 1;
    for (int v = lo; v < hi; v++) {
        nodes++;
        c[i] = v;
        int nadd = 0, ok = 1;
        int added[4096];
        for (int t = 0; t < cln[i]; t++) {
            int *k = &cl[i][4 * t]; int a = k[0], eps = k[1], ep = k[2], jp = k[3];
            int x = expt[(c[ep] + jp * zl) % (q - 1)], y = expt[c[eps]];
            int diff = (x - y + q) % q;
            if (diff == 0) { ok = 0; break; }
            int key = a * ncos + (logt[diff] % ncos);
            if (used[key]) { ok = 0; break; }
            used[key] = 1; added[nadd++] = key;
        }
        if (ok && rec(i + 1)) return 1;
        for (int t = 0; t < nadd; t++) used[added[t]] = 0;
        if (timed_out) return 0;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: cyclo_c d q h max_seconds\n"); return 2; }
    d = atoi(argv[1]); q = atoi(argv[2]); h = atoi(argv[3]); maxsec = atof(argv[4]);
    if (d < 2 || q < 3 || h < 2) { printf("{\"error\":\"need d >= 2, q >= 3, h >= 2\"}\n"); return 1; }
    for (int p = 2; p * p <= q; p++)
        if (q % p == 0) { printf("{\"error\":\"q must be prime; use cyclo.py for prime powers\"}\n"); return 1; }
    if ((q - 1) % h || d % h) { printf("{\"error\":\"h must divide d and q-1\"}\n"); return 1; }
    e = d / h; zl = (q - 1) / h; ncos = zl;
    logt = calloc(q, sizeof(int)); expt = calloc(q, sizeof(int));
    int g;
    for (g = 2; g < q; g++) {  /* primitive root */
        int t = 1, k, ok = 1;
        for (k = 1; k < q - 1; k++) { t = (int)((long)t * g % q); if (t == 1) { ok = 0; break; } }
        if (ok) break;
    }
    if (q == 2) g = 1;
    int t = 1;
    for (int k = 0; k < q - 1; k++) { expt[k] = t; logt[t] = k; t = (int)((long)t * g % q); }
    ep_ = malloc(sizeof(int) * d * e); jp_ = malloc(sizeof(int) * d * e);
    cl = malloc(sizeof(int *) * e); cln = calloc(e, sizeof(int));
    for (int i = 0; i < e; i++) cl[i] = malloc(sizeof(int) * 4 * d * e);
    for (int a = 1; a < d; a++) for (int eps = 0; eps < e; eps++) {
        int s = (eps + a) % d; int ep = s % e, jp = s / e;
        int last = eps > ep ? eps : ep;
        int *k = &cl[last][4 * cln[last]]; k[0] = a; k[1] = eps; k[2] = ep; k[3] = jp; cln[last]++;
    }
    c = calloc(e, sizeof(int)); used = calloc((size_t)d * ncos, 1);
    t0 = clock();
    rec(0);
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("{\"d\":%d,\"q\":%d,\"h\":%d,\"found\":%d,\"complete\":%s,\"nodes\":%ld,\"seconds\":%.2f",
           d, q, h, found, (found || !timed_out) ? "true" : "false", nodes, dt);
    if (found) {
        printf(",\"f\":[");
        for (int x = 0; x < d; x++) {
            int eps = x % e, j = x / e;
            printf("%d%s", expt[(c[eps] + j * zl) % (q - 1)], x + 1 < d ? "," : "");
        }
        printf("]");
    }
    printf("}\n");
    return 0;
}
