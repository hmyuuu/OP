/* OP-0085: exhaustive searches behind the lower bound (sources.md, Section 5).
 *
 *   cc -O3 -march=native exhaustive_search.c -o search
 *
 * Graphs are in graph6 format, one per line, at most 31 vertices.
 * PART NPARTS split the work into independent shards (0 1 = everything).
 *
 *   search color K PART NPARTS          < graphs   graphs with no K-colourable member in their
 *                                                  local-complementation orbit (exact: full orbit)
 *   search cover3 PART NPARTS           < graphs   do three Pauli settings span the stabilizer group? (exact)
 *   search rank T PART NPARTS           < graphs   graphs in which NO setting has rank >= T (exact)
 *   search rank4 PART NPARTS            < graphs   chain of one-vertex extensions with all setting ranks <= 4
 *   search extend BASE M PART NPARTS               all graphs BASE + M vertices that could need five colours
 *
 * A setting is a word in {X,Y,Z}^n.  On the graph state with adjacency matrix A it reads
 * K^x iff  x_i = 0 where the letter is Z, (Ax)_i = 0 where it is X, (Ax)_i = x_i where it is Y.
 * The solutions x form a space; its dimension is the rank of the setting.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint32_t u;
typedef unsigned __int128 K;
#define MAXN 32
static uint64_t rs = 88172645463325252ULL;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static void die(const char *s) { fprintf(stderr, "error: %s\n", s); exit(2); }

static int read_g6(const char *L, u *a) {
  int n = L[0] - 63, b = 0; if (n < 1 || n > 31 || (int)strlen(L) != 1 + (n * (n - 1) / 2 + 5) / 6) die("bad graph6 line");
  memset(a, 0, MAXN * sizeof(u));
  for (int y = 1; y < n; y++) for (int x = 0; x < y; x++, b++)
    if ((L[1 + b / 6] - 63) >> (5 - b % 6) & 1) { a[x] |= 1u << y; a[y] |= 1u << x; }
  return n;
}
static void put_g6(const u *a, int n) {
  int k = 0, v = 0; putchar(63 + n);
  for (int y = 1; y < n; y++) for (int x = 0; x < y; x++) { v = v * 2 + (a[x] >> y & 1); if (++k == 6) { putchar(63 + v); k = v = 0; } }
  if (k) putchar(63 + (v << (6 - k)));
  putchar('\n');
}

/* ---- colouring and local complementation ---- */
static void lc(u *a, int v) { u N = a[v]; for (u m = N; m; m &= m - 1) { int x = __builtin_ctz(m); a[x] ^= N & ~(1u << x); } }
static int colour(const u *a, u *C, int k, int used, u left) {
  if (!left) return 1;
  int v = -1, bs = -1;
  for (u m = left; m; m &= m - 1) { int w = __builtin_ctz(m), s = 0; for (int c = 0; c < used; c++) s += (a[w] & C[c]) != 0;
    int d = s * 64 + __builtin_popcount(a[w] & left); if (d > bs) { bs = d; v = w; } }
  for (int c = 0; c < used || (c == used && c < k); c++) {
    if (a[v] & C[c]) continue;
    C[c] |= 1u << v; if (colour(a, C, k, c == used ? used + 1 : used, left & ~(1u << v))) return 1; C[c] &= ~(1u << v); }
  return 0;
}
static int colourable(const u *a, int n, int k) { u C[8] = {0}; return colour(a, C, k, 0, (1u << n) - 1); }
/* 1 if a random walk in the orbit meets a k-colourable graph.  0 proves nothing. */
static int walk(const u *a, int n, int k, int steps) {
  u w[MAXN]; memcpy(w, a, sizeof w);
  for (int s = 0; s < steps; s++) { if (colourable(w, n, k)) return 1; lc(w, rnd() % n); }
  return 0;
}
static K key(const u *a, int n) { K r = 0; for (int i = 1; i < n; i++) r = (r << i) | (a[i] & ((1u << i) - 1)); return r; }
static void unkey(K r, u *a, int n) { memset(a, 0, MAXN * sizeof(u));
  for (int i = n - 1; i >= 1; i--) { u b = (u)(r & ((((K)1) << i) - 1)); r >>= i; a[i] |= b; for (u m = b; m; m &= m - 1) a[__builtin_ctz(m)] |= 1u << i; } }
static size_t slot(K x, size_t S) { return (size_t)(((uint64_t)(x ^ (x >> 61)) * 0x9E3779B97F4A7C15ULL) >> 40) & (S - 1); }
/* size of the labelled orbit if no member is k-colourable, else -1 */
static long orbit(const u *a0, int n, int k) {
  static K *H, *Q; static const size_t S = 1 << 22; if (n > 14) die("orbit: n > 14");
  if (!H) { H = malloc(S * sizeof(K)); Q = malloc(S * sizeof(K)); if (!H || !Q) die("memory"); }
  memset(H, 0xff, S * sizeof(K)); size_t q = 0, t = 0; Q[t++] = key(a0, n); H[slot(Q[0], S)] = Q[0];
  while (q < t) { u a[MAXN], b[MAXN]; unkey(Q[q++], a, n); if (colourable(a, n, k)) return -1;
    for (int v = 0; v < n; v++) { memcpy(b, a, sizeof b); lc(b, v); K x = key(b, n); size_t h = slot(x, S);
      while (H[h] != ~(K)0 && H[h] != x) h = (h + 1) & (S - 1);
      if (H[h] == x) continue;
      if (t >= S / 2) die("orbit table full");
      H[h] = x; Q[t++] = x; } }
  return (long)t;
}

/* ---- settings ---- */
static int step(const u *A, int i, int letter, int r, const u *b, u *q) { /* impose letter at site i */
  u row = letter == 0 ? A[i] : letter == 1 ? A[i] ^ (1u << i) : 1u << i; int m = 0, p = -1;
  for (int j = 0; j < r; j++) { if (__builtin_parity(b[j] & row)) { if (p < 0) p = j; else q[m++] = b[j] ^ b[p]; } else q[m++] = b[j]; }
  return m;
}
static int has_rank(const u *A, int n, int T, int i, int r, const u *b) { /* some setting of rank >= T ? */
  if (i == n) return 1;
  for (int t = 0; t < 3; t++) { u q[MAXN]; int m = step(A, i, t, r, b, q); if (m >= T && has_rank(A, n, T, i + 1, m, q)) return 1; }
  return 0;
}
static int rank_at_least(const u *A, int n, int T) { u b[MAXN]; for (int i = 0; i < n; i++) b[i] = 1u << i; return has_rank(A, n, T, 0, n, b); }

typedef struct { int r; u b[MAXN]; } Sp;
static Sp *st; static long ns, cap;
static void all_spaces(const u *A, int n, int i, int r, const u *b) {
  if (i == n) { if (!r) return; if (ns == cap) { cap = cap ? 2 * cap : 65536; st = realloc(st, cap * sizeof(Sp)); if (!st) die("memory"); }
    Sp *s = &st[ns++]; memset(s, 0, sizeof *s); memcpy(s->b, b, r * sizeof(u)); int k = 0;
    for (int c = n - 1; c >= 0 && k < r; c--) { int p = -1; for (int j = k; j < r; j++) if (s->b[j] >> c & 1) { p = j; break; }
      if (p < 0) continue; u t = s->b[p]; s->b[p] = s->b[k]; s->b[k] = t;
      for (int j = 0; j < r; j++) if (j != k && (s->b[j] >> c & 1)) s->b[j] ^= s->b[k];
      k++; }
    s->r = r; return; }
  for (int t = 0; t < 3; t++) { u q[MAXN]; int m = step(A, i, t, r, b, q); all_spaces(A, n, i + 1, m, q); }
}
static int cmp(const void *a, const void *b) { const Sp *x = a, *y = b; return x->r != y->r ? y->r - x->r : memcmp(x->b, y->b, sizeof x->b); }
static int add(u *P, const Sp *s) { int g = 0; for (int i = 0; i < s->r; i++) { u v = s->b[i]; while (v) { int h = 31 - __builtin_clz(v); if (!P[h]) { P[h] = v; g++; break; } v ^= P[h]; } } return g; }
static int cover3(const u *A, int n, int *rmax) {
  u b[MAXN]; for (int i = 0; i < n; i++) b[i] = 1u << i;
  ns = 0; all_spaces(A, n, 0, n, b); qsort(st, ns, sizeof(Sp), cmp);
  long m = 0; for (long i = 0; i < ns; i++) if (!m || cmp(st + i, st + m - 1)) st[m++] = st[i];
  *rmax = st[0].r;
  for (long i = 0; i < m && 3 * st[i].r >= n; i++) for (long j = i; j < m && st[i].r + 2 * st[j].r >= n; j++) {
    u P[MAXN] = {0}; int r = add(P, st + i); r += add(P, st + j);
    for (long k = j; k < m && st[k].r >= n - r; k++) { u Q[MAXN]; memcpy(Q, P, sizeof Q); if (r + add(Q, st + k) == n) return 1; } }
  return 0;
}

/* ---- extensions of one base ---- */
static u W[1 << 14]; static int M; static unsigned char ok2[600][600][2];
static void join(u *a, int v, u nb) { a[v] = nb; for (u z = nb; z; z &= z - 1) a[__builtin_ctz(z)] |= 1u << v; }
static long cnt[8], tst[8];
static void chain(const u *a0, int nb, int d, int lo) { /* all setting ranks <= 4 */
  for (int i = lo; i < M; i++) for (u E = 0; E < (1u << d); E++) { u a[MAXN]; memcpy(a, a0, sizeof a); join(a, nb + d, W[i] | (E << nb));
    if (d) { tst[d]++; if (rank_at_least(a, nb + d + 1, 5)) continue; }
    cnt[d]++; if (d < 6) chain(a, nb, d + 1, i); }
}
static int nb, goal, part, np, id[8]; static long final, fail, mid[8];
static void grow(const u *a0, int d, int lo) {
  if (d >= 3 && d < goal) { if (walk(a0, nb + d, 3, 400)) return; mid[d]++; } /* sub-extension needs >= 4 colours */
  if (d == goal) { final++; if (!walk(a0, nb + d, 4, 5000)) { fail++; put_g6(a0, nb + d); } return; }
  for (int i = lo; i < M; i++) { if (d == 1 && (id[0] * (long)M + i) % np != part) continue; id[d] = i;
    for (u E = 0; E < (1u << d); E++) { int bad = 0; for (int j = 0; j < d && !bad; j++) bad = !ok2[i][id[j]][E >> j & 1];
      if (bad) continue; u a[MAXN]; memcpy(a, a0, sizeof a); join(a, nb + d, W[i] | (E << nb)); grow(a, d + 1, i); } }
}

int main(int c, char **v) {
  if (c < 2) die("see the header comment");
  char L[128]; u a[MAXN]; long q = 0, tot = 0, hit = 0;
  if (!strcmp(v[1], "color") && c == 5) { int k = atoi(v[2]), P = atoi(v[3]), N = atoi(v[4]), n = 0;
    while (scanf("%127s", L) == 1) { if (q++ % N != P) continue; n = read_g6(L, a); tot++; if (walk(a, n, k, 300)) continue;
      long s = orbit(a, n, k); if (s > 0) { hit++; printf("%s orbit=%ld\n", L, s); } }
    fprintf(stderr, "color n=%d k=%d tested=%ld not_%d_colourable=%ld\n", n, k, tot, k, hit);
  } else if (!strcmp(v[1], "cover3") && c == 4) { int P = atoi(v[2]), N = atoi(v[3]);
    while (scanf("%127s", L) == 1) { if (q++ % N != P) continue; int r, n = read_g6(L, a), y = cover3(a, n, &r); printf("%s n=%d max_rank=%d three_settings_span=%s\n", L, n, r, y ? "yes" : "no"); }
  } else if (!strcmp(v[1], "rank") && c == 5) { int T = atoi(v[2]), P = atoi(v[3]), N = atoi(v[4]), n = 0;
    while (scanf("%127s", L) == 1) { if (q++ % N != P) continue; n = read_g6(L, a); tot++; if (!rank_at_least(a, n, T)) { hit++; puts(L); } }
    fprintf(stderr, "rank n=%d tested=%ld all_settings_below_%d=%ld\n", n, tot, T, hit);
  } else if (!strcmp(v[1], "rank4") && c == 4) { int P = atoi(v[2]), N = atoi(v[3]), n = 0;
    while (scanf("%127s", L) == 1) { if (q++ % N != P) continue; n = read_g6(L, a); if (rank_at_least(a, n, 5)) continue; tot++; M = 0;
      for (u w = 1; w < (1u << n); w++) { u b[MAXN]; memcpy(b, a, sizeof b); join(b, n, w); if (!rank_at_least(b, n + 1, 5)) W[M++] = w; }
      chain(a, n, 0, 0); }
    fprintf(stderr, "rank4 n=%d bases=%ld", n, tot); for (int d = 0; d < 6; d++) fprintf(stderr, " | n=%d: %ld", n + d + 1, cnt[d]); fputc('\n', stderr);
  } else if (!strcmp(v[1], "extend") && c == 6) { nb = read_g6(v[2], a); goal = atoi(v[3]); part = atoi(v[4]); np = atoi(v[5]); long pairs = 0;
    if (goal < 2 || goal > 6 || nb + goal > 31 || nb > 14) die("extend: size");
    for (u w = 0; w < (1u << nb); w++) { u b[MAXN]; memcpy(b, a, sizeof b); join(b, nb, w); if (!walk(b, nb + 1, 3, 3000)) W[M++] = w; }
    if (M > 600) die("extend: too many neighbourhoods");
    for (int i = 0; i < M; i++) for (int j = 0; j <= i; j++) for (u e = 0; e < 2; e++) { u b[MAXN]; memcpy(b, a, sizeof b); join(b, nb, W[i]); join(b, nb + 1, W[j] | (e << nb));
      if (!walk(b, nb + 2, 3, 3000)) { ok2[i][j][e] = ok2[j][i][e] = 1; pairs++; } }
    grow(a, 0, 0);
    fprintf(stderr, "extend base=%s m=%d part=%d/%d neighbourhoods=%d pairs=%ld n3=%ld n4=%ld final=%ld not_4_coloured=%ld\n", v[2], goal, part, np, M, pairs, mid[3], mid[4], final, fail);
  } else die("bad arguments; see the header comment");
  return 0;
}
