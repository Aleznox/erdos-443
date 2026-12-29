/* Erdős #443: exact maxima of |A_m cap A_n|, A_r = {k(r-k) : 1<=k<=r/2},
 * over distinct m,n <= N.
 *
 * Method: v = k(r-k) with k <= r/2.  Writing s = r-k >= k gives
 * v = k*s and r = k+s, and conversely every pair 1 <= k <= s with
 * k+s <= N gives one element v of A_{k+s} (each element arises once,
 * since k <= s is the smaller root).  We enumerate all such (k,s),
 * group them by v in blocks, and for every v increment a byte counter
 * for each pair (m,n), m<n, sharing that v.  The counter for (m,n)
 * ends equal to |A_m cap A_n| exactly.
 *
 * To bound memory the larger index n is processed in slabs of width
 * SLAB (default 12000): the (k,s) enumeration is repeated per slab
 * and only pairs whose larger index lies in the slab are counted.
 * Counters use SLAB*(N+1) bytes (~576 MB for N=48000, SLAB=12000).
 *
 * Usage: ./census443 N [slab] [blocksize]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static void die(const char *msg) { fprintf(stderr, "%s\n", msg); exit(1); }

typedef struct { long m, n; int c; } Pair;
static Pair *big = NULL; static size_t nbig = 0, bigcap = 0;
static Pair *bestpairs = NULL; static size_t nbest = 0, bestcap = 0;
static void push(Pair **arr, size_t *n, size_t *cap, long m, long nn, int c) {
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 1024;
        *arr = realloc(*arr, *cap * sizeof(Pair));
        if (!*arr) die("out of memory (pairs)");
    }
    (*arr)[*n].m = m; (*arr)[*n].n = nn; (*arr)[*n].c = c; (*n)++;
}

int main(int argc, char **argv) {
    if (argc < 2) die("usage: census443 N [slab] [blocksize]");
    long N = atol(argv[1]);
    long SLAB = (argc > 2) ? atol(argv[2]) : 12000;
    long BLOCK = (argc > 3) ? atol(argv[3]) : (1L << 20);
    if (N < 3 || SLAB < 1 || BLOCK < 1024) die("bad arguments");
    if (SLAB > N) SLAB = N;

    long Vmax = (N / 2) * (N - N / 2); /* max k*(r-k), r<=N */
    int32_t *head = malloc((size_t)BLOCK * sizeof(int32_t));
    if (!head) die("out of memory (head)");
    size_t ecap = 1 << 20, en = 0;
    int32_t *enext = malloc(ecap * sizeof(int32_t));
    uint32_t *er = malloc(ecap * sizeof(uint32_t));
    if (!enext || !er) die("out of memory (entries)");

    int *best = calloc((size_t)N + 1, sizeof(int));
    long wit_m[256] = {0}, wit_n[256] = {0};
    int wit_c[256] = {0}, reached_sofar = 0;
    long hist[256] = {0};
    int gmax = 0;
    long long total_increments = 0;
    uint32_t buf[8192];

    for (long slab_lo = 2; slab_lo <= N; slab_lo += SLAB) {
        long slab_hi = slab_lo + SLAB - 1;
        if (slab_hi > N) slab_hi = N;
        long width = slab_hi - slab_lo + 1;
        uint8_t *cnt = calloc((size_t)width * (N + 1), 1);
        if (!cnt) die("out of memory (pair counters)");

        for (long V0 = 1; V0 <= Vmax; V0 += BLOCK) {
            long V1 = V0 + BLOCK;
            if (V1 > Vmax + 1) V1 = Vmax + 1;
            memset(head, 0xFF, (size_t)(V1 - V0) * sizeof(int32_t));
            en = 0;
            for (long k = 1; k <= N / 2; k++) {
                long slo = (V0 + k - 1) / k;
                if (slo < k) slo = k;
                long shi = (V1 - 1) / k;
                if (shi > N - k) shi = N - k;
                for (long s = slo; s <= shi; s++) {
                    if (en == ecap) {
                        ecap *= 2;
                        enext = realloc(enext, ecap * sizeof(int32_t));
                        er = realloc(er, ecap * sizeof(uint32_t));
                        if (!enext || !er) die("out of memory (grow)");
                    }
                    long v = k * s;
                    enext[en] = head[v - V0];
                    er[en] = (uint32_t)(k + s);
                    head[v - V0] = (int32_t)en;
                    en++;
                }
            }
            for (long v = V0; v < V1; v++) {
                int32_t e = head[v - V0];
                if (e < 0) continue;
                int t = 0;
                for (; e >= 0; e = enext[e]) {
                    if (t >= 8192) die("multiplicity overflow");
                    buf[t++] = er[e];
                }
                for (int i = 1; i < t; i++) {
                    uint32_t x = buf[i];
                    int j = i - 1;
                    while (j >= 0 && buf[j] > x) { buf[j + 1] = buf[j]; j--; }
                    buf[j + 1] = x;
                }
                for (int j = 0; j < t; j++) {
                    long n = buf[j];
                    if (n < slab_lo || n > slab_hi) continue;
                    uint8_t *row = cnt + (size_t)(n - slab_lo) * (N + 1);
                    for (int i = 0; i < j; i++) {
                        uint8_t *p = &row[buf[i]];
                        if (*p == 255) die("counter overflow");
                        (*p)++;
                        total_increments++;
                    }
                }
            }
        }

        for (long n = slab_lo; n <= slab_hi; n++) {
            uint8_t *row = cnt + (size_t)(n - slab_lo) * (N + 1);
            int b = 0;
            for (long m = 2; m < n; m++) {
                int c = row[m];
                hist[c]++;
                if (c > b) b = c;
                if (c >= 64) push(&big, &nbig, &bigcap, m, n, c);
                if (c > gmax) {
                    gmax = c; nbest = 0;
                    push(&bestpairs, &nbest, &bestcap, m, n, c);
                } else if (c == gmax && c > 0) {
                    push(&bestpairs, &nbest, &bestcap, m, n, c);
                }
            }
            best[n] = b;
            if (b > reached_sofar) {
                long wm = -1;
                for (long m = 2; m < n; m++)
                    if (row[m] == b) { wm = m; break; }
                for (int t = reached_sofar + 1; t <= b; t++) {
                    wit_m[t] = wm; wit_n[t] = n; wit_c[t] = b;
                }
                reached_sofar = b;
            }
        }
        free(cnt);
        fprintf(stderr, "slab n=%ld..%ld done, max so far %d\n",
                slab_lo, slab_hi, gmax);
    }

    printf("N=%ld Vmax=%ld increments=%lld\n", N, Vmax, total_increments);
    printf("max |A_m cap A_n| for distinct m,n<=%ld : %d\n", N, gmax);
    printf("maximising pairs:");
    for (size_t i = 0; i < nbest; i++)
        printf(" (%ld,%ld)", bestpairs[i].m, bestpairs[i].n);
    printf("  [%zu pair(s)]\n", nbest);

    printf("thresholds (value:first n reaching it):");
    int reached = 0;
    for (long n = 2; n <= N && reached < gmax; n++)
        while (reached < best[n]) {
            reached++;
            printf(" %d:%ld", reached, n);
        }
    printf("\n");
    printf("threshold witnesses (value m n pairvalue):\n");
    for (int t = 1; t <= gmax; t++)
        printf("%d %ld %ld %d\n", t, wit_m[t], wit_n[t], wit_c[t]);

    printf("histogram of pair values >= 40:");
    for (int c = 40; c <= gmax; c++)
        if (hist[c]) printf(" %d:%ld", c, hist[c]);
    printf("\n");

    printf("pairs with value >= 64 (m,n,value):\n");
    for (size_t i = 0; i < nbig; i++)
        printf("%ld %ld %d\n", big[i].m, big[i].n, big[i].c);
    printf("pairs>=64: %zu\n", nbig);

    long cps[] = {12000, 18000, 24000, 30000, 36000, 42000, 48000};
    for (unsigned i = 0; i < sizeof(cps) / sizeof(cps[0]); i++) {
        long cp = cps[i];
        if (cp > N) break;
        int b = 0;
        for (long n = 2; n <= cp; n++) if (best[n] > b) b = best[n];
        printf("checkpoint n<=%ld max=%d\n", cp, b);
    }
    return 0;
}
