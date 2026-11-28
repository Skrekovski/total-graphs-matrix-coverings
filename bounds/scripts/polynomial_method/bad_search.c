/* Prime p.  Exhaustive search for "bad" multisets P of m points of AG(2,p), p <= m <= 2p-2:
     F_P = prod_{(a,b) in P} (x0 + a x1 + b x2)  in  J = (x0^p, x1^p, x2^p).
   Uses the proved Lemma: a bad multiset has at most m-p+1 distinct points.
   AGL(2,p) is 2-transitive on points, so supports with >=2 points are taken to contain (0,0),(1,0).
   Output: for every bad multiset found (in this normal form): multiplicity pattern, max number of points
   (with multiplicity) on a line, and whether it is "light" (every line carries <= m-p points).
   usage: bad_search p m [verbose]                                                   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int p, m, b, verbose;
int px[16], py[16], mu[16], k;
long ntest = 0, nbad = 0, nlight = 0, nbad_noheavysub = 0;
static int T[2][32][32];   /* T[.][i][j]: coeff of x0^(d-i-j) x1^i x2^j, all exps < p */
int inJ(void) {
    int cur = 0, d = 0;
    memset(T, 0, sizeof T); T[0][0][0] = 1;
    for (int t = 0; t < k; t++) for (int r = 0; r < mu[t]; r++) {
        int a = px[t], bb = py[t], nx = cur ^ 1, any = 0;
        for (int i = 0; i <= d + 1 && i < p; i++) for (int j = 0; i + j <= d + 1 && j < p; j++) T[nx][i][j] = 0;
        for (int i = 0; i <= d && i < p; i++) for (int j = 0; i + j <= d && j < p; j++) {
            int c = T[cur][i][j]; if (!c) continue;
            if (d - i - j + 1 < p) T[nx][i][j] = (T[nx][i][j] + c) % p;
            if (i + 1 < p) T[nx][i + 1][j] = (T[nx][i + 1][j] + c * a) % p;
            if (j + 1 < p) T[nx][i][j + 1] = (T[nx][i][j + 1] + c * bb) % p;
        }
        d++; cur = nx;
        for (int i = 0; i <= d && i < p && !any; i++) for (int j = 0; i + j <= d && j < p; j++) if (T[cur][i][j]) { any = 1; break; }
        if (!any) return 1;
    }
    return 0;
}
int maxline(int *argbest) {   /* max multiplicity sum on an affine line */
    int best = 0;
    for (int dx = 0; dx <= 1; dx++) for (int dy = 0; dy < p; dy++) {
        if (dx == 0 && dy != 1) continue;          /* directions (1,dy) and (0,1) */
        int cnt[32]; memset(cnt, 0, sizeof cnt);
        for (int t = 0; t < k; t++) { int c = ((dx * py[t] - dy * px[t]) % p + p) % p; cnt[c] += mu[t]; }
        for (int c = 0; c < p; c++) if (cnt[c] > best) best = cnt[c];
    }
    return best;
}

/* 1-D test: is prod_{t} (s + c_t w)^{n_t} in (s^p, w^p)?  c[] values in F_p with multiplicities n[] */
int bad1d(int *cnt) {            /* cnt[c] = multiplicity of the affine point c on the line */
    int f[64], g[64], d = 0; memset(f, 0, sizeof f); f[0] = 1;   /* f[i] = coeff of w^i s^(d-i) */
    for (int c = 0; c < p; c++) for (int r = 0; r < cnt[c]; r++) {
        memset(g, 0, sizeof g);
        for (int i = 0; i <= d; i++) { g[i] = (g[i] + f[i]) % p; g[i + 1] = (g[i + 1] + f[i] * c) % p; }
        d++; memcpy(f, g, sizeof f);
    }
    if (d < p) return 0;
    for (int i = 0; i <= d; i++) if (f[i] && i < p && d - i < p) return 0;
    return 1;
}
int has_bad_line(void) {   /* is there an affine line whose sub-multiset is 1-D bad? */
    for (int dx = 0; dx <= 1; dx++) for (int dy = 0; dy < p; dy++) {
        if (dx == 0 && dy != 1) continue;
        for (int c0 = 0; c0 < p; c0++) {
            int cnt[32]; memset(cnt, 0, sizeof cnt); int tot = 0;
            for (int t = 0; t < k; t++) {
                int c = ((dx * py[t] - dy * px[t]) % p + p) % p;
                if (c != c0) continue;
                int par = dx ? px[t] : py[t];      /* parameter along the line */
                cnt[par] += mu[t]; tot += mu[t];
            }
            if (tot >= p && bad1d(cnt)) return 1;
        }
    }
    return 0;
}
void comp(int t, int rest) {
    if (t == k - 1) {
        mu[t] = rest; ntest++;
        if (inJ()) {
            nbad++;
            int ml = maxline(0);
            if (ml <= b) nlight++;
            if (!has_bad_line()) { nbad_noheavysub++; printf("EXOTIC maxline=%d :", ml); for (int i = 0; i < k; i++) printf(" (%d,%d)^%d", px[i], py[i], mu[i]); printf("\n"); }
            if (verbose || ml <= b) {
                printf("BAD%s maxline=%d :", ml <= b ? " LIGHT" : "", ml);
                for (int i = 0; i < k; i++) printf(" (%d,%d)^%d", px[i], py[i], mu[i]);
                printf("\n");
            }
        }
        return;
    }
    for (int v = 1; v <= rest - (k - 1 - t); v++) { mu[t] = v; comp(t + 1, rest - v); }
}
void supp(int t, int start) {
    if (t == k) { comp(0, m); return; }
    for (int idx = start; idx < p * p; idx++) { if (idx == p) continue; px[t] = idx / p; py[t] = idx % p; supp(t + 1, idx + 1); }
}
int main(int argc, char **argv) {
    p = atoi(argv[1]); m = atoi(argv[2]); verbose = argc > 3; b = m - p;
    for (k = 2; k <= b + 1; k++) {
        long t0 = ntest, b0 = nbad, l0 = nlight;
        px[0] = 0; py[0] = 0; px[1] = 1; py[1] = 0;      /* index of (1,0) is p */
        supp(2, 1);  /* remaining points: all indices >=1 except p; handle by skipping */
        printf("p=%d m=%d support size %d: tested %ld, bad %ld, light bad %ld\n", p, m, k, ntest - t0, nbad - b0, nlight - l0);
        fflush(stdout);
    }
    printf("TOTAL p=%d m=%d: tested %ld multisets (normal form), bad %ld, light bad (every line <= m-p) %ld, bad without a 1-D-bad collinear sub-multiset %ld\n", p, m, ntest, nbad, nlight, nbad_noheavysub);
    return 0;
}
