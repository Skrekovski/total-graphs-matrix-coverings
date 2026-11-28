/*
 * domsearch.c -- independent exhaustive search for small dominating sets of
 * the total graph tau(M_n(F_q)),  x ~ y  iff  det(x+y) = 0  (x != y).
 *
 * D dominates iff every X not in D has some d in D with det(X+d)=0.
 * W(D) := {X : det(X+d) != 0 for all d in D}.  D dominates iff W(D) subset D.
 *
 * Two cases (see README.md):
 *
 * Part A (non-covering, W(D) nonempty; only possible for odd q):
 *   pick w in W(D) subset D.  det(2w) != 0, so w is invertible; X -> w^{-1}X is
 *   a graph automorphism, so WLOG w = I.  Then every d in D has det(d+I) != 0,
 *   and D' = D \ {I} must dominate the induced subgraph on
 *       C' = {X != I : det(X+I) != 0}
 *   (closed neighbourhoods inside C').  Search: |D'| <= m-1 inside C'.
 *
 * Part B (covering, W(D) empty):  D covers iff D - c covers, so WLOG 0 in D.
 *   0 covers exactly the singular matrices; the other m-1 elements must cover
 *   GL_n(F_q), where d covers X iff det(X+d)=0 (here X in D must be covered too).
 *
 * Level 1 in both parts: branch on a fixed vertex x0 whose stabiliser contains
 * conjugation X -> P X P^{-1} and transposition (x0 = 0 in Part A, x0 = I in
 * Part B; both fix the pinned element I resp. 0).  Candidates for covering x0
 * are split into orbits under <conjugation, transpose>; orbit i is processed
 * with a representative and orbits 1..i-1 forbidden (standard, complete).
 * Deeper levels: branch on the first uncovered vertex (universe sorted by
 * number of candidates), candidates c1,c2,... ; branch on c_j forbids
 * c_1..c_{j-1} (complete).  Last level: bitset intersection of the candidate
 * sets of all uncovered vertices.  Optional counting bound for r >= RB:
 * prune if r * max_c |S[c] cap U| < |U|.
 *
 * usage: domsearch n q m part [rep_lo rep_hi]   (part = A or B)
 * env: STOP=1 stop at first solution; RB=k counting bound for r>=k (default 3, 0=off);
 *      L2=1 (default) level-2 symmetry: stabiliser of (a1, x1) orbits on the candidates for x1;
 *      NOSYM=1 no symmetry at all (level-1 orbits are singletons, no level 2);
 *      R2=1 (default) at r=2 enumerate only candidates a with |S[a] cap U| >= |U|/2 (WLOG the larger one)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef uint64_t u64;
static int n, q, N2, NM, m;
static int ADD[8][8], MUL[8][8], NEG[8], INV[8];
static unsigned char *dig;      /* NM * N2 digits */
static unsigned char *detv;     /* det of each matrix */

static void field_init(void) {
    if (q == 4) {
        /* GF(4) = {0,1,a,a+1} encoded 0..3, a^2 = a+1 */
        for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) {
            ADD[x][y] = x ^ y;
            int r = 0, a = x, b = y;      /* poly mult mod a^2+a+1 */
            int p = 0;
            for (int i = 0; i < 2; i++) if (b >> i & 1) p ^= a << i;
            if (p & 4) p ^= 7;
            r = p;
            MUL[x][y] = r;
        }
    } else {
        for (int x = 0; x < q; x++) for (int y = 0; y < q; y++) {
            ADD[x][y] = (x + y) % q; MUL[x][y] = (x * y) % q;
        }
    }
    for (int x = 0; x < q; x++) {
        for (int y = 0; y < q; y++) { if (ADD[x][y] == 0) NEG[x] = y; if (MUL[x][y] == 1) INV[x] = y; }
    }
}
static inline int fsub(int a, int b) { return ADD[a][NEG[b]]; }

static int det_digits(const unsigned char *a) {
    if (n == 2) return fsub(MUL[a[0]][a[3]], MUL[a[1]][a[2]]);
    /* n == 3, cofactor expansion along first row */
    int c0 = fsub(MUL[a[4]][a[8]], MUL[a[5]][a[7]]);
    int c1 = fsub(MUL[a[3]][a[8]], MUL[a[5]][a[6]]);
    int c2 = fsub(MUL[a[3]][a[7]], MUL[a[4]][a[6]]);
    return ADD[fsub(MUL[a[0]][c0], MUL[a[1]][c1])][MUL[a[2]][c2]];
}
static int idx_of(const unsigned char *a) { int r = 0; for (int k = N2 - 1; k >= 0; k--) r = r * q + a[k]; return r; }
static int addidx(int x, int y) {
    unsigned char a[9];
    for (int k = 0; k < N2; k++) a[k] = ADD[dig[x * N2 + k]][dig[y * N2 + k]];
    return idx_of(a);
}
static int detsum(int x, int y) {   /* det(x+y) computed from scratch */
    unsigned char a[9];
    for (int k = 0; k < N2; k++) a[k] = ADD[dig[x * N2 + k]][dig[y * N2 + k]];
    return det_digits(a);
}
static void matmul(const unsigned char *a, const unsigned char *b, unsigned char *c) {
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int s = 0;
        for (int k = 0; k < n; k++) s = ADD[s][MUL[a[i * n + k]][b[k * n + j]]];
        c[i * n + j] = s;
    }
}

/* ---------- union find for orbits ---------- */
static int *uf;
static int uf_find(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }
static void uf_union(int a, int b) { a = uf_find(a); b = uf_find(b); if (a != b) uf[a < b ? b : a] = a < b ? a : b; }

static void orbits_conj_transpose(void) {
    uf = malloc(sizeof(int) * NM);
    for (int i = 0; i < NM; i++) uf[i] = i;
    /* generators of GL_n: transvections I+E_ij (i!=j) and diag(g,1,..,1), g generating F_q^* */
    unsigned char P[16][9], Pi[16][9]; int ng = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) {
        memset(P[ng], 0, 9); memset(Pi[ng], 0, 9);
        for (int k = 0; k < n; k++) { P[ng][k * n + k] = 1; Pi[ng][k * n + k] = 1; }
        P[ng][i * n + j] = 1; Pi[ng][i * n + j] = NEG[1]; ng++;
    }
    /* find a generator of F_q^* */
    int g = 1;
    for (int c = 2; c < q; c++) { int o = 1, p = c; while (p != 1) { p = MUL[p][c]; o++; } if (o == q - 1) { g = c; break; } }
    if (q > 2) {
        memset(P[ng], 0, 9); memset(Pi[ng], 0, 9);
        for (int k = 0; k < n; k++) { P[ng][k * n + k] = 1; Pi[ng][k * n + k] = 1; }
        P[ng][0] = g; Pi[ng][0] = INV[g]; ng++;
    }
    unsigned char t1[9], t2[9];
    for (int x = 0; x < NM; x++) {
        const unsigned char *a = dig + x * N2;
        for (int s = 0; s < ng; s++) { matmul(P[s], a, t1); matmul(t1, Pi[s], t2); uf_union(x, idx_of(t2)); }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t1[i * n + j] = a[j * n + i];
        uf_union(x, idx_of(t1));
    }
}

/* ---------- bitsets ---------- */
static int NU, NC, WU, WC;      /* universe size, candidate size, words */
static int *uni, *cnd;          /* universe -> matrix, candidate -> matrix */
static u64 *S;                  /* S[c] : universe bits covered by candidate c (NC * WU) */
static u64 *T;                  /* T[x] : candidates covering universe element x (NU * WC) */
static long long nodes[16];
static long long nsol = 0;
static int stop_first = 0, RB = 3, R2 = 1;
static int *covbuf;
static long long r2pruned = 0, r2big = 0;
static int chosen[16], pinned;
static char part;

static void verify_and_print(int r) {
    /* chosen[0..m-2] are candidate indices; pinned element is matrix index */
    int D[16], k = 0;
    D[k++] = pinned;
    for (int i = 0; i < m - 1 - r; i++) D[k++] = cnd[chosen[i]];
    /* direct check on the whole ring, from scratch */
    int bad = 0, wcount = 0;
    for (int X = 0; X < NM; X++) {
        int cov = 0, inD = 0;
        for (int i = 0; i < k; i++) { if (D[i] == X) inD = 1; if (detsum(X, D[i]) == 0) cov = 1; }
        if (!cov) wcount++;
        if (part == 'A' && !cov && !inD) bad++;
        if (part == 'B' && !cov) bad++;
    }
    nsol++;
    printf("SOLUTION %s |D|=%d |W(D)|=%d D =", bad ? "FAILED-VERIFY" : "verified", k, wcount);
    for (int i = 0; i < k; i++) printf(" %d", D[i]);
    printf("\n"); fflush(stdout);
    if (bad) { fprintf(stderr, "verification failure\n"); exit(2); }
    if (stop_first) { printf("STOP after first solution\n"); exit(0); }
}

static inline int popc(const u64 *a, int w) { int s = 0; for (int i = 0; i < w; i++) s += __builtin_popcountll(a[i]); return s; }

static u64 *bufU[16], *bufA[16], *bufC[16], *tmpC;

static void rec(int r, int depth, const u64 *U, u64 *A) {
    nodes[depth]++;
    int empty = 1;
    for (int i = 0; i < WU; i++) if (U[i]) { empty = 0; break; }
    if (empty) { verify_and_print(r); return; }
    if (r == 0) return;
    if (r == 1) {
        /* candidates covering all of U: AND of T[x] over x in U, with A */
        u64 *t = tmpC; static int act[8192]; int na = 0;
        for (int i = 0; i < WC; i++) { t[i] = A[i]; if (t[i]) act[na++] = i; }
        for (int i = 0; i < WU && na; i++) {
            u64 w = U[i];
            while (w && na) {
                int x = i * 64 + __builtin_ctzll(w); w &= w - 1;
                const u64 *tx = T + (size_t)x * WC;
                int nb = 0;
                for (int j = 0; j < na; j++) { int ix = act[j]; t[ix] &= tx[ix]; if (t[ix]) act[nb++] = ix; }
                na = nb;
            }
        }
        if (na) { int ix = act[0]; chosen[depth] = ix * 64 + __builtin_ctzll(t[ix]); verify_and_print(0); }
        return;
    }
    if (r == 2 && R2) {
        /* Any solution {a,b} of U has a member, say a, with |S[a] cap U| >= |U|/2.
           Enumerate all such a in A, then look for b in A with U \ S[a] inside S[b]. */
        int cu = popc(U, WU), nbig = 0;
        int *big = covbuf;
        for (int i = 0; i < WC; i++) {
            u64 w = A[i];
            while (w) {
                int c = i * 64 + __builtin_ctzll(w); w &= w - 1;
                const u64 *sc = S + (size_t)c * WU; int s = 0;
                for (int j = 0; j < WU; j++) s += __builtin_popcountll(sc[j] & U[j]);
                if (2 * s >= cu) big[nbig++] = c;
            }
        }
        if (!nbig) { r2pruned++; return; }
        r2big += nbig;
        u64 *U2 = bufU[depth];
        for (int k = 0; k < nbig; k++) {
            int c = big[k];
            const u64 *sc = S + (size_t)c * WU;
            for (int j = 0; j < WU; j++) U2[j] = U[j] & ~sc[j];
            chosen[depth] = c;
            rec(1, depth + 1, U2, A);
        }
        return;
    }
    if (RB && r >= RB) {
        int cu = popc(U, WU), M = 0;
        for (int i = 0; i < WC; i++) {
            u64 w = A[i];
            while (w) {
                int c = i * 64 + __builtin_ctzll(w); w &= w - 1;
                const u64 *sc = S + (size_t)c * WU; int s = 0;
                for (int j = 0; j < WU; j++) s += __builtin_popcountll(sc[j] & U[j]);
                if (s > M) M = s;
            }
        }
        if ((long long)r * M < cu) return;
    }
    /* branch vertex: first uncovered vertex of the universe (sorted by |T|) */
    int x = -1;
    for (int i = 0; i < WU; i++) if (U[i]) { x = i * 64 + __builtin_ctzll(U[i]); break; }
    u64 *C = bufC[depth], *A2 = bufA[depth], *U2 = bufU[depth];
    const u64 *tx = T + (size_t)x * WC;
    for (int i = 0; i < WC; i++) { C[i] = tx[i] & A[i]; A2[i] = A[i]; }
    for (int i = 0; i < WC; i++) {
        u64 w = C[i];
        while (w) {
            int c = i * 64 + __builtin_ctzll(w); w &= w - 1;
            A2[c >> 6] &= ~(1ULL << (c & 63));      /* exclusion of c (and earlier) */
            const u64 *sc = S + (size_t)c * WU;
            for (int j = 0; j < WU; j++) U2[j] = U[j] & ~sc[j];
            chosen[depth] = c;
            rec(r - 1, depth + 1, U2, A2);
        }
    }
}

/* ---------- explicit group G = <conjugation by GL_n, transpose> for level 2 ---------- */
static int NG = 0;                 /* number of invertible P */
static unsigned char *GP, *GPi;    /* P and P^{-1}, N2 bytes each */
static int *gposC, *gposU, L2 = 1, NOSYM = 0;
static void group_init(void) {
    GP = malloc((size_t)NM * N2); GPi = malloc((size_t)NM * N2);
    for (int x = 0; x < NM; x++) if (detv[x]) {
        const unsigned char *a = dig + x * N2;
        unsigned char adj[9];
        if (n == 2) { adj[0] = a[3]; adj[1] = NEG[a[1]]; adj[2] = NEG[a[2]]; adj[3] = a[0]; }
        else {
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                /* cofactor C_ji goes to adj[i][j] */
                int r1 = (j + 1) % 3, r2 = (j + 2) % 3, c1 = (i + 1) % 3, c2 = (i + 2) % 3;
                adj[i * 3 + j] = fsub(MUL[a[r1 * 3 + c1]][a[r2 * 3 + c2]], MUL[a[r1 * 3 + c2]][a[r2 * 3 + c1]]);
            }
        }
        int di = INV[detv[x]];
        unsigned char inv[9], chk[9];
        for (int k = 0; k < N2; k++) inv[k] = MUL[adj[k]][di];
        matmul(a, inv, chk);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (chk[i * n + j] != (i == j)) { fprintf(stderr, "inverse bug\n"); exit(3); }
        memcpy(GP + (size_t)NG * N2, a, N2); memcpy(GPi + (size_t)NG * N2, inv, N2); NG++;
    }
}
/* g = 2*p + t : X -> P X P^{-1}, then transpose if t */
static int gimg(int g, int X) {
    unsigned char t1[9], t2[9];
    matmul(GP + (size_t)(g >> 1) * N2, dig + X * N2, t1);
    matmul(t1, GPi + (size_t)(g >> 1) * N2, t2);
    if (g & 1) { for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t1[i * n + j] = t2[j * n + i]; return idx_of(t1); }
    return idx_of(t2);
}
/* level 2: a1 = cnd[chosen[0]] fixed; U1, A1 invariant under H = Stab_G(a1). */
static long long l2orbits = 0;
static void level2(const u64 *U1, const u64 *A1) {
    int a1 = cnd[chosen[0]];
    int *H = malloc(sizeof(int) * 2 * NG), nH = 0;
    for (int g = 0; g < 2 * NG; g++) if (gimg(g, a1) == a1) H[nH++] = g;
    /* choose x1 in U1 with the largest stabiliser in H (first in universe order on ties) */
    int best = -1, bestc = -1;
    for (int i = 0; i < WU; i++) { u64 w = U1[i]; while (w) {
        int u = i * 64 + __builtin_ctzll(w); w &= w - 1;
        int X = uni[u], c = 0;
        for (int k = 0; k < nH; k++) if (gimg(H[k], X) == X) c++;
        if (c > bestc) { bestc = c; best = u; }
        if (bestc == nH) goto done;
    } }
done:;
    int x1 = best, X1 = uni[x1];
    int *Hx = malloc(sizeof(int) * nH), nHx = 0;
    for (int k = 0; k < nH; k++) if (gimg(H[k], X1) == X1) Hx[nHx++] = H[k];
    /* K = candidates covering x1, allowed */
    const u64 *tx = T + (size_t)x1 * WC;
    int *K = malloc(sizeof(int) * NC), nK = 0;
    for (int i = 0; i < WC; i++) { u64 w = tx[i] & A1[i]; while (w) { K[nK++] = i * 64 + __builtin_ctzll(w); w &= w - 1; } }
    /* orbits of Hx on K (K is Hx-invariant) */
    int *orb = malloc(sizeof(int) * NC); for (int i = 0; i < NC; i++) orb[i] = -1;
    int norb = 0;
    int *stack = malloc(sizeof(int) * (nK + 1));
    for (int k = 0; k < nK; k++) if (orb[K[k]] < 0) {
        int sp = 0; stack[sp++] = K[k]; orb[K[k]] = norb;
        while (sp) {
            int c = stack[--sp];
            for (int h = 0; h < nHx; h++) {
                int y = gposC[gimg(Hx[h], cnd[c])];
                if (y < 0 || !((A1[y >> 6] >> (y & 63)) & 1) || !((tx[y >> 6] >> (y & 63)) & 1)) { fprintf(stderr, "K not invariant\n"); exit(4); }
                if (orb[y] < 0) { orb[y] = norb; stack[sp++] = y; }
            }
        }
        norb++;
    }
    l2orbits += norb;
    printf("  level2: |H|=%d x1=%d |Stab_H(x1)|=%d |K|=%d orbits=%d\n", nH, X1, nHx, nK, norb); fflush(stdout);
    u64 *A2 = malloc(8 * WC), *U2 = malloc(8 * WU);
    memcpy(A2, A1, 8 * WC);
    /* process orbits in order of their first element in K */
    int *done_o = calloc(norb, sizeof(int));
    for (int k = 0; k < nK; k++) {
        int o = orb[K[k]];
        if (done_o[o]) continue;
        done_o[o] = 1;
        int c = K[k];
        u64 *A3 = malloc(8 * WC); memcpy(A3, A2, 8 * WC);
        A3[c >> 6] &= ~(1ULL << (c & 63));
        const u64 *sc = S + (size_t)c * WU;
        for (int j = 0; j < WU; j++) U2[j] = U1[j] & ~sc[j];
        chosen[1] = c;
        rec(m - 3, 2, U2, A3);
        free(A3);
        /* forbid the whole orbit o from now on */
        for (int kk = 0; kk < nK; kk++) if (orb[K[kk]] == o) A2[K[kk] >> 6] &= ~(1ULL << (K[kk] & 63));
    }
    free(H); free(Hx); free(K); free(orb); free(stack); free(A2); free(U2); free(done_o);
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: n q m A|B [rep_lo rep_hi]\n"); return 1; }
    n = atoi(argv[1]); q = atoi(argv[2]); m = atoi(argv[3]); part = argv[4][0];
    int rlo = argc > 5 ? atoi(argv[5]) : 0, rhi = argc > 6 ? atoi(argv[6]) : 1 << 30;
    if (getenv("STOP")) stop_first = atoi(getenv("STOP"));
    if (getenv("RB")) RB = atoi(getenv("RB"));
    if (getenv("R2")) R2 = atoi(getenv("R2"));
    if (getenv("L2")) L2 = atoi(getenv("L2"));
    if (getenv("NOSYM")) NOSYM = atoi(getenv("NOSYM"));
    N2 = n * n; NM = 1; for (int i = 0; i < N2; i++) NM *= q;
    field_init();
    clock_t t0 = clock();
    dig = malloc((size_t)NM * N2); detv = malloc(NM);
    for (int x = 0; x < NM; x++) { int y = x; for (int k = 0; k < N2; k++) { dig[x * N2 + k] = y % q; y /= q; } detv[x] = det_digits(dig + x * N2); }
    int nsing = 0; for (int x = 0; x < NM; x++) nsing += detv[x] == 0;
    unsigned char Id[9] = {0}; for (int k = 0; k < n; k++) Id[k * n + k] = 1;
    int I = idx_of(Id), Z = 0;
    printf("n=%d q=%d m=%d part=%c  |M|=%d singular=%d invertible=%d\n", n, q, m, part, NM, nsing, NM - nsing);
    if (part == 'A' && q % 2 == 0) { printf("Part A is void for even q (w in D implies det(2w)=0)\nRESULT NONE\n"); return 0; }
    uni = malloc(sizeof(int) * NM); cnd = malloc(sizeof(int) * NM);
    int x0;
    if (part == 'A') {
        pinned = I; NU = 0;
        for (int x = 0; x < NM; x++) if (x != I && detsum(x, I) != 0) uni[NU++] = x;
        NC = NU; memcpy(cnd, uni, sizeof(int) * NU);
        x0 = Z;
    } else {
        pinned = Z; NU = 0; NC = 0;
        for (int x = 0; x < NM; x++) if (detv[x] != 0) uni[NU++] = x;
        for (int x = 0; x < NM; x++) if (x != Z) cnd[NC++] = x;
        x0 = I;
    }
    WU = (NU + 63) / 64; WC = (NC + 63) / 64;
    /* sort universe by number of covering candidates (ascending) */
    int *cntT = malloc(sizeof(int) * NU);
    int *posC = malloc(sizeof(int) * NM); for (int i = 0; i < NM; i++) posC[i] = -1;
    for (int c = 0; c < NC; c++) posC[cnd[c]] = c;
    for (int u = 0; u < NU; u++) {
        int s = 0;
        for (int c = 0; c < NC; c++) if (cnd[c] == uni[u] ? (part == 'A') : (detsum(uni[u], cnd[c]) == 0)) s++;
        /* note: in part A the candidate equal to u itself dominates it (closed nbhd);
           in part B a candidate equal to u covers it only if det(2u)=0 */
        if (part == 'B') { s = 0; for (int c = 0; c < NC; c++) if (detsum(uni[u], cnd[c]) == 0) s++; }
        cntT[u] = s;
    }
    /* simple insertion sort by key (stable) via counting */
    { int mx = 0; for (int u = 0; u < NU; u++) if (cntT[u] > mx) mx = cntT[u];
      int *tmp = malloc(sizeof(int) * NU), k = 0;
      for (int v = 0; v <= mx; v++) for (int u = 0; u < NU; u++) if (cntT[u] == v) tmp[k++] = uni[u];
      memcpy(uni, tmp, sizeof(int) * NU); free(tmp);
      int mn = 1 << 30; for (int u = 0; u < NU; u++) if (cntT[u] < mn) mn = cntT[u];
      printf("universe %d, candidates %d, |T[x]| min %d max %d\n", NU, NC, mn, mx); }
    if (part == 'A') memcpy(cnd, uni, sizeof(int) * NU);   /* keep S symmetric: same order */
    for (int i = 0; i < NM; i++) posC[i] = -1;
    for (int c = 0; c < NC; c++) posC[cnd[c]] = c;
    int *posU = malloc(sizeof(int) * NM); gposC = posC; gposU = posU; for (int i = 0; i < NM; i++) posU[i] = -1;
    for (int u = 0; u < NU; u++) posU[uni[u]] = u;
    S = calloc((size_t)NC * WU, 8); T = calloc((size_t)NU * WC, 8);
    for (int u = 0; u < NU; u++) for (int c = 0; c < NC; c++) {
        int hit = (part == 'A') ? (uni[u] == cnd[c] || detsum(uni[u], cnd[c]) == 0) : (detsum(uni[u], cnd[c]) == 0);
        if (hit) { S[(size_t)c * WU + (u >> 6)] |= 1ULL << (u & 63); T[(size_t)u * WC + (c >> 6)] |= 1ULL << (c & 63); }
    }
    for (int d = 0; d < 16; d++) { bufU[d] = malloc(8 * WU); bufA[d] = malloc(8 * WC); bufC[d] = malloc(8 * WC); }
    tmpC = malloc(8 * WC); covbuf = malloc(sizeof(int) * (NC + 1));
    printf("tables built %.1fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC); fflush(stdout);

    /* level 1 */
    orbits_conj_transpose();
    if (L2) group_init();
    int ux0 = posU[x0];
    if (ux0 < 0) { fprintf(stderr, "x0 not in universe\n"); return 1; }
    int *L = malloc(sizeof(int) * NC), nL = 0;      /* candidates covering x0 */
    for (int c = 0; c < NC; c++) if (T[(size_t)ux0 * WC + (c >> 6)] >> (c & 63) & 1) L[nL++] = c;
    /* orbits: list of roots in order of first appearance */
    int *root = malloc(sizeof(int) * nL), *rep = malloc(sizeof(int) * nL), *osz = malloc(sizeof(int) * nL), nO = 0;
    for (int i = 0; i < nL; i++) {
        int rt = NOSYM ? cnd[L[i]] : uf_find(cnd[L[i]]), o;
        for (o = 0; o < nO; o++) if (root[o] == rt) break;
        if (o == nO) { root[nO] = rt; rep[nO] = L[i]; osz[nO] = 0; nO++; }
        osz[o]++;
    }
    printf("level 1: x0=%d, %d candidates in %d orbits\n", x0, nL, nO);
    if (m - 1 == 0) {
        /* only the pinned element */
        printf(NU == 0 ? "RESULT FOUND\n" : "RESULT NONE\n"); return 0;
    }
    u64 *A = malloc(8 * WC), *U0 = malloc(8 * WU), *U1 = malloc(8 * WU);
    for (int i = 0; i < WC; i++) A[i] = 0;
    for (int c = 0; c < NC; c++) A[c >> 6] |= 1ULL << (c & 63);
    for (int i = 0; i < WU; i++) U0[i] = 0;
    for (int u = 0; u < NU; u++) U0[u >> 6] |= 1ULL << (u & 63);
    for (int o = 0; o < nO; o++) {
        if (o >= rlo && o < rhi) {
            clock_t t1 = clock();
            long long before[16]; memcpy(before, nodes, sizeof nodes);
            u64 *A1 = malloc(8 * WC); memcpy(A1, A, 8 * WC);
            int c = rep[o];
            A1[c >> 6] &= ~(1ULL << (c & 63));
            const u64 *sc = S + (size_t)c * WU;
            for (int j = 0; j < WU; j++) U1[j] = U0[j] & ~sc[j];
            chosen[0] = c;
            long long s0 = nsol;
            if (L2 && !NOSYM && m - 2 >= 1) { nodes[1]++; int emp = 1; for (int j = 0; j < WU; j++) if (U1[j]) { emp = 0; break; }
                if (emp) verify_and_print(m - 2); else level2(U1, A1); }
            else rec(m - 2, 1, U1, A1);
            free(A1);
            printf("orbit %d rep %d size %d: sols %lld nodes", o, cnd[c], osz[o], nsol - s0);
            for (int d = 1; d < m; d++) printf(" %lld", nodes[d] - before[d]);
            printf("  %.1fs\n", (double)(clock() - t1) / CLOCKS_PER_SEC); fflush(stdout);
        }
        /* exclude this orbit for later orbits */
        for (int i = 0; i < nL; i++) if ((NOSYM ? cnd[L[i]] : uf_find(cnd[L[i]])) == root[o]) A[L[i] >> 6] &= ~(1ULL << (L[i] & 63));
    }
    printf("level-2 orbits total %lld\n", l2orbits);
    printf("r2 nodes pruned %lld, big candidates total %lld\n", r2pruned, r2big);
    printf("RESULT %s  solutions=%lld  total %.1fs\n", nsol ? "FOUND" : "NONE", nsol, (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
