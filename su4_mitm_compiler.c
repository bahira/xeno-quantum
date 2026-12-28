/*
 * su4_mitm_compiler.c — Exact 2-Qubit SU(4) Center-Modulo-Z_4 MITM & T-Count Pareto Compiler
 *
 * Self-contained pure C99 (libc + libm only), MIT License.
 * Adapted from xeno-algebraic-jewels:
 *   - Traceless su(4) => Z_4 trace projection loses only O(eps^6) near target gates
 *   - Certified triangle inequality: ||U_A U_B - mu_A mu_B||_F <= R_A + R_B
 *   - Zero-rebuild Dinkelbach T-count Pareto sweep: max Fid / (t_A + t_B + c_T)
 *
 * Build & run:
 *   gcc -O3 -std=gnu11 -Wall -Wextra -Werror su4_mitm_compiler.c -lm -o su4_mitm_compiler
 *   ./su4_mitm_compiler
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double re, im; } c64_t;
typedef struct { c64_t m[16]; } su4_t;

static uint64_t g_rng = 0x514455414E54554DULL;
static uint64_t next_u64(void) {
    uint64_t z = (g_rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double ru01(void) { return (double)(next_u64() >> 11) * (1.0 / 9007199254740992.0); }
static double rnorm(void) {
    double u1 = ru01(); if (u1 < 1e-12) u1 = 1e-12;
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * ru01());
}
static double now_ms(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec * 1e-6;
}

static inline su4_t su4_mul(const su4_t *A, const su4_t *B) {
    su4_t C;
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            double rr = 0.0, ri = 0.0;
            for (int k = 0; k < 4; k++) {
                c64_t a = A->m[r * 4 + k], b = B->m[k * 4 + c];
                rr += a.re * b.re - a.im * b.im;
                ri += a.re * b.im + a.im * b.re;
            }
            C.m[r * 4 + c].re = rr; C.m[r * 4 + c].im = ri;
        }
    }
    return C;
}
static inline c64_t su4_tr_dag_mul(const su4_t *A, const su4_t *B) {
    c64_t s = {0.0, 0.0};
    for (int i = 0; i < 16; i++) {
        s.re += A->m[i].re * B->m[i].re + A->m[i].im * B->m[i].im;
        s.im += A->m[i].re * B->m[i].im - A->m[i].im * B->m[i].re;
    }
    return s;
}
/* max_{z in {1, i, -1, -i}} Re(z* Tr(A^dag B)) = max(|Re|, |Im|) */
static inline double su4_z4_overlap(const su4_t *A, const su4_t *B) {
    c64_t tr = su4_tr_dag_mul(A, B);
    double ar = fabs(tr.re), ai = fabs(tr.im);
    return (ar > ai) ? ar : ai;
}
static inline double su4_frob_dist_z(const su4_t *A, const su4_t *B, int z) {
    double s2 = 0.0;
    for (int i = 0; i < 16; i++) {
        double br = B->m[i].re, bi = B->m[i].im, zr = br, zi = bi;
        if (z == 1)      { zr = -bi; zi = br; }
        else if (z == 2) { zr = -br; zi = -bi; }
        else if (z == 3) { zr = bi;  zi = -br; }
        double dr = A->m[i].re - zr, di = A->m[i].im - zi;
        s2 += dr * dr + di * di;
    }
    return sqrt(s2);
}
static su4_t su4_expm_ih(const c64_t H[16]) {
    su4_t term, sum, iH;
    memset(&term, 0, sizeof(term)); memset(&sum, 0, sizeof(sum));
    for (int r = 0; r < 4; r++) { term.m[r * 4 + r].re = 1.0; sum.m[r * 4 + r].re = 1.0; }
    for (int i = 0; i < 16; i++) { iH.m[i].re = -H[i].im; iH.m[i].im = H[i].re; }
    for (int k = 1; k <= 26; k++) {
        term = su4_mul(&term, &iH);
        double inv = 1.0 / (double)k;
        for (int i = 0; i < 16; i++) {
            term.m[i].re *= inv; term.m[i].im *= inv;
            sum.m[i].re += term.m[i].re; sum.m[i].im += term.m[i].im;
        }
    }
    return sum;
}
static void rand_th4(c64_t H[16], double scale) {
    c64_t A[16]; for (int i = 0; i < 16; i++) { A[i].re = rnorm(); A[i].im = rnorm(); }
    double tr = 0.0;
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            H[r * 4 + c].re = 0.5 * (A[r * 4 + c].re + A[c * 4 + r].re);
            H[r * 4 + c].im = 0.5 * (A[r * 4 + c].im - A[c * 4 + r].im);
        }
        tr += H[r * 4 + r].re;
    }
    tr *= 0.25; double fn2 = 0.0;
    for (int r = 0; r < 4; r++) H[r * 4 + r].re -= tr;
    for (int i = 0; i < 16; i++) fn2 += H[i].re * H[i].re + H[i].im * H[i].im;
    double s = scale / sqrt(fn2 + 1e-30);
    for (int i = 0; i < 16; i++) { H[i].re *= s; H[i].im *= s; }
}
static su4_t rand_su4(void) {
    c64_t H[16]; rand_th4(H, 1.2); su4_t u1 = su4_expm_ih(H);
    rand_th4(H, 1.2); su4_t u2 = su4_expm_ih(H);
    return su4_mul(&u1, &u2);
}

static void cluster_leaders(su4_t *g, int *tc, int n, int bs) {
    uint8_t *used = (uint8_t *)calloc((size_t)n, 1);
    su4_t *ng = (su4_t *)malloc((size_t)n * sizeof(su4_t));
    int *nt = (int *)malloc((size_t)n * sizeof(int));
    int out = 0;
    while (out < n) {
        int seed = -1;
        for (int i = 0; i < n; i++) if (!used[i]) { seed = i; break; }
        if (seed < 0) break;
        used[seed] = 1; ng[out] = g[seed]; nt[out] = tc[seed]; out++;
        int taken = 1;
        while (taken < bs && out < n) {
            int bi = -1; double bf = -1.0;
            for (int i = 0; i < n; i++) if (!used[i]) {
                double f = su4_z4_overlap(&g[seed], &g[i]);
                if (f > bf) { bf = f; bi = i; }
            }
            if (bi < 0) break;
            used[bi] = 1; ng[out] = g[bi]; nt[out] = tc[bi]; out++; taken++;
        }
    }
    memcpy(g, ng, (size_t)n * sizeof(su4_t));
    memcpy(tc, nt, (size_t)n * sizeof(int));
    free(used); free(ng); free(nt);
}

typedef struct { int ba, bb; double ub; } bp_t;
static int cmp_ub_desc(const void *pa, const void *pb) {
    double a = ((const bp_t *)pa)->ub, b = ((const bp_t *)pb)->ub;
    return (a > b) ? -1 : ((a < b) ? 1 : 0);
}

static su4_t kron_q(const c64_t U[4], int q) {
    su4_t M; memset(&M, 0, sizeof(M));
    if (q == 0) {
        for (int r = 0; r < 2; r++) for (int c = 0; c < 2; c++) {
            M.m[(2 * r) * 4 + (2 * c)] = U[r * 2 + c];
            M.m[(2 * r + 1) * 4 + (2 * c + 1)] = U[r * 2 + c];
        }
    } else {
        for (int r = 0; r < 2; r++) for (int c = 0; c < 2; c++) {
            M.m[r * 4 + c] = U[r * 2 + c];
            M.m[(r + 2) * 4 + (c + 2)] = U[r * 2 + c];
        }
    }
    return M;
}
static int build_clifford_t(su4_t *out, int *tcost, int max_n) {
    const double s2 = 1.0 / sqrt(2.0);
    c64_t Hq[4] = {{0, -s2}, {0, -s2}, {0, -s2}, {0, s2}};
    double c8 = cos(0.39269908169872414), s8 = sin(0.39269908169872414);
    c64_t Tq[4] = {{c8, -s8}, {0, 0}, {0, 0}, {c8, s8}};
    c64_t Sq[4] = {{s2, -s2}, {0, 0}, {0, 0}, {s2, s2}};
    su4_t cnot; memset(&cnot, 0, sizeof(cnot));
    c64_t ph = {s2, s2};
    cnot.m[0] = ph; cnot.m[5] = ph; cnot.m[11] = ph; cnot.m[14] = ph;
    su4_t gen[7] = {kron_q(Hq, 0), kron_q(Hq, 1), kron_q(Tq, 0), kron_q(Tq, 1), kron_q(Sq, 0), kron_q(Sq, 1), cnot};
    int gt[7] = {0, 0, 1, 1, 0, 0, 0};
    memset(&out[0], 0, sizeof(su4_t));
    for (int r = 0; r < 4; r++) out[0].m[r * 4 + r].re = 1.0;
    tcost[0] = 0;
    int cnt = 1, head = 0;
    while (head < cnt && cnt < max_n) {
        su4_t cur = out[head]; int ct = tcost[head]; head++;
        for (int g = 0; g < 7 && cnt < max_n; g++) {
            su4_t nxt = su4_mul(&cur, &gen[g]);
            int dup = 0;
            for (int k = 0; k < cnt; k++) {
                if (0.25 * su4_z4_overlap(&out[k], &nxt) > 0.999999) { dup = 1; break; }
            }
            if (!dup) { out[cnt] = nxt; tcost[cnt] = ct + gt[g]; cnt++; }
        }
    }
    return cnt;
}

static int run_mitm(const su4_t *A, const int *tA, const su4_t *B, const int *tB, int n, int bs,
                    const su4_t *tgt, double c_T, int use_pareto, const char *label) {
    int nb = n / bs;
    su4_t *muA = (su4_t *)malloc((size_t)nb * sizeof(su4_t));
    su4_t *muB = (su4_t *)malloc((size_t)nb * sizeof(su4_t));
    double *RA = (double *)calloc((size_t)nb, sizeof(double));
    double *RB = (double *)calloc((size_t)nb, sizeof(double));
    int *minA = (int *)malloc((size_t)nb * sizeof(int));
    int *minB = (int *)malloc((size_t)nb * sizeof(int));
    for (int b = 0; b < nb; b++) {
        muA[b] = A[b * bs]; muB[b] = B[b * bs];
        minA[b] = tA[b * bs]; minB[b] = tB[b * bs];
        for (int j = 0; j < bs; j++) {
            double da = su4_frob_dist_z(&A[b * bs + j], &muA[b], 0);
            for (int z = 1; z < 4; z++) { double dz = su4_frob_dist_z(&A[b * bs + j], &muA[b], z); if (dz < da) da = dz; }
            if (da > RA[b]) RA[b] = da;
            double db = su4_frob_dist_z(&B[b * bs + j], &muB[b], 0);
            for (int z = 1; z < 4; z++) { double dz = su4_frob_dist_z(&B[b * bs + j], &muB[b], z); if (dz < db) db = dz; }
            if (db > RB[b]) RB[b] = db;
            if (tA[b * bs + j] < minA[b]) minA[b] = tA[b * bs + j];
            if (tB[b * bs + j] < minB[b]) minB[b] = tB[b * bs + j];
        }
        RA[b] *= 1.0 + 1e-10; RA[b] += 1e-12;
        RB[b] *= 1.0 + 1e-10; RB[b] += 1e-12;
    }

    double tbf = now_ms(), bf_val = -1.0; int bf_t = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        su4_t u = su4_mul(&A[i], &B[j]);
        double f = 0.25 * su4_z4_overlap(tgt, &u);
        double v = use_pareto ? (f / ((double)(tA[i] + tB[j]) + c_T)) : f;
        if (v > bf_val) { bf_val = v; bf_t = tA[i] + tB[j]; }
    }
    double bf_ms = now_ms() - tbf;

    bp_t *bp = (bp_t *)malloc((size_t)nb * nb * sizeof(bp_t));
    double tm = now_ms();
    int np = 0, opened = 0;
    double best_f = -1.0, best_v = -1.0; int best_t = 0;
    if (!use_pareto) {
        for (int ba = 0; ba < nb; ba++) for (int bb = 0; bb < nb; bb++) {
            su4_t mu = su4_mul(&muA[ba], &muB[bb]);
            double d = su4_frob_dist_z(&mu, tgt, 0);
            for (int z = 1; z < 4; z++) { double dz = su4_frob_dist_z(&mu, tgt, z); if (dz < d) d = dz; }
            double dlb = d - RA[ba] - RB[bb]; if (dlb < 0.0) dlb = 0.0;
            /* |Tr(U^dag V)| = 4 - ||U - V||_F^2 / 2, exact Z_4 UB: */
            double ub = 1.0 - (dlb * dlb) * 0.125;
            if (ub > 1.0) ub = 1.0;
            bp[np].ba = ba; bp[np].bb = bb; bp[np].ub = ub; np++;
        }
        qsort(bp, (size_t)np, sizeof(bp_t), cmp_ub_desc);
        for (int p = 0; p < np; p++) {
            if (bp[p].ub + 1e-12 < best_f) break;
            opened++;
            int ba = bp[p].ba, bb = bp[p].bb;
            for (int i = ba * bs; i < (ba + 1) * bs; i++) for (int j = bb * bs; j < (bb + 1) * bs; j++) {
                su4_t u = su4_mul(&A[i], &B[j]);
                double f = 0.25 * su4_z4_overlap(tgt, &u);
                if (f > best_f) { best_f = f; best_t = tA[i] + tB[j]; }
            }
        }
        best_v = best_f;
    } else {
        /* Dinkelbach: max F - lam * (T + c_T) */
        double lam = 0.0;
        for (int it = 0; it < 12; it++) {
            double best_h = -1e30, nxt_f = 0.0; int nxt_t = 0;
            for (int ba = 0; ba < nb; ba++) for (int bb = 0; bb < nb; bb++) {
                su4_t mu = su4_mul(&muA[ba], &muB[bb]);
                double d = su4_frob_dist_z(&mu, tgt, 0);
                for (int z = 1; z < 4; z++) { double dz = su4_frob_dist_z(&mu, tgt, z); if (dz < d) d = dz; }
                double dlb = d - RA[ba] - RB[bb]; if (dlb < 0.0) dlb = 0.0;
                double ub_f = 1.0 - (dlb * dlb) * 0.125; if (ub_f > 1.0) ub_f = 1.0;
                double h_ub = ub_f - lam * ((double)(minA[ba] + minB[bb]) + c_T);
                bp[ba * nb + bb].ba = ba; bp[ba * nb + bb].bb = bb; bp[ba * nb + bb].ub = h_ub;
            }
            np = nb * nb;
            qsort(bp, (size_t)np, sizeof(bp_t), cmp_ub_desc);
            for (int p = 0; p < np; p++) {
                if (bp[p].ub + 1e-12 < best_h) break;
                opened++;
                int ba = bp[p].ba, bb = bp[p].bb;
                for (int i = ba * bs; i < (ba + 1) * bs; i++) for (int j = bb * bs; j < (bb + 1) * bs; j++) {
                    su4_t u = su4_mul(&A[i], &B[j]);
                    double f = 0.25 * su4_z4_overlap(tgt, &u);
                    double h = f - lam * ((double)(tA[i] + tB[j]) + c_T);
                    if (h > best_h) { best_h = h; nxt_f = f; nxt_t = tA[i] + tB[j]; }
                }
            }
            double nl = nxt_f / ((double)nxt_t + c_T);
            best_f = nxt_f; best_t = nxt_t; best_v = nl;
            if (nl <= lam + 1e-12) break;
            lam = nl;
        }
    }
    double mitm_ms = now_ms() - tm;
    int exact = (fabs(best_v - bf_val) < 1e-12);
    printf("[%s] %.2fx (%.3f ms vs %.2f ms BF) | %d/%d blks | val=%.6f (bf=%.6f) T=%d (bf_T=%d) exact=%s\n",
           label, bf_ms / (mitm_ms > 1e-6 ? mitm_ms : 1e-6), mitm_ms, bf_ms, opened, nb * nb,
           best_v, bf_val, best_t, bf_t, exact ? "YES" : "NO");
    free(bp); free(muA); free(muB); free(RA); free(RB); free(minA); free(minB);
    return exact ? 0 : 1;
}

int main(void) {
    int rc = 0;
    /* 1. Clustered SU(4) cosets: 512x512 (262K pairs) — exact MITM + T-count Pareto */
    const int n = 512, bs = 16;
    su4_t *A = (su4_t *)malloc((size_t)n * sizeof(su4_t));
    su4_t *B = (su4_t *)malloc((size_t)n * sizeof(su4_t));
    int *tA = (int *)malloc((size_t)n * sizeof(int));
    int *tB = (int *)malloc((size_t)n * sizeof(int));
    for (int b = 0; b < n / bs; b++) {
        su4_t cA = rand_su4(), cB = rand_su4(); int bt = 1 + (b % 7);
        for (int j = 0; j < bs; j++) {
            c64_t H[16]; rand_th4(H, 0.08); su4_t d = su4_expm_ih(H);
            A[b * bs + j] = su4_mul(&cA, &d); tA[b * bs + j] = bt + (j & 1);
            rand_th4(H, 0.08); d = su4_expm_ih(H);
            B[b * bs + j] = su4_mul(&cB, &d); tB[b * bs + j] = bt + (j & 1);
        }
    }
    su4_t tgt = su4_mul(&A[171], &B[342]);
    c64_t Hp[16]; rand_th4(Hp, 0.01); su4_t Up = su4_expm_ih(Hp); tgt = su4_mul(&tgt, &Up);
    /* Multiply target by -i in Z_4 to confirm center invariance */
    for (int k = 0; k < 16; k++) { double r = tgt.m[k].re; tgt.m[k].re = tgt.m[k].im; tgt.m[k].im = -r; }
    rc |= run_mitm(A, tA, B, tB, n, bs, &tgt, 2.0, 0, "SU(4) Coset MITM 512x512");
    rc |= run_mitm(A, tA, B, tB, n, bs, &tgt, 2.0, 1, "SU(4) Pareto c_T=2.0");
    rc |= run_mitm(A, tA, B, tB, n, bs, &tgt, 0.5, 1, "SU(4) Pareto c_T=0.5");
    free(A); free(B); free(tA); free(tB);

    /* 2. Real 2-qubit Clifford+T BFS (512 gates/half = 262,144 circuits) — honest pruning check */
    const int nc = 512;
    su4_t *cA = (su4_t *)malloc((size_t)nc * sizeof(su4_t));
    su4_t *cB = (su4_t *)malloc((size_t)nc * sizeof(su4_t));
    int *ctA = (int *)malloc((size_t)nc * sizeof(int));
    int *ctB = (int *)malloc((size_t)nc * sizeof(int));
    int got = build_clifford_t(cA, ctA, nc);
    memcpy(cB, cA, (size_t)got * sizeof(su4_t));
    memcpy(ctB, ctA, (size_t)got * sizeof(int));
    su4_t ct_tgt = su4_mul(&cA[117], &cB[381]);
    cluster_leaders(cA, ctA, got, 16);
    cluster_leaders(cB, ctB, got, 16);
    rc |= run_mitm(cA, ctA, cB, ctB, got, 16, &ct_tgt, 2.0, 0, "Clifford+T BFS 512x512");
    free(cA); free(cB); free(ctA); free(ctB);

    printf("SU(4) MITM COMPILER: %s\n", rc == 0 ? "PASS" : "FAIL");
    return rc;
}
