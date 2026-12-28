/*
 * su4_c2_quotient.c — Exact 2-Qubit Clifford Group Quotient (|C_2| = 11,520)
 *
 * Phase 2 R&D for xeno-quantum (MIT License, pure C99, zero external deps):
 *   1. Enumerates ALL 11,520 elements of C_2 = PSU(4) Clifford group via exact
 *      20-bit Pauli-conjugation symplectic tableau (|Sp(4, F_2)| = 720 x 16 Paulis).
 *      Verifies local subgroup |C_1 x C_1| = 576 (index 20), unitarity, closure.
 *   2. Implements exact fast C_2-quotient fidelity F_{C_2}(U, V) via 720 x WHT16
 *      and verifies |fast - brute_11520| < 1e-12 on 20 random SU(4) pairs.
 *   3. Enumerates exact left-C_2 cosets of Clifford+T using Pauli-T canonical
 *      layers (T=0: 1, T=1: 15, T=2: 165, T=3: exact count) via adjoint channel
 *      canonicalization + exact is_clifford() collision check.
 *   4. Benchmark A: Exact T-optimal MITM over |C_2| x |A| x |B| (~377M and >3B
 *      Clifford+T circuits) recovering exact (C, A_i, B_j) with fidelity 1.0.
 *   5. Benchmark B: Certified approximate C_2-quotient MITM + Dinkelbach T-count
 *      Pareto vs exhaustive brute force on a continuous non-Clifford+T target.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double re, im; } c64_t;
typedef struct { c64_t m[16]; } su4_t;

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec * 1e-6;
}

static uint64_t g_rng = 0xC211520F00DFACE1ULL;
static uint64_t rng_u64(void) {
    uint64_t z = (g_rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double rng_unit(void) {
    return (double)(rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}
static double rng_gauss(void) {
    double u1 = rng_unit();
    if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_unit();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

static inline c64_t c_add(c64_t a, c64_t b) { return (c64_t){a.re + b.re, a.im + b.im}; }
static inline c64_t c_sub(c64_t a, c64_t b) { return (c64_t){a.re - b.re, a.im - b.im}; }
static inline c64_t c_mul(c64_t a, c64_t b) {
    return (c64_t){a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
static inline c64_t c_conj(c64_t a) { return (c64_t){a.re, -a.im}; }
static inline double c_abs(c64_t a) { return hypot(a.re, a.im); }

static su4_t su4_id(void) {
    su4_t M;
    memset(&M, 0, sizeof(M));
    for (int i = 0; i < 4; i++) M.m[i * 4 + i].re = 1.0;
    return M;
}

static inline su4_t su4_dag(const su4_t *A) {
    su4_t D;
    for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++)
            D.m[r * 4 + c] = c_conj(A->m[c * 4 + r]);
    return D;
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
            C.m[r * 4 + c] = (c64_t){rr, ri};
        }
    }
    return C;
}

static inline su4_t su4_mul_dag(const su4_t *A, const su4_t *B) {
    su4_t C;
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            double rr = 0.0, ri = 0.0;
            for (int k = 0; k < 4; k++) {
                c64_t a = A->m[r * 4 + k];
                c64_t b = B->m[c * 4 + k]; /* conj(B^dag[k,c]) = B[c,k] */
                rr += a.re * b.re + a.im * b.im;
                ri += a.im * b.re - a.re * b.im;
            }
            C.m[r * 4 + c] = (c64_t){rr, ri};
        }
    }
    return C;
}

static inline su4_t su4_dag_mul(const su4_t *A, const su4_t *B) {
    su4_t C;
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            double rr = 0.0, ri = 0.0;
            for (int k = 0; k < 4; k++) {
                c64_t a = A->m[k * 4 + r];
                c64_t b = B->m[k * 4 + c];
                rr += a.re * b.re + a.im * b.im;
                ri += a.re * b.im - a.im * b.re;
            }
            C.m[r * 4 + c] = (c64_t){rr, ri};
        }
    }
    return C;
}

static inline double su4_u1_ov(const su4_t *A, const su4_t *B) {
    double sr = 0.0, si = 0.0;
    for (int i = 0; i < 16; i++) {
        sr += A->m[i].re * B->m[i].re + A->m[i].im * B->m[i].im;
        si += A->m[i].re * B->m[i].im - A->m[i].im * B->m[i].re;
    }
    return hypot(sr, si) * 0.25;
}

static inline double su4_z4_ov(const su4_t *A, const su4_t *B) {
    double sr = 0.0, si = 0.0;
    for (int i = 0; i < 16; i++) {
        sr += A->m[i].re * B->m[i].re + A->m[i].im * B->m[i].im;
        si += A->m[i].re * B->m[i].im - A->m[i].im * B->m[i].re;
    }
    double ar = fabs(sr), ai = fabs(si);
    return (ar > ai ? ar : ai) * 0.25;
}

static inline double su4_dist_z4(const su4_t *A, const su4_t *B) {
    double f = su4_z4_ov(A, B);
    double d2 = 8.0 * (1.0 - f);
    return d2 > 0.0 ? sqrt(d2) : 0.0;
}

static double su4_unitarity_err(const su4_t *U) {
    su4_t P = su4_dag_mul(U, U);
    double s2 = 0.0;
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            double er = P.m[r * 4 + c].re - (r == c ? 1.0 : 0.0);
            double ei = P.m[r * 4 + c].im;
            s2 += er * er + ei * ei;
        }
    }
    return sqrt(s2);
}

static c64_t su4_det(const su4_t *U) {
    c64_t A[4][4];
    for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++)
            A[r][c] = U->m[r * 4 + c];
    c64_t det = {1.0, 0.0};
    for (int i = 0; i < 4; i++) {
        int piv = i;
        double best = c_abs(A[i][i]);
        for (int r = i + 1; r < 4; r++) {
            double v = c_abs(A[r][i]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-15) return (c64_t){0.0, 0.0};
        if (piv != i) {
            for (int c = i; c < 4; c++) { c64_t t = A[i][c]; A[i][c] = A[piv][c]; A[piv][c] = t; }
            det.re = -det.re; det.im = -det.im;
        }
        det = c_mul(det, A[i][i]);
        double inv = 1.0 / (A[i][i].re * A[i][i].re + A[i][i].im * A[i][i].im);
        c64_t invp = {A[i][i].re * inv, -A[i][i].im * inv};
        for (int r = i + 1; r < 4; r++) {
            c64_t f = c_mul(A[r][i], invp);
            for (int c = i + 1; c < 4; c++)
                A[r][c] = c_sub(A[r][c], c_mul(f, A[i][c]));
        }
    }
    return det;
}

/* Random Haar-like unitary via Gram-Schmidt on complex Gaussian matrix */
static su4_t su4_random(void) {
    su4_t M;
    for (int i = 0; i < 16; i++) M.m[i] = (c64_t){rng_gauss(), rng_gauss()};
    for (int c = 0; c < 4; c++) {
        for (int p = 0; p < c; p++) {
            double rr = 0.0, ri = 0.0;
            for (int r = 0; r < 4; r++) {
                c64_t a = M.m[r * 4 + p], b = M.m[r * 4 + c];
                rr += a.re * b.re + a.im * b.im;
                ri += a.re * b.im - a.im * b.re;
            }
            for (int r = 0; r < 4; r++) {
                c64_t a = M.m[r * 4 + p];
                M.m[r * 4 + c].re -= rr * a.re - ri * a.im;
                M.m[r * 4 + c].im -= rr * a.im + ri * a.re;
            }
        }
        double n2 = 0.0;
        for (int r = 0; r < 4; r++)
            n2 += M.m[r * 4 + c].re * M.m[r * 4 + c].re + M.m[r * 4 + c].im * M.m[r * 4 + c].im;
        double inv = 1.0 / sqrt(n2);
        for (int r = 0; r < 4; r++) {
            M.m[r * 4 + c].re *= inv;
            M.m[r * 4 + c].im *= inv;
        }
    }
    /* Normalize det to 1 so matrix lies in SU(4) */
    c64_t d = su4_det(&M);
    double ang = -0.25 * atan2(d.im, d.re);
    c64_t ph = {cos(ang), sin(ang)};
    for (int i = 0; i < 16; i++) M.m[i] = c_mul(M.m[i], ph);
    return M;
}

/* ============================================================================
 * 16 Sparse 2-Qubit Pauli Operators P_a = sigma_{a0} kron sigma_{a1}
 * ============================================================================ */
static int   g_pcol[16][4];
static c64_t g_pval[16][4];
static su4_t g_pauli[16];
static const int g_gen_pauli[4] = {4, 12, 1, 3}; /* X@I, Z@I, I@X, I@Z */
static uint8_t g_pcomm[16][16];

static void init_paulis(void) {
    static const c64_t sig[4][2][2] = {
        { {{1,0},{0,0}},  {{0,0},{1,0}} },   /* I */
        { {{0,0},{1,0}},  {{1,0},{0,0}} },   /* X */
        { {{0,0},{0,-1}}, {{0,1},{0,0}} },   /* Y */
        { {{1,0},{0,0}},  {{0,0},{-1,0}} }   /* Z */
    };
    for (int a = 0; a < 16; a++) {
        int a0 = a >> 2, a1 = a & 3;
        memset(&g_pauli[a], 0, sizeof(su4_t));
        for (int r = 0; r < 4; r++) {
            int r0 = r >> 1, r1 = r & 1;
            int found = 0;
            for (int c = 0; c < 4; c++) {
                int c0 = c >> 1, c1 = c & 1;
                c64_t v = c_mul(sig[a0][r0][c0], sig[a1][r1][c1]);
                g_pauli[a].m[r * 4 + c] = v;
                if (fabs(v.re) + fabs(v.im) > 0.5) {
                    g_pcol[a][r] = c;
                    g_pval[a][r] = v;
                    found = 1;
                }
            }
            if (!found) { fprintf(stderr, "init_paulis error\n"); exit(1); }
        }
    }
    for (int a = 0; a < 16; a++) {
        for (int b = 0; b < 16; b++) {
            su4_t ab = su4_mul(&g_pauli[a], &g_pauli[b]);
            su4_t ba = su4_mul(&g_pauli[b], &g_pauli[a]);
            double diff = 0.0;
            for (int i = 0; i < 16; i++)
                diff += fabs(ab.m[i].re - ba.m[i].re) + fabs(ab.m[i].im - ba.m[i].im);
            g_pcomm[a][b] = (diff < 1e-9) ? 1 : 0;
        }
    }
}

/* Compute Q = U * P_a * U^dag efficiently using sparse P_a */
static inline void conj_pauli(const su4_t *U, int a, su4_t *Q) {
    /* First T = U * P_a: row r, col g_pcol[a][k] = U[r,k] * g_pval[a][k] */
    c64_t T[16];
    for (int r = 0; r < 4; r++) {
        for (int k = 0; k < 4; k++) {
            int c = g_pcol[a][k];
            T[r * 4 + c] = c_mul(U->m[r * 4 + k], g_pval[a][k]);
        }
    }
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            double rr = 0.0, ri = 0.0;
            for (int k = 0; k < 4; k++) {
                c64_t t = T[r * 4 + k];
                c64_t u = U->m[c * 4 + k];
                rr += t.re * u.re + t.im * u.im;
                ri += t.im * u.re - t.re * u.im;
            }
            Q->m[r * 4 + c] = (c64_t){rr, ri};
        }
    }
}

/* Tr(P_a * Q) / 4 for Hermitian sparse P_a */
static inline c64_t tr_pauli_q4(int a, const su4_t *Q) {
    double rr = 0.0, ri = 0.0;
    for (int r = 0; r < 4; r++) {
        int c = g_pcol[a][r];
        c64_t p = g_pval[a][r];
        c64_t q = Q->m[c * 4 + r];
        rr += p.re * q.re - p.im * q.im;
        ri += p.re * q.im + p.im * q.re;
    }
    return (c64_t){rr * 0.25, ri * 0.25};
}

/* Returns exact 20-bit key in [0, 1<<20) if U is Clifford (tol < 1e-6), else -1. */
static int32_t clifford_key(const su4_t *U, double tol) {
    uint32_t sym = 0u, sgn = 0u;
    su4_t Q;
    for (int k = 0; k < 4; k++) {
        conj_pauli(U, g_gen_pauli[k], &Q);
        int found = -1;
        double fre = 0.0;
        for (int p = 1; p < 16; p++) {
            c64_t t = tr_pauli_q4(p, &Q);
            double ab = hypot(t.re, t.im);
            if (ab > 1.0 - tol && fabs(t.im) < tol) {
                found = p;
                fre = t.re;
                break;
            }
        }
        if (found < 0) return -1;
        sym |= ((uint32_t)found << (k * 4));
        if (fre < 0.0) sgn |= (1u << k);
    }
    return (int32_t)(sym | (sgn << 16));
}

static inline int is_clifford(const su4_t *U) {
    return clifford_key(U, 1e-6) >= 0;
}

static su4_t kron_q(const c64_t U[4], int q) {
    su4_t M;
    memset(&M, 0, sizeof(M));
    if (q == 0) {
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++) {
                M.m[(2 * r) * 4 + (2 * c)] = U[r * 2 + c];
                M.m[(2 * r + 1) * 4 + (2 * c + 1)] = U[r * 2 + c];
            }
    } else {
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++) {
                M.m[r * 4 + c] = U[r * 2 + c];
                M.m[(r + 2) * 4 + (c + 2)] = U[r * 2 + c];
            }
    }
    return M;
}

/* Matrix exponential of -i * H for 4x4 Hermitian H via Taylor (scaled & squared). */
static su4_t su4_exp_minus_iH(const su4_t *H) {
    /* Scale by 2^-s so ||H||_1 / 2^s < 0.25 */
    int s = 4;
    double scale = 1.0 / (double)(1 << s);
    su4_t A;
    for (int i = 0; i < 16; i++) {
        /* -i * (re + i im) = im - i re */
        A.m[i] = (c64_t){H->m[i].im * scale, -H->m[i].re * scale};
    }
    su4_t R = su4_id();
    su4_t term = su4_id();
    for (int k = 1; k <= 24; k++) {
        term = su4_mul(&term, &A);
        double inv = 1.0 / (double)k;
        for (int i = 0; i < 16; i++) {
            term.m[i].re *= inv;
            term.m[i].im *= inv;
            R.m[i].re += term.m[i].re;
            R.m[i].im += term.m[i].im;
        }
    }
    for (int i = 0; i < s; i++) R = su4_mul(&R, &R);
    return R;
}

static su4_t pauli_t_rot(int p) {
    /* exp(-i * (pi/8) * P) = cos(pi/8) I - i sin(pi/8) P */
    double c = cos(M_PI / 8.0), s = sin(M_PI / 8.0);
    su4_t R = su4_id();
    for (int i = 0; i < 16; i++) {
        R.m[i].re *= c;
        R.m[i].re += s * g_pauli[p].m[i].im;
        R.m[i].im -= s * g_pauli[p].m[i].re;
    }
    return R;
}

/* ============================================================================
 * Global C_2 table (11,520 elements, 720 symplectic reps)
 * ============================================================================ */
static su4_t   g_cliff[12000];
static su4_t   g_sp_reps[720];
static int32_t g_key_to_id[1 << 20];
static uint8_t g_sym_seen[1 << 16];
static int     g_n_cliff = 0;
static int     g_n_sp4 = 0;

static int enumerate_clifford(int n_gens, const su4_t *gens, int *sp_out, int *max_key_out,
                              su4_t *out_arr, int32_t *lut) {
    memset(lut, -1, (1u << 20) * sizeof(int32_t));
    memset(g_sym_seen, 0, sizeof(g_sym_seen));
    int cnt = 0, head = 0, nsp = 0;
    su4_t id = su4_id();
    int32_t k0 = clifford_key(&id, 1e-6);
    if (k0 < 0) { fprintf(stderr, "I key failed\n"); exit(1); }
    lut[k0] = cnt;
    g_sym_seen[k0 & 0xFFFFu] = 1;
    nsp = 1;
    if (out_arr) out_arr[cnt] = id;
    su4_t *qbuf = out_arr ? out_arr : (su4_t *)malloc(12000 * sizeof(su4_t));
    if (!out_arr) qbuf[cnt] = id;
    cnt = 1;
    while (head < cnt) {
        su4_t cur = qbuf[head++];
        for (int g = 0; g < n_gens; g++) {
            su4_t nxt = su4_mul(&cur, &gens[g]);
            int32_t k = clifford_key(&nxt, 1e-6);
            if (k < 0) { fprintf(stderr, "non-clifford generator step!\n"); exit(1); }
            if (lut[k] < 0) {
                if (cnt >= 12000) { fprintf(stderr, "overflow > 12000\n"); exit(1); }
                lut[k] = cnt;
                qbuf[cnt] = nxt;
                uint32_t sym = (uint32_t)k & 0xFFFFu;
                if (!g_sym_seen[sym]) {
                    g_sym_seen[sym] = 1;
                    if (sp_out && nsp < 720) g_sp_reps[nsp] = nxt;
                    nsp++;
                }
                cnt++;
            }
        }
    }
    if (!out_arr) free(qbuf);
    if (sp_out) *sp_out = nsp;
    if (max_key_out) *max_key_out = k0;
    return cnt;
}

/* Exact fast C_2 quotient fidelity: max_{C in C_2} |Tr(C^dag U V^dag)| / 4 via 720 x WHT16 */
static double su4_c2_fidelity_fast(const su4_t *U, const su4_t *V) {
    su4_t W = su4_mul_dag(U, V);
    double best = 0.0;
    for (int r = 0; r < g_n_sp4; r++) {
        const su4_t *S = &g_sp_reps[r];
        /* M = S^dag * W */
        double Mr[16], Mi[16];
        for (int row = 0; row < 4; row++) {
            for (int col = 0; col < 4; col++) {
                double rr = 0.0, ri = 0.0;
                for (int k = 0; k < 4; k++) {
                    c64_t a = S->m[k * 4 + row];
                    c64_t b = W.m[k * 4 + col];
                    rr += a.re * b.re + a.im * b.im;
                    ri += a.re * b.im - a.im * b.re;
                }
                Mr[row * 4 + col] = rr;
                Mi[row * 4 + col] = ri;
            }
        }
        for (int a = 0; a < 4; a++) {
            double v0r = Mr[(0 ^ a) * 4 + 0], v0i = Mi[(0 ^ a) * 4 + 0];
            double v1r = Mr[(1 ^ a) * 4 + 1], v1i = Mi[(1 ^ a) * 4 + 1];
            double v2r = Mr[(2 ^ a) * 4 + 2], v2i = Mi[(2 ^ a) * 4 + 2];
            double v3r = Mr[(3 ^ a) * 4 + 3], v3i = Mi[(3 ^ a) * 4 + 3];

            double s01r = v0r + v1r, s01i = v0i + v1i;
            double d01r = v0r - v1r, d01i = v0i - v1i;
            double s23r = v2r + v3r, s23i = v2i + v3i;
            double d23r = v2r - v3r, d23i = v2i - v3i;

            double r0 = s01r + s23r, i0 = s01i + s23i;
            double r1 = d01r + d23r, i1 = d01i + d23i;
            double r2 = s01r - s23r, i2 = s01i - s23i;
            double r3 = d01r - d23r, i3 = d01i - d23i;

            double m0 = r0 * r0 + i0 * i0;
            double m1 = r1 * r1 + i1 * i1;
            double m2 = r2 * r2 + i2 * i2;
            double m3 = r3 * r3 + i3 * i3;
            if (m0 > best) best = m0;
            if (m1 > best) best = m1;
            if (m2 > best) best = m2;
            if (m3 > best) best = m3;
        }
    }
    return sqrt(best) * 0.25;
}

static double su4_c2_fidelity_brute(const su4_t *U, const su4_t *V) {
    su4_t W = su4_mul_dag(U, V);
    double best = 0.0;
    for (int i = 0; i < g_n_cliff; i++) {
        double sr = 0.0, si = 0.0;
        const c64_t *cm = g_cliff[i].m;
        const c64_t *wm = W.m;
        for (int k = 0; k < 16; k++) {
            sr += cm[k].re * wm[k].re + cm[k].im * wm[k].im;
            si += cm[k].re * wm[k].im - cm[k].im * wm[k].re;
        }
        double m = sr * sr + si * si;
        if (m > best) best = m;
    }
    return sqrt(best) * 0.25;
}

static inline double su4_c2_dist(const su4_t *U, const su4_t *V) {
    double f = su4_c2_fidelity_fast(U, V);
    double d2 = 8.0 * (1.0 - f);
    return d2 > 0.0 ? sqrt(d2) : 0.0;
}

/* ============================================================================
 * Left-C_2 Coset Canonical Hash via 15x15 Adjoint Channel Matrix
 * Under U -> C*U, rows are signed-permuted; sign-normalizing & sorting rows
 * yields an exact left-C_2 coset invariant. Collisions verified via is_clifford.
 * ============================================================================ */
static int cmp_row15(const void *pa, const void *pb) {
    const int32_t *a = (const int32_t *)pa;
    const int32_t *b = (const int32_t *)pb;
    for (int j = 0; j < 15; j++) {
        if (a[j] != b[j]) return (a[j] < b[j]) ? -1 : 1;
    }
    return 0;
}

static uint64_t c2_coset_hash(const su4_t *U) {
    int32_t M[15][15];
    su4_t Q[15];
    for (int q = 0; q < 15; q++) conj_pauli(U, q + 1, &Q[q]);
    for (int p = 0; p < 15; p++) {
        int sgn = 0;
        for (int q = 0; q < 15; q++) {
            c64_t t = tr_pauli_q4(p + 1, &Q[q]);
            /* Round to 1e-5 for hash stability across Clifford+T words */
            double v = t.re;
            /* Snap tiny rounding jitter near 0 */
            if (fabs(v) < 1e-6) v = 0.0;
            int32_t iv = (int32_t)llround(v * 10000.0);
            if (sgn == 0 && iv != 0) sgn = (iv > 0) ? 1 : -1;
            M[p][q] = (sgn < 0) ? -iv : iv;
        }
    }
    qsort(M, 15, sizeof(M[0]), cmp_row15);
    /* FNV-1a 64-bit hash */
    uint64_t h = 14695981039346656037ULL;
    for (int p = 0; p < 15; p++) {
        for (int q = 0; q < 15; q++) {
            uint32_t w = (uint32_t)M[p][q];
            h ^= w;
            h *= 1099511628211ULL;
        }
    }
    return h;
}

typedef struct {
    int32_t *buckets;
    int32_t *next;
    uint64_t *hashes;
    su4_t   *mats;
    int     *tcost;
    int      cap;
    int      nbuck;
    int      cnt;
} coset_tbl_t;

static coset_tbl_t coset_tbl_create(int cap, int nbuck) {
    coset_tbl_t T;
    T.cap = cap; T.nbuck = nbuck; T.cnt = 0;
    T.buckets = (int32_t *)malloc((size_t)nbuck * sizeof(int32_t));
    T.next    = (int32_t *)malloc((size_t)cap * sizeof(int32_t));
    T.hashes  = (uint64_t *)malloc((size_t)cap * sizeof(uint64_t));
    T.mats    = (su4_t *)malloc((size_t)cap * sizeof(su4_t));
    T.tcost   = (int *)malloc((size_t)cap * sizeof(int));
    memset(T.buckets, -1, (size_t)nbuck * sizeof(int32_t));
    return T;
}

static void coset_tbl_free(coset_tbl_t *T) {
    free(T->buckets); free(T->next); free(T->hashes); free(T->mats); free(T->tcost);
    memset(T, 0, sizeof(*T));
}

static int coset_tbl_find(const coset_tbl_t *T, const su4_t *U, uint64_t h) {
    uint32_t b = (uint32_t)(h & (uint64_t)(T->nbuck - 1));
    for (int32_t idx = T->buckets[b]; idx >= 0; idx = T->next[idx]) {
        if (T->hashes[idx] == h) {
            su4_t D = su4_mul_dag(U, &T->mats[idx]);
            if (is_clifford(&D)) return idx;
        }
    }
    return -1;
}

/* Returns 1 if inserted new coset, 0 if duplicate */
static int coset_tbl_insert(coset_tbl_t *T, const su4_t *U, int tc) {
    uint64_t h = c2_coset_hash(U);
    if (coset_tbl_find(T, U, h) >= 0) return 0;
    if (T->cnt >= T->cap) return -1;
    uint32_t b = (uint32_t)(h & (uint64_t)(T->nbuck - 1));
    int idx = T->cnt++;
    T->hashes[idx] = h;
    T->mats[idx] = *U;
    T->tcost[idx] = tc;
    T->next[idx] = T->buckets[b];
    T->buckets[b] = idx;
    return 1;
}

/* Block clustering for Benchmark B */
typedef struct { int ba, bb; double ub; } bp_t;
static int cmp_ub_desc(const void *pa, const void *pb) {
    double a = ((const bp_t *)pa)->ub, b = ((const bp_t *)pb)->ub;
    return (a > b) ? -1 : ((a < b) ? 1 : 0);
}

static void cluster_c2_stratified(su4_t *g, int *tc, int n, int bs, int use_c2_metric) {
    uint8_t *used = (uint8_t *)calloc((size_t)n, 1);
    su4_t *ng = (su4_t *)malloc((size_t)n * sizeof(su4_t));
    int *nt = (int *)malloc((size_t)n * sizeof(int));
    int out = 0, max_t = 0;
    for (int i = 0; i < n; i++) if (tc[i] > max_t) max_t = tc[i];
    for (int t = 0; t <= max_t && out < n; t++) {
        while (out < n) {
            int seed = -1;
            for (int i = 0; i < n; i++) if (!used[i] && tc[i] == t) { seed = i; break; }
            if (seed < 0) break;
            used[seed] = 1; ng[out] = g[seed]; nt[out] = tc[seed]; out++;
            int taken = 1;
            while (taken < bs && out < n) {
                int bi = -1; double bf = -1.0;
                for (int i = 0; i < n; i++) if (!used[i] && tc[i] == t) {
                    double f = use_c2_metric ? su4_c2_fidelity_fast(&g[seed], &g[i])
                                             : su4_z4_ov(&g[seed], &g[i]);
                    if (f > bf) { bf = f; bi = i; }
                }
                if (bi < 0) break;
                used[bi] = 1; ng[out] = g[bi]; nt[out] = tc[bi]; out++; taken++;
            }
        }
    }
    memcpy(g, ng, (size_t)n * sizeof(su4_t));
    memcpy(tc, nt, (size_t)n * sizeof(int));
    free(used); free(ng); free(nt);
}

int main(int argc, char **argv) {
    const char *json_path = NULL;
    for (int i = 1; i + 1 < argc; i++) {
        if (strcmp(argv[i], "--json") == 0) json_path = argv[i + 1];
    }

    init_paulis();

    /* Step 1: Enumerate C_2 = <H0, H1, S0, S1, CNOT> */
    const double s2 = 1.0 / sqrt(2.0);
    c64_t Hq[4] = {{0, -s2}, {0, -s2}, {0, -s2}, {0, s2}};
    c64_t Sq[4] = {{s2, -s2}, {0, 0}, {0, 0}, {s2, s2}};
    su4_t cnot; memset(&cnot, 0, sizeof(cnot));
    c64_t ph = {s2, s2};
    cnot.m[0] = ph; cnot.m[5] = ph; cnot.m[11] = ph; cnot.m[14] = ph;
    su4_t cgens[5] = {kron_q(Hq, 0), kron_q(Hq, 1), kron_q(Sq, 0), kron_q(Sq, 1), cnot};
    su4_t lgens[4] = {kron_q(Hq, 0), kron_q(Hq, 1), kron_q(Sq, 0), kron_q(Sq, 1)};

    double t0 = now_ms();
    g_n_cliff = enumerate_clifford(5, cgens, &g_n_sp4, NULL, g_cliff, g_key_to_id);
    double c2_enum_ms = now_ms() - t0;
    /* Fix sp_reps[0] = identity (first symplectic prefix) */
    g_sp_reps[0] = su4_id();

    int32_t *local_lut = (int32_t *)malloc((1u << 20) * sizeof(int32_t));
    int n_sp_loc = 0;
    int n_local = enumerate_clifford(4, lgens, &n_sp_loc, NULL, NULL, local_lut);
    free(local_lut);

    /* Structural assertions */
    double max_uerr = 0.0, max_det_err = 0.0;
    for (int i = 0; i < g_n_cliff; i++) {
        double ue = su4_unitarity_err(&g_cliff[i]);
        if (ue > max_uerr) max_uerr = ue;
        c64_t d = su4_det(&g_cliff[i]);
        double de = fabs(c_abs(d) - 1.0);
        if (de > max_det_err) max_det_err = de;
    }
    int closure_ok = 1;
    for (int t = 0; t < 200; t++) {
        int a = (int)(rng_u64() % (uint64_t)g_n_cliff);
        int b = (int)(rng_u64() % (uint64_t)g_n_cliff);
        su4_t P = su4_mul(&g_cliff[a], &g_cliff[b]);
        int32_t k = clifford_key(&P, 1e-6);
        if (k < 0 || g_key_to_id[k] < 0) { closure_ok = 0; break; }
    }
    /* Wait: re-set g_sp_reps cleanly from g_cliff so all 720 unique symplectic prefixes are represented */
    memset(g_sym_seen, 0, sizeof(g_sym_seen));
    g_n_sp4 = 0;
    for (int i = 0; i < g_n_cliff; i++) {
        int32_t k = clifford_key(&g_cliff[i], 1e-6);
        uint32_t sym = (uint32_t)k & 0xFFFFu;
        if (!g_sym_seen[sym]) {
            g_sym_seen[sym] = 1;
            g_sp_reps[g_n_sp4++] = g_cliff[i];
        }
    }

    printf("[C_2] |C_2|=%d (expected 11520) | |Sp(4,F2)|=%d (expected 720) | |C_1xC_1|=%d (idx %d) | enum=%.1f ms\n",
           g_n_cliff, g_n_sp4, n_local, n_local ? g_n_cliff / n_local : 0, c2_enum_ms);
    printf("[C_2] max_unitarity_err=%.2e max_|det|-1=%.2e closure_200=%s\n",
           max_uerr, max_det_err, closure_ok ? "PASS" : "FAIL");
    if (g_n_cliff != 11520 || g_n_sp4 != 720 || n_local != 576 || !closure_ok || max_uerr > 1e-12) {
        fprintf(stderr, "C_2 structural assertion FAILED!\n");
        return 1;
    }

    /* Verify fast 720 x WHT16 vs brute force 11,520 on 20 random SU(4) pairs */
    double max_wht_err = 0.0, t_fast = 0.0, t_brute = 0.0;
    for (int t = 0; t < 20; t++) {
        su4_t U = su4_random(), V = su4_random();
        double tf = now_ms();
        double ff = su4_c2_fidelity_fast(&U, &V);
        t_fast += now_ms() - tf;
        double tb = now_ms();
        double fb = su4_c2_fidelity_brute(&U, &V);
        t_brute += now_ms() - tb;
        double err = fabs(ff - fb);
        if (err > max_wht_err) max_wht_err = err;
    }
    printf("[WHT16] 20 random SU(4) pairs: max|fast-brute|=%.2e | fast=%.2f ms vs brute=%.2f ms (%.2fx)\n",
           max_wht_err, t_fast, t_brute, t_brute / (t_fast > 1e-9 ? t_fast : 1e-9));
    if (max_wht_err > 1e-12) {
        fprintf(stderr, "WHT16 fidelity check FAILED!\n");
        return 1;
    }

    /* Step 2: Enumerate left-C_2 cosets of Clifford+T via Pauli-T canonical layers */
    su4_t T_rots[15];
    for (int p = 1; p < 16; p++) T_rots[p - 1] = pauli_t_rot(p);

    double tc0 = now_ms();
    coset_tbl_t tbl = coset_tbl_create(8192, 16384);
    su4_t id4 = su4_id();
    coset_tbl_insert(&tbl, &id4, 0);
    int layer_start[5] = {0}, layer_end[5] = {0}, layer_cnt[4] = {0};
    layer_start[0] = 0; layer_end[0] = tbl.cnt; layer_cnt[0] = 1;
    for (int t = 1; t <= 3; t++) {
        layer_start[t] = tbl.cnt;
        for (int i = layer_start[t - 1]; i < layer_end[t - 1]; i++) {
            for (int p = 0; p < 15; p++) {
                su4_t nxt = su4_mul(&tbl.mats[i], &T_rots[p]);
                int rc = coset_tbl_insert(&tbl, &nxt, t);
                if (rc < 0) { fprintf(stderr, "coset table full at T=%d\n", t); break; }
            }
        }
        layer_end[t] = tbl.cnt;
        layer_cnt[t] = layer_end[t] - layer_start[t];
    }
    double coset_ms = now_ms() - tc0;
    int n_le2 = layer_end[2];
    int n_le3 = layer_end[3];
    printf("[Cosets] T=0:%d T=1:%d T=2:%d (<=2:%d) T=3:%d (<=3:%d) built in %.1f ms\n",
           layer_cnt[0], layer_cnt[1], layer_cnt[2], n_le2, layer_cnt[3], n_le3, coset_ms);

    /* Sanity check: verify hash matches exact is_clifford for C_i * A_j */
    for (int k = 0; k < 20; k++) {
        int ci = (int)(rng_u64() % (uint64_t)g_n_cliff);
        int ai = (int)(rng_u64() % (uint64_t)n_le2);
        su4_t W = su4_mul(&g_cliff[ci], &tbl.mats[ai]);
        if (coset_tbl_find(&tbl, &W, c2_coset_hash(&W)) != ai) {
            fprintf(stderr, "coset hash invariance check FAILED at k=%d!\n", k);
            return 1;
        }
    }

    /* Step 3: Benchmark A — Exact T-Optimal MITM over |C_2| x |A| x |B| */
    /* A = T<=2 (181), B = T<=2 (181) => 377,406,720 exact circuits */
    int exact_t4_ok = 0;
    double exact_t4_mitm_ms = 0.0;
    uint64_t total_t4_space = (uint64_t)n_le2 * (uint64_t)n_le2 * (uint64_t)g_n_cliff;
    for (int q = 0; q < 20; q++) {
        int cs = (int)(rng_u64() % (uint64_t)g_n_cliff);
        int ia = layer_start[2] + (int)(rng_u64() % (uint64_t)layer_cnt[2]);
        int ib = layer_start[2] + (int)(rng_u64() % (uint64_t)layer_cnt[2]);
        su4_t tmp = su4_mul(&tbl.mats[ia], &tbl.mats[ib]);
        su4_t tgt = su4_mul(&g_cliff[cs], &tmp);

        double tm = now_ms();
        int best_t = 999, found_c = -1, found_a = -1, found_b = -1;
        for (int b = 0; b < n_le2; b++) {
            su4_t L = su4_mul_dag(&tgt, &tbl.mats[b]);
            int a = coset_tbl_find(&tbl, &L, c2_coset_hash(&L));
            if (a >= 0 && a < n_le2) {
                int tc = tbl.tcost[a] + tbl.tcost[b];
                if (tc < best_t) {
                    su4_t Cmat = su4_mul_dag(&L, &tbl.mats[a]);
                    int32_t ck = clifford_key(&Cmat, 1e-6);
                    if (ck >= 0 && g_key_to_id[ck] >= 0) {
                        best_t = tc; found_c = g_key_to_id[ck]; found_a = a; found_b = b;
                    }
                }
            }
        }
        exact_t4_mitm_ms += now_ms() - tm;
        if (found_c >= 0 && best_t <= 4) {
            su4_t rec = su4_mul(&g_cliff[found_c], &tbl.mats[found_a]);
            rec = su4_mul(&rec, &tbl.mats[found_b]);
            double ov = su4_u1_ov(&rec, &tgt);
            if (fabs(1.0 - ov) < 1e-12) exact_t4_ok++;
        }
    }
    double avg_t4_ms = exact_t4_mitm_ms / 20.0;

    /* T<=3 x T<=2 exact space (> 3B circuits) */
    uint64_t total_t5_space = (uint64_t)n_le3 * (uint64_t)n_le2 * (uint64_t)g_n_cliff;
    int exact_t5_ok = 0;
    double exact_t5_mitm_ms = 0.0;
    for (int q = 0; q < 10; q++) {
        int cs = (int)(rng_u64() % (uint64_t)g_n_cliff);
        int ia = layer_start[3] + (int)(rng_u64() % (uint64_t)layer_cnt[3]);
        int ib = layer_start[2] + (int)(rng_u64() % (uint64_t)layer_cnt[2]);
        su4_t tmp = su4_mul(&tbl.mats[ia], &tbl.mats[ib]);
        su4_t tgt = su4_mul(&g_cliff[cs], &tmp);
        double tm = now_ms();
        int best_t = 999, found_c = -1, found_a = -1, found_b = -1;
        for (int b = 0; b < n_le2; b++) {
            su4_t L = su4_mul_dag(&tgt, &tbl.mats[b]);
            int a = coset_tbl_find(&tbl, &L, c2_coset_hash(&L));
            if (a >= 0) {
                int tc = tbl.tcost[a] + tbl.tcost[b];
                if (tc < best_t) {
                    su4_t Cmat = su4_mul_dag(&L, &tbl.mats[a]);
                    int32_t ck = clifford_key(&Cmat, 1e-6);
                    if (ck >= 0 && g_key_to_id[ck] >= 0) {
                        best_t = tc; found_c = g_key_to_id[ck]; found_a = a; found_b = b;
                    }
                }
            }
        }
        exact_t5_mitm_ms += now_ms() - tm;
        if (found_c >= 0 && best_t <= 5) {
            su4_t rec = su4_mul(&g_cliff[found_c], &tbl.mats[found_a]);
            rec = su4_mul(&rec, &tbl.mats[found_b]);
            if (fabs(1.0 - su4_u1_ov(&rec, &tgt)) < 1e-12) exact_t5_ok++;
        }
    }
    double avg_t5_ms = exact_t5_mitm_ms / 10.0;

    printf("[MITM-Exact T<=4] %d/20 exact (F=1.000000000000) | %.3f ms/query | space=%llu circuits\n",
           exact_t4_ok, avg_t4_ms, (unsigned long long)total_t4_space);
    printf("[MITM-Exact T<=5] %d/10 exact (F=1.000000000000) | %.3f ms/query | space=%llu circuits\n",
           exact_t5_ok, avg_t5_ms, (unsigned long long)total_t5_space);
    if (exact_t4_ok != 20 || exact_t5_ok != 10) {
        fprintf(stderr, "Exact MITM FAILED!\n");
        return 1;
    }

    /* Quick single-eval brute-force estimate for honest context (measure 200 pairs) */
    double tbf_est0 = now_ms();
    volatile double sink = 0.0;
    for (int i = 0; i < 200; i++) {
        su4_t u = su4_mul(&tbl.mats[i % n_le2], &tbl.mats[(i * 7) % n_le2]);
        sink += su4_c2_fidelity_fast(&u, &tbl.mats[0]);
    }
    double per_pair_c2_ms = (now_ms() - tbf_est0) / 200.0;
    (void)sink;
    double est_bf_t4_ms = per_pair_c2_ms * (double)n_le2 * (double)n_le2;
    printf("[MITM-Exact Context] 1 F_C2 eval = %.3f ms => exhaustive 181^2 C_2 scan ~ %.1f s (MITM %.2fx faster)\n",
           per_pair_c2_ms, est_bf_t4_ms * 1e-3, est_bf_t4_ms / (avg_t4_ms > 1e-9 ? avg_t4_ms : 1e-9));

    /* Step 4: Benchmark B — Certified Approximate C_2-Quotient MITM + Dinkelbach Pareto */
    su4_t H;
    memset(&H, 0, sizeof(H));
    for (int i = 0; i < 16; i++) {
        H.m[i].re = 0.37 * g_pauli[15].m[i].re + 0.21 * g_pauli[6].m[i].re + 0.19 * g_pauli[4].m[i].re;
        H.m[i].im = 0.37 * g_pauli[15].m[i].im + 0.21 * g_pauli[6].m[i].im + 0.19 * g_pauli[4].m[i].im;
    }
    su4_t tgt_cont = su4_exp_minus_iH(&H);

    const int BS = 16;
    int nA = n_le2, nB = n_le2;
    su4_t *A = (su4_t *)malloc((size_t)nA * sizeof(su4_t));
    su4_t *B = (su4_t *)malloc((size_t)nB * sizeof(su4_t));
    int *tA = (int *)malloc((size_t)nA * sizeof(int));
    int *tB = (int *)malloc((size_t)nB * sizeof(int));
    memcpy(A, tbl.mats, (size_t)nA * sizeof(su4_t));
    memcpy(B, tbl.mats, (size_t)nB * sizeof(su4_t));
    memcpy(tA, tbl.tcost, (size_t)nA * sizeof(int));
    memcpy(tB, tbl.tcost, (size_t)nB * sizeof(int));

    cluster_c2_stratified(A, tA, nA, BS, 1); /* left-C_2 metric */
    cluster_c2_stratified(B, tB, nB, BS, 0); /* right Z_4 metric */

    int nbA = (nA + BS - 1) / BS;
    int nbB = (nB + BS - 1) / BS;
    double *RA = (double *)calloc((size_t)nbA, sizeof(double));
    double *RB = (double *)calloc((size_t)nbB, sizeof(double));
    int *minTA = (int *)malloc((size_t)nbA * sizeof(int));
    int *minTB = (int *)malloc((size_t)nbB * sizeof(int));
    double avg_rA = 0.0, avg_rB = 0.0;
    for (int ba = 0; ba < nbA; ba++) {
        int i0 = ba * BS, i1 = i0 + BS; if (i1 > nA) i1 = nA;
        minTA[ba] = tA[i0];
        for (int i = i0; i < i1; i++) {
            double d = su4_c2_dist(&A[i], &A[i0]);
            if (d > RA[ba]) RA[ba] = d;
            if (tA[i] < minTA[ba]) minTA[ba] = tA[i];
        }
        RA[ba] = RA[ba] * (1.0 + 1e-10) + 1e-12;
        avg_rA += RA[ba];
    }
    avg_rA /= (double)nbA;
    for (int bb = 0; bb < nbB; bb++) {
        int j0 = bb * BS, j1 = j0 + BS; if (j1 > nB) j1 = nB;
        minTB[bb] = tB[j0];
        for (int j = j0; j < j1; j++) {
            double d = su4_dist_z4(&B[j], &B[j0]);
            if (d > RB[bb]) RB[bb] = d;
            if (tB[j] < minTB[bb]) minTB[bb] = tB[j];
        }
        RB[bb] = RB[bb] * (1.0 + 1e-10) + 1e-12;
        avg_rB += RB[bb];
    }
    avg_rB /= (double)nbB;
    double avg_r_total = 0.5 * (avg_rA + avg_rB);
    printf("[Cluster] nbA=%d (avg_rA=%.3f under d_C2) | nbB=%d (avg_rB=%.3f under d_Z4) | avg_r=%.3f (vs Phase 1 2.56)\n",
           nbA, avg_rA, nbB, avg_rB, avg_r_total);

    /* Compute exhaustive 181 x 181 F_C2 reference matrix once (reused for exactness check across c_T) */
    double tbf0 = now_ms();
    double *F_mat = (double *)malloc((size_t)nA * (size_t)nB * sizeof(double));
    for (int i = 0; i < nA; i++) {
        for (int j = 0; j < nB; j++) {
            su4_t u = su4_mul(&A[i], &B[j]);
            F_mat[i * nB + j] = su4_c2_fidelity_fast(&u, &tgt_cont);
        }
    }
    double bf_ms = now_ms() - tbf0;
    printf("[Approx Reference] exhaustive %dx%d=%d F_C2 evals computed in %.1f ms (eq. %.2fs -> %llu Clifford+T circuits)\n",
           nA, nB, nA * nB, bf_ms, bf_ms * 1e-3, (unsigned long long)total_t4_space);

    double cTs[3] = {0.5, 2.0, 8.0};
    double res_spd[3] = {0}, res_mtms[3] = {0}, res_fid[3] = {0}, res_openpct[3] = {0};
    int res_t[3] = {0}, res_opened[3] = {0}, res_totbp[3] = {0}, res_exact[3] = {0};
    bp_t *bp = (bp_t *)malloc((size_t)nbA * nbB * sizeof(bp_t));
    int rc_all = 0;

    for (int ci = 0; ci < 3; ci++) {
        double c_T = cTs[ci];
        double bf_val = -1.0, bf_fid = 0.0; int bf_t = 0;
        for (int i = 0; i < nA; i++) {
            for (int j = 0; j < nB; j++) {
                double f = F_mat[i * nB + j];
                double v = f / ((double)(tA[i] + tB[j]) + c_T);
                if (v > bf_val) { bf_val = v; bf_fid = f; bf_t = tA[i] + tB[j]; }
            }
        }

        double tm = now_ms(), lam = 0.0, best_v = -1.0, best_f = 0.0;
        int best_t = 0, opened = 0, tot_bp = 0;
        for (int it = 0; it < 12; it++) {
            double bh = -1e30, nf = 0.0; int nt = 0;
            int np = 0;
            for (int ba = 0; ba < nbA; ba++) {
                for (int bb = 0; bb < nbB; bb++) {
                    su4_t mu = su4_mul(&A[ba * BS], &B[bb * BS]);
                    double dlb = su4_c2_dist(&mu, &tgt_cont) - RA[ba] - RB[bb];
                    if (dlb < 0.0) dlb = 0.0;
                    double ub_f = 1.0 - (dlb * dlb) * 0.125;
                    if (ub_f > 1.0) ub_f = 1.0;
                    double ub_h = ub_f - lam * ((double)(minTA[ba] + minTB[bb]) + c_T);
                    bp[np++] = (bp_t){ba, bb, ub_h};
                }
            }
            tot_bp += np;
            qsort(bp, (size_t)np, sizeof(bp_t), cmp_ub_desc);
            for (int p = 0; p < np; p++) {
                if (bp[p].ub + 1e-12 < bh) break;
                opened++;
                int ba = bp[p].ba, bb = bp[p].bb;
                int ia1 = (ba + 1) * BS; if (ia1 > nA) ia1 = nA;
                int ib1 = (bb + 1) * BS; if (ib1 > nB) ib1 = nB;
                for (int i = ba * BS; i < ia1; i++) {
                    for (int j = bb * BS; j < ib1; j++) {
                        su4_t u = su4_mul(&A[i], &B[j]);
                        double f = su4_c2_fidelity_fast(&u, &tgt_cont);
                        double h = f - lam * ((double)(tA[i] + tB[j]) + c_T);
                        if (h > bh) { bh = h; nf = f; nt = tA[i] + tB[j]; }
                    }
                }
            }
            double nl = nf / ((double)nt + c_T);
            best_f = nf; best_t = nt; best_v = nl;
            if (nl <= lam + 1e-12) break;
            lam = nl;
        }
        double mt_ms = now_ms() - tm;
        int ex = (fabs(best_v - bf_val) < 1e-12);
        if (!ex) rc_all = 1;
        double spd = bf_ms / (mt_ms > 1e-6 ? mt_ms : 1e-6);
        double pct = 100.0 * (double)opened / (double)tot_bp;
        res_spd[ci] = spd; res_mtms[ci] = mt_ms; res_fid[ci] = best_f;
        res_openpct[ci] = pct; res_t[ci] = best_t; res_opened[ci] = opened;
        res_totbp[ci] = tot_bp; res_exact[ci] = ex;
        printf("[C_2 Approx c_T=%.1f] %.2fx (%.1f ms vs %.1f ms BF) | %d/%d blks (%.1f%%) | fid=%.4f T=%d (bf_fid=%.4f bf_T=%d) exact=%s\n",
               c_T, spd, mt_ms, bf_ms, opened, tot_bp, pct, best_f, best_t, bf_fid, bf_t, ex ? "YES" : "NO");
    }

    /* Also measure standalone certified C_2 MITM (pure fidelity, no Dinkelbach loop) */
    double tm_f = now_ms();
    int np = 0, op_f = 0;
    double best_fid_mitm = -1.0; int best_t_mitm = 0;
    for (int ba = 0; ba < nbA; ba++) {
        for (int bb = 0; bb < nbB; bb++) {
            su4_t mu = su4_mul(&A[ba * BS], &B[bb * BS]);
            double dlb = su4_c2_dist(&mu, &tgt_cont) - RA[ba] - RB[bb];
            if (dlb < 0.0) dlb = 0.0;
            double ub_f = 1.0 - (dlb * dlb) * 0.125;
            if (ub_f > 1.0) ub_f = 1.0;
            bp[np++] = (bp_t){ba, bb, ub_f};
        }
    }
    qsort(bp, (size_t)np, sizeof(bp_t), cmp_ub_desc);
    for (int p = 0; p < np; p++) {
        if (bp[p].ub + 1e-12 < best_fid_mitm) break;
        op_f++;
        int ba = bp[p].ba, bb = bp[p].bb;
        int ia1 = (ba + 1) * BS; if (ia1 > nA) ia1 = nA;
        int ib1 = (bb + 1) * BS; if (ib1 > nB) ib1 = nB;
        for (int i = ba * BS; i < ia1; i++) {
            for (int j = bb * BS; j < ib1; j++) {
                su4_t u = su4_mul(&A[i], &B[j]);
                double f = su4_c2_fidelity_fast(&u, &tgt_cont);
                if (f > best_fid_mitm) { best_fid_mitm = f; best_t_mitm = tA[i] + tB[j]; }
            }
        }
    }
    double mitm_fid_ms = now_ms() - tm_f;
    double bf_max_f = -1.0;
    for (int i = 0; i < nA * nB; i++) if (F_mat[i] > bf_max_f) bf_max_f = F_mat[i];
    int ex_fid = (fabs(best_fid_mitm - bf_max_f) < 1e-12);
    if (!ex_fid) rc_all = 1;
    printf("[C_2 Pure-Fid MITM] %.2fx (%.1f ms vs %.1f ms BF) | %d/%d blks (%.1f%%) | fid=%.6f T=%d exact=%s\n",
           bf_ms / (mitm_fid_ms > 1e-6 ? mitm_fid_ms : 1e-6), mitm_fid_ms, bf_ms, op_f, np,
           100.0 * (double)op_f / (double)np, best_fid_mitm, best_t_mitm, ex_fid ? "YES" : "NO");

    if (json_path) {
        FILE *jf = fopen(json_path, "w");
        if (jf) {
            fprintf(jf, "{\n"
                        "  \"clifford_group\": {\n"
                        "    \"order_c2\": %d,\n"
                        "    \"order_sp4_f2\": %d,\n"
                        "    \"order_local_c1xc1\": %d,\n"
                        "    \"index_local\": %d,\n"
                        "    \"enum_ms\": %.2f,\n"
                        "    \"max_unitarity_err\": %.3e,\n"
                        "    \"max_det_err\": %.3e,\n"
                        "    \"closure_200_pass\": %s,\n"
                        "    \"wht16_max_err_vs_brute\": %.3e,\n"
                        "    \"wht16_fast_ms\": %.3f,\n"
                        "    \"wht16_brute_ms\": %.3f,\n"
                        "    \"wht16_speedup\": %.2f\n"
                        "  },\n"
                        "  \"cosets\": {\n"
                        "    \"t0\": %d,\n"
                        "    \"t1\": %d,\n"
                        "    \"t2\": %d,\n"
                        "    \"t3\": %d,\n"
                        "    \"le2\": %d,\n"
                        "    \"le3\": %d,\n"
                        "    \"build_ms\": %.2f\n"
                        "  },\n"
                        "  \"exact_mitm\": {\n"
                        "    \"t4_queries\": 20,\n"
                        "    \"t4_exact\": %d,\n"
                        "    \"t4_avg_ms\": %.4f,\n"
                        "    \"t4_circuit_space\": %llu,\n"
                        "    \"t4_est_bf_ms\": %.2f,\n"
                        "    \"t4_est_speedup\": %.1f,\n"
                        "    \"t5_queries\": 10,\n"
                        "    \"t5_exact\": %d,\n"
                        "    \"t5_avg_ms\": %.4f,\n"
                        "    \"t5_circuit_space\": %llu\n"
                        "  },\n"
                        "  \"approx_clustering\": {\n"
                        "    \"block_sz\": %d,\n"
                        "    \"nb_a\": %d,\n"
                        "    \"nb_b\": %d,\n"
                        "    \"avg_r_a_c2\": %.4f,\n"
                        "    \"avg_r_b_z4\": %.4f,\n"
                        "    \"avg_r_combined\": %.4f,\n"
                        "    \"phase1_avg_r_unquotiented\": 2.56,\n"
                        "    \"bf_ms\": %.2f,\n"
                        "    \"pure_fid_mitm_ms\": %.2f,\n"
                        "    \"pure_fid_speedup\": %.2f,\n"
                        "    \"pure_fid_opened\": %d,\n"
                        "    \"pure_fid_total\": %d,\n"
                        "    \"pure_fid_value\": %.6f,\n"
                        "    \"pure_fid_t\": %d,\n"
                        "    \"pure_fid_exact\": %s\n"
                        "  },\n"
                        "  \"dinkelbach_pareto\": [\n",
                    g_n_cliff, g_n_sp4, n_local, g_n_cliff / n_local, c2_enum_ms,
                    max_uerr, max_det_err, closure_ok ? "true" : "false",
                    max_wht_err, t_fast, t_brute, t_brute / (t_fast > 1e-9 ? t_fast : 1e-9),
                    layer_cnt[0], layer_cnt[1], layer_cnt[2], layer_cnt[3], n_le2, n_le3, coset_ms,
                    exact_t4_ok, avg_t4_ms, (unsigned long long)total_t4_space,
                    est_bf_t4_ms, est_bf_t4_ms / (avg_t4_ms > 1e-9 ? avg_t4_ms : 1e-9),
                    exact_t5_ok, avg_t5_ms, (unsigned long long)total_t5_space,
                    BS, nbA, nbB, avg_rA, avg_rB, avg_r_total,
                    bf_ms, mitm_fid_ms, bf_ms / (mitm_fid_ms > 1e-6 ? mitm_fid_ms : 1e-6),
                    op_f, np, best_fid_mitm, best_t_mitm, ex_fid ? "true" : "false");
            for (int ci = 0; ci < 3; ci++) {
                fprintf(jf, "    {\"c_T\": %.1f, \"speedup\": %.2f, \"mitm_ms\": %.2f, \"bf_ms\": %.2f, "
                            "\"opened\": %d, \"total\": %d, \"open_pct\": %.1f, \"fid\": %.6f, \"T\": %d, \"exact\": %s}%s\n",
                        cTs[ci], res_spd[ci], res_mtms[ci], bf_ms, res_opened[ci], res_totbp[ci],
                        res_openpct[ci], res_fid[ci], res_t[ci], res_exact[ci] ? "true" : "false",
                        ci < 2 ? "," : "");
            }
            fprintf(jf, "  ]\n}\n");
            fclose(jf);
            printf("[JSON] wrote %s\n", json_path);
        }
    }

    free(bp); free(F_mat); free(RA); free(RB); free(minTA); free(minTB);
    free(A); free(B); free(tA); free(tB);
    coset_tbl_free(&tbl);
    return rc_all;
}
