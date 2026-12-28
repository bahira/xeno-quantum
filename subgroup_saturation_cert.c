/*
 * subgroup_saturation_cert.c — Finite Subgroup Quotient-Saturation Certificate for C_2
 *
 * Phase 3 R&D for xeno-quantum (MIT License, pure C99, zero external deps):
 *   Reuses the exact 20-bit Pauli-conjugation Clifford tableau (|C_2| = 11,520) to
 *   run level-by-level quotient-length certificates log_2(|C_2| / |<S>_m|) on 4
 *   candidate gate sets, certifying exact saturation when |<S>_{m+1}| == |<S>_m|.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { double re, im; } c64_t;
typedef struct { c64_t m[16]; } su4_t;

static inline c64_t c_mul(c64_t a, c64_t b) {
    return (c64_t){a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
static su4_t su4_id(void) {
    su4_t M; memset(&M, 0, sizeof(M));
    for (int i = 0; i < 4; i++) M.m[i * 4 + i].re = 1.0;
    return M;
}
static inline su4_t su4_mul(const su4_t *A, const su4_t *B) {
    su4_t C;
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) {
        double rr = 0.0, ri = 0.0;
        for (int k = 0; k < 4; k++) {
            c64_t a = A->m[r * 4 + k], b = B->m[k * 4 + c];
            rr += a.re * b.re - a.im * b.im;
            ri += a.re * b.im + a.im * b.re;
        }
        C.m[r * 4 + c] = (c64_t){rr, ri};
    }
    return C;
}

static int   g_pcol[16][4];
static c64_t g_pval[16][4];
static su4_t g_pauli[16];
static const int g_gen_pauli[4] = {4, 12, 1, 3}; /* X@I, Z@I, I@X, I@Z */

static void init_paulis(void) {
    static const c64_t sig[4][2][2] = {
        { {{1,0},{0,0}},  {{0,0},{1,0}} },
        { {{0,0},{1,0}},  {{1,0},{0,0}} },
        { {{0,0},{0,-1}}, {{0,1},{0,0}} },
        { {{1,0},{0,0}},  {{0,0},{-1,0}} }
    };
    for (int a = 0; a < 16; a++) {
        int a0 = a >> 2, a1 = a & 3;
        for (int r = 0; r < 4; r++) {
            int r0 = r >> 1, r1 = r & 1;
            for (int c = 0; c < 4; c++) {
                int c0 = c >> 1, c1 = c & 1;
                c64_t v = c_mul(sig[a0][r0][c0], sig[a1][r1][c1]);
                g_pauli[a].m[r * 4 + c] = v;
                if (fabs(v.re) + fabs(v.im) > 0.5) {
                    g_pcol[a][r] = c;
                    g_pval[a][r] = v;
                }
            }
        }
    }
}

static inline void conj_pauli(const su4_t *U, int a, su4_t *Q) {
    c64_t T[16];
    for (int r = 0; r < 4; r++) for (int k = 0; k < 4; k++) {
        int c = g_pcol[a][k];
        T[r * 4 + c] = c_mul(U->m[r * 4 + k], g_pval[a][k]);
    }
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) {
        double rr = 0.0, ri = 0.0;
        for (int k = 0; k < 4; k++) {
            c64_t t = T[r * 4 + k], u = U->m[c * 4 + k];
            rr += t.re * u.re + t.im * u.im;
            ri += t.im * u.re - t.re * u.im;
        }
        Q->m[r * 4 + c] = (c64_t){rr, ri};
    }
}

static int32_t clifford_key(const su4_t *U) {
    uint32_t sym = 0u, sgn = 0u;
    su4_t Q;
    for (int k = 0; k < 4; k++) {
        conj_pauli(U, g_gen_pauli[k], &Q);
        int found = -1; double fre = 0.0;
        for (int p = 1; p < 16; p++) {
            double rr = 0.0, ri = 0.0;
            for (int r = 0; r < 4; r++) {
                int c = g_pcol[p][r];
                c64_t pv = g_pval[p][r], qv = Q.m[c * 4 + r];
                rr += pv.re * qv.re - pv.im * qv.im;
                ri += pv.re * qv.im + pv.im * qv.re;
            }
            rr *= 0.25; ri *= 0.25;
            if (hypot(rr, ri) > 1.0 - 1e-6 && fabs(ri) < 1e-6) {
                found = p; fre = rr; break;
            }
        }
        if (found < 0) return -1;
        sym |= ((uint32_t)found << (k * 4));
        if (fre < 0.0) sgn |= (1u << k);
    }
    return (int32_t)(sym | (sgn << 16));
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

typedef struct {
    const char *name;
    const char *gens_desc;
    int final_order;
    int depth;
    double residual_bits;
    int complete;
    int level_sizes[32];
    int n_levels;
} cert_res_t;

static cert_res_t run_cert(const char *name, const char *desc, const su4_t *gens, int n_gens, int target_order) {
    cert_res_t R;
    memset(&R, 0, sizeof(R));
    R.name = name; R.gens_desc = desc;

    int32_t *seen = (int32_t *)malloc((1u << 20) * sizeof(int32_t));
    su4_t *q = (su4_t *)malloc(12000 * sizeof(su4_t));
    memset(seen, 0, (1u << 20) * sizeof(int32_t));

    int cnt = 0, head = 0;
    su4_t id = su4_id();
    int32_t k0 = clifford_key(&id);
    seen[k0] = 1;
    q[cnt++] = id;
    int level_end = cnt;
    if (R.n_levels < 32) R.level_sizes[R.n_levels++] = cnt;

    int depth = 0;
    while (head < level_end) {
        int next_end = cnt;
        while (head < level_end) {
            su4_t cur = q[head++];
            for (int g = 0; g < n_gens; g++) {
                su4_t nxt = su4_mul(&cur, &gens[g]);
                int32_t k = clifford_key(&nxt);
                if (k < 0) { fprintf(stderr, "non-clifford step!\n"); exit(1); }
                if (!seen[k]) {
                    seen[k] = 1;
                    q[next_end++] = nxt;
                }
            }
        }
        cnt = next_end;
        depth++;
        if (R.n_levels < 32) R.level_sizes[R.n_levels++] = cnt;
        if (cnt == level_end) break; /* Exact saturation: |<S>_{m+1}| == |<S>_m| */
        level_end = cnt;
    }

    R.final_order = cnt;
    R.depth = depth - 1;
    R.residual_bits = log2((double)target_order / (double)cnt);
    R.complete = (cnt == target_order) ? 1 : 0;
    printf("[SAT-CERT] %-20s | |<S>|=%5d / %d | sat_depth=%2d | residual=%.4f bits | %s\n",
           name, cnt, target_order, R.depth, R.residual_bits, R.complete ? "CERTIFIED_COMPLETE" : "INCOMPLETE");
    free(seen); free(q);
    return R;
}

int main(int argc, char **argv) {
    const char *json_path = NULL;
    for (int i = 1; i + 1 < argc; i++) {
        if (strcmp(argv[i], "--json") == 0) json_path = argv[i + 1];
    }

    init_paulis();
    const double s2 = 1.0 / sqrt(2.0);
    c64_t Hq[4] = {{0, -s2}, {0, -s2}, {0, -s2}, {0, s2}};
    c64_t Sq[4] = {{s2, -s2}, {0, 0}, {0, 0}, {s2, s2}};
    su4_t cnot; memset(&cnot, 0, sizeof(cnot));
    c64_t ph = {s2, s2};
    cnot.m[0] = ph; cnot.m[5] = ph; cnot.m[11] = ph; cnot.m[14] = ph;

    su4_t swp; memset(&swp, 0, sizeof(swp));
    swp.m[0] = ph; swp.m[6] = ph; swp.m[9] = ph; swp.m[15] = ph;

    su4_t s1[4] = {kron_q(Hq, 0), kron_q(Hq, 1), kron_q(Sq, 0), kron_q(Sq, 1)};
    su4_t s2g[5] = {s1[0], s1[1], s1[2], s1[3], swp};
    su4_t s3[5] = {g_pauli[4], g_pauli[12], g_pauli[1], g_pauli[3], cnot};
    su4_t s4[5] = {s1[0], s1[1], s1[2], s1[3], cnot};

    const int C2 = 11520;
    cert_res_t res[4];
    res[0] = run_cert("Local_C1xC1",   "{H0, H1, S0, S1}",       s1, 4, C2);
    res[1] = run_cert("Local_plus_SWAP","{H0, H1, S0, S1, SWAP}", s2g, 5, C2);
    res[2] = run_cert("Pauli_plus_CNOT","{X0, Z0, X1, Z1, CNOT}", s3, 5, C2);
    res[3] = run_cert("Full_Clifford", "{H0, H1, S0, S1, CNOT}", s4, 5, C2);

    if (res[0].final_order != 576 || res[1].final_order != 1152 ||
        res[2].final_order != 32 || res[3].final_order != 11520) {
        fprintf(stderr, "Unexpected subgroup orders!\n");
        return 1;
    }

    if (json_path) {
        FILE *jf = fopen(json_path, "w");
        if (jf) {
            fprintf(jf, "{\n  \"target_group\": \"C_2 (2-qubit Clifford / Z_4)\",\n  \"target_order\": %d,\n  \"certificates\": [\n", C2);
            for (int i = 0; i < 4; i++) {
                fprintf(jf, "    {\"name\": \"%s\", \"generators\": \"%s\", \"order\": %d, \"index\": %d, "
                            "\"sat_depth\": %d, \"residual_bits\": %.4f, \"complete\": %s, \"levels\": [",
                        res[i].name, res[i].gens_desc, res[i].final_order, C2 / res[i].final_order,
                        res[i].depth, res[i].residual_bits, res[i].complete ? "true" : "false");
                for (int l = 0; l < res[i].n_levels; l++) {
                    fprintf(jf, "%d%s", res[i].level_sizes[l], l + 1 < res[i].n_levels ? "," : "");
                }
                fprintf(jf, "]}%s\n", i < 3 ? "," : "");
            }
            fprintf(jf, "  ]\n}\n");
            fclose(jf);
            printf("[JSON] wrote %s\n", json_path);
        }
    }
    return 0;
}
