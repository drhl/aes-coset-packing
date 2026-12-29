/*
 * Experiment 20-CMR & 21b-CMR (6-Round 1+3+2 Dual-GPU CUDA — Exact CMR SR(6, 4, 4, 4)):
 *   64-bit block, 64-bit key, GF(2^4) mod X^4+X+1 (0x13), unstarred last_mc=True,
 *   published CMR Sec. 2.2 S-box 6B542E7A9DFC3108 (0 fixed points, S(1)=B),
 *   standard CMR Sec. 2.3 cyclic AES RotWord key schedule (k1, k2, k3, k0).
 *
 * Modes:
 *   ./exp20_cmr_6r_gpu --dump-vectors
 *   ./exp20_cmr_6r_gpu [N_KEYS] [CSV_PATH] [SEED]                   (exp20-CMR: N distinct random keys)
 *   ./exp20_cmr_6r_gpu --fixed-key <R_STRUCTS> [CSV_PATH] [SEED]    (exp21b-CMR: 1 fixed key x R disjoint structs)
 *
 * Compile (RTX PRO 6000 Blackwell, CUDA 13.0):
 *   nvcc -O3 -arch=sm_120 -Xcompiler -O3,-fopenmp,-Wall,-Wextra \
 *        code/exp20_cmr_6r_gpu.cu -o code/exp20_cmr_6r_gpu -lm
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <omp.h>
#include <cuda_runtime.h>

#define MASTER_SEED_6R          0xC362000000016ULL
#define D_SMALL                 4096
#define STRUCT_SIZE             65536
#define K0_BATCH                64
#define MAX_MATCHES_PER_BATCH   1024
#define PRE_PER_DSET_6R         128
#define BOOTSTRAP_B             2000

#define CUDA_CHECK(call) do { \
    cudaError_t _e = (call); \
    if (_e != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(_e)); \
        exit(1); \
    } \
} while (0)

/* ============================================================================
 * 1. Exact Cid-Murphy-Robshaw SR(6, 4, 4, 4) Specification (CPU + GPU)
 * ============================================================================ */
static uint8_t GM4[16][16];
static uint8_t S4[16], IS4[16];
static const uint8_t RCON4[8] = {0x1, 0x2, 0x4, 0x8, 0x3, 0x6, 0xC, 0xB};

/* Precomputed R1 inverse map: base_x1[d * 16 + x] = 16-bit packed (X^1[0], X^1[5], X^1[10], X^1[15])
 * such that MC(SR(SB(X^1)))[0..3] = (x, d_1, d_2, d_3) for d = d_1 | (d_2<<4) | (d_3<<8). */
static uint16_t h_base_x1[STRUCT_SIZE];

__constant__ uint8_t d_S4[16];
__constant__ uint8_t d_IS4[16];
__constant__ uint8_t d_E_IS4[16];
__constant__ uint8_t d_B_IS4[16];
__constant__ uint8_t d_D_IS4[16];
__constant__ uint8_t d_9_IS4[16];

static void init_small_aes_tables(void) {
    for (int a = 0; a < 16; a++) {
        for (int b = 0; b < 16; b++) {
            uint8_t p = 0, aa = (uint8_t)a, bb = (uint8_t)b;
            for (int k = 0; k < 4; k++) {
                if (bb & 1) p ^= aa;
                uint8_t hi = aa & 0x8;
                aa = (uint8_t)((aa << 1) & 0xF);
                if (hi) aa ^= 0x3;
                bb >>= 1;
            }
            GM4[a][b] = p;
        }
    }
    uint8_t inv[16]; inv[0] = 0;
    for (int a = 1; a < 16; a++)
        for (int b = 1; b < 16; b++)
            if (GM4[a][b] == 1) { inv[a] = (uint8_t)b; break; }
    static const uint8_t CMR_EXPECTED[16] = {
        0x6, 0xB, 0x5, 0x4, 0x2, 0xE, 0x7, 0xA,
        0x9, 0xD, 0xF, 0xC, 0x3, 0x1, 0x0, 0x8
    };
    for (int x = 0; x < 16; x++) {
        uint8_t p1 = inv[x];
        uint8_t p2 = GM4[p1][p1];
        uint8_t p4 = GM4[p2][p2];
        uint8_t p8 = GM4[p4][p4];
        uint8_t y = (uint8_t)(0x6 ^ GM4[0x5][p1] ^ GM4[0x1][p2] ^ GM4[0xC][p4] ^ GM4[0x5][p8]);
        assert(y == CMR_EXPECTED[x]);
        assert(y != (uint8_t)x); /* 0 fixed points */
        S4[x] = y;
        IS4[y] = (uint8_t)x;
    }
    int seen[16] = {0};
    for (int x = 0; x < 16; x++) { assert(IS4[S4[x]] == x); seen[S4[x]]++; }
    for (int x = 0; x < 16; x++) assert(seen[x] == 1);
    /* Published SageMath SR(1,1,1,4) one-cell encryption vectors (P=1, K in {2,3} -> C=0) */
    assert((S4[0x1 ^ 0x2] ^ (S4[0x2] ^ 0x1)) == 0x0);
    assert((S4[0x1 ^ 0x3] ^ (S4[0x3] ^ 0x1)) == 0x0);

    /* Build exact R1 inverse diagonal map h_base_x1[d * 16 + w0] */
    int used[STRUCT_SIZE]; memset(used, 0, sizeof(used));
    for (int d = 0; d < D_SMALL; d++) {
        uint8_t w1 = (uint8_t)( d       & 0xF);
        uint8_t w2 = (uint8_t)((d >> 4) & 0xF);
        uint8_t w3 = (uint8_t)((d >> 8) & 0xF);
        for (int w0 = 0; w0 < 16; w0++) {
            uint8_t z0 = (uint8_t)(GM4[0xE][w0] ^ GM4[0xB][w1] ^ GM4[0xD][w2] ^ GM4[0x9][w3]);
            uint8_t z1 = (uint8_t)(GM4[0x9][w0] ^ GM4[0xE][w1] ^ GM4[0xB][w2] ^ GM4[0xD][w3]);
            uint8_t z2 = (uint8_t)(GM4[0xD][w0] ^ GM4[0x9][w1] ^ GM4[0xE][w2] ^ GM4[0xB][w3]);
            uint8_t z3 = (uint8_t)(GM4[0xB][w0] ^ GM4[0xD][w1] ^ GM4[0x9][w2] ^ GM4[0xE][w3]);
            uint16_t x1_pack = (uint16_t)(
                ((uint16_t)IS4[z0]) |
                ((uint16_t)IS4[z1] << 4) |
                ((uint16_t)IS4[z2] << 8) |
                ((uint16_t)IS4[z3] << 12));
            h_base_x1[(d << 4) | w0] = x1_pack;
            used[x1_pack]++;
        }
    }
    for (int i = 0; i < STRUCT_SIZE; i++) assert(used[i] == 1);
}

static void upload_constants_to_current_gpu(void) {
    uint8_t e_is[16], b_is[16], d_is[16], n_is[16];
    for (int x = 0; x < 16; x++) {
        e_is[x] = GM4[0xE][IS4[x]];
        b_is[x] = GM4[0xB][IS4[x]];
        d_is[x] = GM4[0xD][IS4[x]];
        n_is[x] = GM4[0x9][IS4[x]];
    }
    CUDA_CHECK(cudaMemcpyToSymbol(d_S4,    S4,   sizeof(S4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_IS4,   IS4,  sizeof(IS4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_E_IS4, e_is, sizeof(e_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_B_IS4, b_is, sizeof(b_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_D_IS4, d_is, sizeof(d_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_9_IS4, n_is, sizeof(n_is)));
}

static inline void mix_columns4(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0 = in[4*c], a1 = in[4*c+1], a2 = in[4*c+2], a3 = in[4*c+3];
        out[4*c+0] = (uint8_t)(GM4[2][a0] ^ GM4[3][a1] ^ a2 ^ a3);
        out[4*c+1] = (uint8_t)(a0 ^ GM4[2][a1] ^ GM4[3][a2] ^ a3);
        out[4*c+2] = (uint8_t)(a0 ^ a1 ^ GM4[2][a2] ^ GM4[3][a3]);
        out[4*c+3] = (uint8_t)(GM4[3][a0] ^ a1 ^ a2 ^ GM4[2][a3]);
    }
}

static inline void inv_mix_columns4(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0 = in[4*c], a1 = in[4*c+1], a2 = in[4*c+2], a3 = in[4*c+3];
        out[4*c+0] = (uint8_t)(GM4[0xE][a0] ^ GM4[0xB][a1] ^ GM4[0xD][a2] ^ GM4[0x9][a3]);
        out[4*c+1] = (uint8_t)(GM4[0x9][a0] ^ GM4[0xE][a1] ^ GM4[0xB][a2] ^ GM4[0xD][a3]);
        out[4*c+2] = (uint8_t)(GM4[0xD][a0] ^ GM4[0x9][a1] ^ GM4[0xE][a2] ^ GM4[0xB][a3]);
        out[4*c+3] = (uint8_t)(GM4[0xB][a0] ^ GM4[0xD][a1] ^ GM4[0x9][a2] ^ GM4[0xE][a3]);
    }
}

static inline void shift_rows4(const uint8_t in[16], uint8_t out[16]) {
    out[0]  = in[0];  out[1]  = in[5];  out[2]  = in[10]; out[3]  = in[15];
    out[4]  = in[4];  out[5]  = in[9];  out[6]  = in[14]; out[7]  = in[3];
    out[8]  = in[8];  out[9]  = in[13]; out[10] = in[2];  out[11] = in[7];
    out[12] = in[12]; out[13] = in[1];  out[14] = in[6];  out[15] = in[11];
}

static void sr_key_expand(const uint8_t mk[16], int nr, uint8_t rks[][16]) {
    uint8_t W[32][4];
    for (int c = 0; c < 4; c++)
        for (int r = 0; r < 4; r++) W[c][r] = mk[4*c + r];
    for (int i = 4; i < 4 * (nr + 1); i++) {
        uint8_t t[4]; memcpy(t, W[i-1], 4);
        if (i % 4 == 0) {
            uint8_t t0 = t[0];
            t[0] = (uint8_t)(S4[t[1]] ^ RCON4[i/4 - 1]);
            t[1] = S4[t[2]]; t[2] = S4[t[3]]; t[3] = S4[t0];
        }
        for (int r = 0; r < 4; r++) W[i][r] = (uint8_t)(W[i-4][r] ^ t[r]);
    }
    for (int rd = 0; rd <= nr; rd++)
        for (int c = 0; c < 4; c++)
            for (int r = 0; r < 4; r++) rks[rd][4*c + r] = W[4*rd + c][r];
}

/* Exact backward AES-128 key schedule inversion from K_6 back to master key K_0! */
static void sr_key_invert_from_k6(const uint8_t k6[16], uint8_t mk_out[16]) {
    uint8_t W[28][4];
    for (int c = 0; c < 4; c++)
        for (int r = 0; r < 4; r++) W[24 + c][r] = k6[4*c + r];
    for (int i = 27; i >= 4; i--) {
        uint8_t t[4]; memcpy(t, W[i-1], 4);
        if (i % 4 == 0) {
            uint8_t t0 = t[0];
            t[0] = (uint8_t)(S4[t[1]] ^ RCON4[i/4 - 1]);
            t[1] = S4[t[2]]; t[2] = S4[t[3]]; t[3] = S4[t0];
        }
        for (int r = 0; r < 4; r++) W[i-4][r] = (uint8_t)(W[i][r] ^ t[r]);
    }
    for (int c = 0; c < 4; c++)
        for (int r = 0; r < 4; r++) mk_out[4*c + r] = W[c][r];
}

/* Black-box 6-round SR(6, 4, 4, 4) oracle (last_mc = 1) */
static inline void sr6_encrypt_blackbox(const uint8_t pt[16], const uint8_t rks[7][16], uint8_t ct[16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    for (int r = 1; r <= 6; r++) {
        for (int b = 0; b < 16; b++) y[b] = S4[st[b]];
        shift_rows4(y, z);
        mix_columns4(z, w);
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
    }
    memcpy(ct, st, 16);
}

/* External auditor helper (NEVER called by attacker!): encrypt + capture true W^4[0] & payload20 (X^2[0], X^3[0..3]) */
static inline void oracle6_encrypt_and_audit(const uint8_t pt[16], const uint8_t rks[7][16],
                                             uint8_t ct[16], uint8_t *true_w4_0, uint32_t *true_p20,
                                             uint8_t true_w1_col0[4]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    uint32_t p20 = 0;
    for (int r = 1; r <= 6; r++) {
        for (int b = 0; b < 16; b++) y[b] = S4[st[b]];
        shift_rows4(y, z);
        mix_columns4(z, w);
        if (r == 1 && true_w1_col0) {
            true_w1_col0[0] = w[0]; true_w1_col0[1] = w[1];
            true_w1_col0[2] = w[2]; true_w1_col0[3] = w[3];
        }
        if (r == 4) *true_w4_0 = w[0];
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
        if (r == 1) p20 |= ((uint32_t)st[0]) << 16; /* X^2[0] */
        if (r == 2) {
            /* X^3[0..3] */
            p20 |= ((uint32_t)st[0] << 12) | ((uint32_t)st[1] << 8) |
                   ((uint32_t)st[2] << 4)  | ((uint32_t)st[3]);
        }
    }
    *true_p20 = p20;
    memcpy(ct, st, 16);
}

typedef struct { uint64_t s[2]; } rng_t;
__host__ __device__ static inline uint64_t rng_next(rng_t *r) {
    uint64_t s1 = r->s[0], s0 = r->s[1];
    r->s[0] = s0; s1 ^= s1 << 23;
    r->s[1] = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
    return r->s[1] + s0;
}
__host__ __device__ static inline void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[0] = z ^ (z >> 31);
    z = seed + 0x3c6ef372fe94f82bULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[1] = z ^ (z >> 31);
}
__host__ __device__ static inline uint64_t mix64(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
    return k ^ (k >> 33);
}

/* ============================================================================
 * 2. Key-Independent 3-Round Offline Table H (Exact Same Spec as Exp 19!)
 * ============================================================================ */
typedef struct { uint64_t sig; uint32_t payload20; } raw_h_entry_t;

typedef struct {
    int mc;
    uint8_t c_tgt[4];
    uint32_t nbuckets;
    uint32_t bucket_mask;
    uint32_t *offset;
    uint64_t *sigs;
    uint32_t *payloads;
    uint64_t n_entries;
    double   build_sec;
    size_t   packed_bytes;
    size_t   actual_ram_bytes;
} h_table_t;

typedef struct {
    int mc;
    uint8_t c_tgt[4];
    uint32_t bucket_mask;
    uint32_t *d_offset;
    uint64_t *d_sigs;
    uint32_t *d_payloads;
} gpu_h_table_t;

static void free_h_table(h_table_t *ht) {
    free(ht->offset); free(ht->sigs); free(ht->payloads);
    memset(ht, 0, sizeof(*ht));
}

static void build_offline_H(h_table_t *ht, int mc, const uint8_t c_tgt[4]) {
    double t0 = omp_get_wtime();
    memset(ht, 0, sizeof(*ht));
    ht->mc = mc;
    for (int i = 0; i < mc; i++) ht->c_tgt[i] = c_tgt[i];
    uint32_t nbuckets = (mc == 4) ? (1U << 21) : (1U << 24);
    ht->nbuckets = nbuckets;
    ht->bucket_mask = nbuckets - 1U;

    int max_t = omp_get_max_threads();
    raw_h_entry_t **tbuf = (raw_h_entry_t **)calloc((size_t)max_t, sizeof(raw_h_entry_t *));
    uint64_t *tcnt = (uint64_t *)calloc((size_t)max_t, sizeof(uint64_t));
    uint64_t est_cap = (mc == 4) ? (1ULL << 20) + (1ULL << 18) : (1ULL << 24) + (1ULL << 21);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t lcap = (est_cap / (uint64_t)max_t) * 2 + 4096;
        raw_h_entry_t *lb = (raw_h_entry_t *)malloc((size_t)lcap * sizeof(raw_h_entry_t));
        uint64_t lcnt = 0;

        int ta_head[65536];
        memset(ta_head, -1, sizeof(ta_head));
        int ta_next[256];
        uint64_t ta_vec[256];
        const int n_bkt = (mc == 4) ? 65536 : 4096;
        uint16_t tgt_key = 0;
        for (int i = 0; i < mc; i++) tgt_key |= (uint16_t)((uint16_t)c_tgt[i] << (4 * i));
        uint16_t mask_mc = (uint16_t)(n_bkt - 1);

        #pragma omp for schedule(static)
        for (uint32_t outer = 0; outer < (1U << 20); outer++) {
            uint8_t x2_0 = (uint8_t)((outer >> 16) & 0xF);
            uint8_t x3_0 = (uint8_t)((outer >> 12) & 0xF);
            uint8_t x3_1 = (uint8_t)((outer >>  8) & 0xF);
            uint8_t x3_2 = (uint8_t)((outer >>  4) & 0xF);
            uint8_t x3_3 = (uint8_t)( outer        & 0xF);

            uint8_t y2_base = S4[x2_0];
            uint8_t z3_0b = S4[x3_0], z3_13b = S4[x3_1], z3_10b = S4[x3_2], z3_7b = S4[x3_3];
            uint8_t dw3_0[16], dw3_5[16], dw3_10[16], dw3_15[16];
            dw3_0[0] = dw3_5[0] = dw3_10[0] = dw3_15[0] = 0;
            for (int i = 1; i < 16; i++) {
                uint8_t dy2  = (uint8_t)(S4[x2_0 ^ i] ^ y2_base);
                uint8_t dz0  = (uint8_t)(S4[x3_0 ^ GM4[2][dy2]] ^ z3_0b);
                uint8_t dz13 = (uint8_t)(S4[x3_1 ^ dy2]         ^ z3_13b);
                uint8_t dz10 = (uint8_t)(S4[x3_2 ^ dy2]         ^ z3_10b);
                uint8_t dz7  = (uint8_t)(S4[x3_3 ^ GM4[3][dy2]] ^ z3_7b);
                dw3_0[i]  = GM4[2][dz0];
                dw3_5[i]  = dz7;
                dw3_10[i] = GM4[2][dz10];
                dw3_15[i] = dz13;
            }

            uint64_t v0[16], v5[16], v10[16], v15[16];
            for (int x = 0; x < 16; x++) {
                uint64_t a0 = 0, a5 = 0, a10 = 0, a15 = 0;
                for (int i = 0; i < 16; i++) {
                    a0  |= ((uint64_t)GM4[2][S4[x ^ dw3_0[i]]])  << (4 * i);
                    a5  |= ((uint64_t)GM4[3][S4[x ^ dw3_5[i]]])  << (4 * i);
                    a10 |= ((uint64_t)       S4[x ^ dw3_10[i]])  << (4 * i);
                    a15 |= ((uint64_t)       S4[x ^ dw3_15[i]])  << (4 * i);
                }
                v0[x] = a0; v5[x] = a5; v10[x] = a10; v15[x] = a15;
            }

            uint16_t used_bkts[256];
            int n_used = 0;
            for (int a = 0; a < 256; a++) {
                uint64_t av = v0[a >> 4] ^ v5[a & 0xF];
                ta_vec[a] = av;
                uint16_t key = (uint16_t)((av & mask_mc) ^ tgt_key);
                if (ta_head[key] == -1) used_bkts[n_used++] = key;
                ta_next[a] = ta_head[key];
                ta_head[key] = a;
            }
            for (int b = 0; b < 256; b++) {
                uint64_t bv = v10[b >> 4] ^ v15[b & 0xF];
                uint16_t key = (uint16_t)(bv & mask_mc);
                for (int a = ta_head[key]; a != -1; a = ta_next[a]) {
                    uint64_t full_w4 = ta_vec[a] ^ bv;
                    uint64_t sig = full_w4 >> (4 * mc);
                    if (lcnt >= lcap) {
                        lcap *= 2;
                        lb = (raw_h_entry_t *)realloc(lb, (size_t)lcap * sizeof(raw_h_entry_t));
                        assert(lb != NULL);
                    }
                    lb[lcnt].sig = sig;
                    lb[lcnt].payload20 = outer;
                    lcnt++;
                }
            }
            for (int u = 0; u < n_used; u++) ta_head[used_bkts[u]] = -1;
        }
        tbuf[tid] = lb; tcnt[tid] = lcnt;
    }

    uint64_t tot = 0;
    for (int t = 0; t < max_t; t++) tot += tcnt[t];
    ht->n_entries = tot;
    ht->offset   = (uint32_t *)calloc((size_t)(nbuckets + 1), sizeof(uint32_t));
    ht->sigs     = (uint64_t *)malloc((size_t)tot * sizeof(uint64_t));
    ht->payloads = (uint32_t *)malloc((size_t)tot * sizeof(uint32_t));
    uint32_t *counts = (uint32_t *)calloc((size_t)nbuckets, sizeof(uint32_t));
    assert(ht->offset && ht->sigs && ht->payloads && counts);

    const uint64_t mask36 = (1ULL << 36) - 1ULL;
    for (int t = 0; t < max_t; t++)
        for (uint64_t j = 0; j < tcnt[t]; j++)
            counts[(uint32_t)(mix64(tbuf[t][j].sig & mask36) & ht->bucket_mask)]++;

    uint32_t acc = 0;
    for (uint32_t b = 0; b < nbuckets; b++) { ht->offset[b] = acc; acc += counts[b]; }
    ht->offset[nbuckets] = acc;

    uint32_t *cursor = (uint32_t *)malloc((size_t)nbuckets * sizeof(uint32_t));
    memcpy(cursor, ht->offset, (size_t)nbuckets * sizeof(uint32_t));
    for (int t = 0; t < max_t; t++) {
        for (uint64_t j = 0; j < tcnt[t]; j++) {
            uint64_t sig = tbuf[t][j].sig;
            uint32_t bkt = (uint32_t)(mix64(sig & mask36) & ht->bucket_mask);
            uint32_t pos = cursor[bkt]++;
            ht->sigs[pos] = sig;
            ht->payloads[pos] = tbuf[t][j].payload20;
        }
        free(tbuf[t]);
    }
    free(cursor); free(counts); free(tbuf); free(tcnt);

    ht->build_sec = omp_get_wtime() - t0;
    ht->packed_bytes = (size_t)((tot * (uint64_t)(21 - mc) + 1ULL) / 2ULL);
    ht->actual_ram_bytes = (size_t)(nbuckets + 1) * sizeof(uint32_t)
                         + (size_t)tot * (sizeof(uint64_t) + sizeof(uint32_t));
}

static void upload_h_table_to_gpu(const h_table_t *ht, gpu_h_table_t *gh) {
    gh->mc = ht->mc;
    for (int i = 0; i < 4; i++) gh->c_tgt[i] = ht->c_tgt[i];
    gh->bucket_mask = ht->bucket_mask;
    CUDA_CHECK(cudaMalloc(&gh->d_offset,   (size_t)(ht->nbuckets + 1) * sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&gh->d_sigs,     (size_t)ht->n_entries * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&gh->d_payloads, (size_t)ht->n_entries * sizeof(uint32_t)));
    CUDA_CHECK(cudaMemcpy(gh->d_offset,   ht->offset,   (size_t)(ht->nbuckets + 1) * sizeof(uint32_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(gh->d_sigs,     ht->sigs,     (size_t)ht->n_entries * sizeof(uint64_t),      cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(gh->d_payloads, ht->payloads, (size_t)ht->n_entries * sizeof(uint32_t),      cudaMemcpyHostToDevice));
}

static void free_gpu_h_table(gpu_h_table_t *gh) {
    cudaFree(gh->d_offset); cudaFree(gh->d_sigs); cudaFree(gh->d_payloads);
}

/* ============================================================================
 * 3. GPU 6-Round Online Kernel (1+3+2: Exhaustive K0 Diagonal Sweep!)
 * ============================================================================ */
typedef struct {
    uint16_t k0_u16;
    uint16_t d;
    uint32_t payload20;
    uint8_t  x0, kh6_0, kh6_13, kh6_10, kh6_7, kh5_0, k4_0, flags; /* bit0=is_true_full, bit1=col_bkt, bit2=is_true_k0 */
} gpu_match6_t;

typedef struct {
    uint32_t match_count;
    uint32_t match_overflow;
    uint64_t online_sboxes;
    uint64_t s1_ops;
    uint64_t h_probes;
    uint64_t h_chain_steps;
    /* Split wrong-K0 vs true-K0 (wrong backward key) POST FP telemetry! */
    uint64_t n_post_wk0;
    uint64_t fp_post_wk0[5];
    uint64_t n_post_tk0;
    uint64_t fp_post_tk0[5];
    /* Pre-selection FP baseline (wrong candidates BEFORE mc filter) */
    uint64_t n_pre;
    uint64_t fp_pre[5];
} gpu_batch_stats6_t;

__device__ static inline uint64_t warp_reduce_sum_u64(uint64_t v) {
    for (int off = 16; off > 0; off >>= 1)
        v += __shfl_down_sync(0xFFFFFFFFU, v, off);
    return v;
}

/* Grid: dim3(D_SMALL=4096, k0_cnt), Block: 256 threads
 *   - Reads d_base_x1[d*16 + x] and d_struct_chat4[base_x1 ^ k0_u16] (BOTH 128 KiB -> 100% L2 resident!)
 *   - Runs PRE baseline (PRE_PER_DSET threads = 32 -> 2^33 PRE samples/key -> ~32 expected 48b/52b PRE hits/key!)
 *   - Runs lossless Online2 + Online3 + full CSR H scan over all N_TRANS translates! */
template<int MC, int N_TRANS, int PRE_PER_DSET>
__global__ void kernel_online_6r(const uint16_t * __restrict__ d_base_x1,
                                 const uint16_t * __restrict__ d_struct_chat4,
                                 gpu_h_table_t ht,
                                 uint32_t k0_start,
                                 uint16_t true_k0_u16,
                                 uint8_t tk6_0, uint8_t tk6_13, uint8_t tk6_10, uint8_t tk6_7,
                                 uint8_t tkh5_0, uint8_t tk4_0,
                                 uint64_t pre_seed,
                                 gpu_batch_stats6_t * __restrict__ bstats,
                                 gpu_match6_t * __restrict__ matches) {
    const int d       = blockIdx.x;
    const uint16_t k0 = (uint16_t)(k0_start + blockIdx.y);
    const int tid     = threadIdx.x;
    const int is_true_k0 = (k0 == true_k0_u16);

    __shared__ uint8_t  s_e0[16][16];
    __shared__ uint8_t  s_b13[16][16];
    __shared__ uint8_t  s_d10[16][16];
    __shared__ uint8_t  s_n7[16][16];
    __shared__ uint8_t  s_u01[256][16];
    __shared__ int32_t  s_head[4096];
    __shared__ int16_t  s_next[4096];
    __shared__ uint8_t  s_hi4[4096];
    __shared__ uint8_t  s_sc_k4[16][4];
    __shared__ uint64_t s_red[8][15];

    /* 1. Load 16 ciphertexts of delta-set (k0, d) via exact R1 inverse map & precompute e0, b13, d10, n7 */
    {
        int k = tid >> 4;
        int x = tid & 0xF;
        uint16_t p_idx = d_base_x1[(d << 4) | x] ^ k0;
        uint16_t packed = d_struct_chat4[p_idx];
        s_e0[k][x]  = d_E_IS4[( packed        & 0xF) ^ k];
        s_b13[k][x] = d_B_IS4[((packed >>  4) & 0xF) ^ k];
        s_d10[k][x] = d_D_IS4[((packed >>  8) & 0xF) ^ k];
        s_n7[k][x]  = d_9_IS4[((packed >> 12) & 0xF) ^ k];
        if (tid < 16) {
            #pragma unroll
            for (int i = 0; i < MC; i++) s_sc_k4[tid][i] = d_S4[ht.c_tgt[i] ^ tid];
        }
    }
    __syncthreads();

    const uint64_t mask36 = (1ULL << 36) - 1ULL;
    const uint64_t mask40 = (1ULL << 40) - 1ULL;
    const uint64_t mask44 = (1ULL << 44) - 1ULL;
    const uint64_t mask48 = (1ULL << 48) - 1ULL;
    const uint64_t mask52 = (1ULL << 52) - 1ULL;
    const uint64_t full_mask = (MC == 4) ? mask48 : mask52;

    uint64_t l_on_sb = (tid == 0) ? (4ULL * 16ULL * 16ULL) : 0ULL;
    uint64_t l_hp = 0, l_hs = 0, l_npost = 0, l_npre = 0;
    uint64_t l_fp[5]  = {0, 0, 0, 0, 0};
    uint64_t l_pre[5] = {0, 0, 0, 0, 0};

    /* 2. Pre-selection FP baseline (PRE_PER_DSET random wrong tuples BEFORE mc filter) */
    if (tid < PRE_PER_DSET) {
        rng_t prng;
        uint64_t sid = (((uint64_t)k0 << 20) | ((uint64_t)d << 8) | (uint64_t)tid);
        rng_seed(&prng, pre_seed ^ (sid * 0x9e3779b97f4a7c15ULL));
        uint64_t rv = rng_next(&prng);
        int x0      = (N_TRANS == 16) ? (int)(rv & 0xF) : 0;
        uint8_t c0  = (uint8_t)((rv >>  4) & 0xF);
        uint8_t c13 = (uint8_t)((rv >>  8) & 0xF);
        uint8_t c10 = (uint8_t)((rv >> 12) & 0xF);
        uint8_t c7  = (uint8_t)((rv >> 16) & 0xF);
        uint8_t kh5 = (uint8_t)((rv >> 20) & 0xF);
        uint8_t k4  = (uint8_t)((rv >> 24) & 0xF);
        int is_true_all = (is_true_k0 && c0 == tk6_0 && c13 == tk6_13 && c10 == tk6_10 &&
                           c7 == tk6_7 && kh5 == tkh5_0 && k4 == tk4_0);
        if (!is_true_all) {
            uint64_t sig = 0;
            #pragma unroll
            for (int i = MC; i < 16; i++) {
                int idx = x0 ^ i;
                uint8_t z5 = (uint8_t)(s_e0[c0][idx] ^ s_b13[c13][idx] ^ s_d10[c10][idx] ^ s_n7[c7][idx] ^ kh5);
                uint8_t w4 = (uint8_t)(d_IS4[z5] ^ k4);
                sig |= ((uint64_t)w4) << (4 * (i - MC));
            }
            l_npre = 1;
            uint32_t bkt = (uint32_t)(mix64(sig & mask36) & ht.bucket_mask);
            uint32_t beg = ht.d_offset[bkt], end = ht.d_offset[bkt + 1];
            for (uint32_t p = beg; p < end; p++) {
                uint64_t diff = ht.d_sigs[p] ^ sig;
                if ((diff & mask36) == 0) {
                    l_pre[0]++;
                    if ((diff & mask40) == 0) {
                        l_pre[1]++;
                        if ((diff & mask44) == 0) {
                            l_pre[2]++;
                            if ((diff & mask48) == 0) {
                                l_pre[3]++;
                                if (MC == 3 && (diff & mask52) == 0) l_pre[4]++;
                            }
                        }
                    }
                }
            }
        }
    }

    /* 3. Online attack across all N_TRANS translates of (k0, d) */
    for (int x0 = 0; x0 < N_TRANS; x0++) {
        #pragma unroll
        for (int j = 0; j < 16; j++) s_head[tid + (j << 8)] = -1;
        __syncthreads();

        /* Online2 */
        {
            int ab  = tid;
            int c0  = ab >> 4;
            int c13 = ab & 0xF;
            uint8_t u_loc[16];
            #pragma unroll
            for (int i = 0; i < 16; i++) {
                uint8_t uv = (uint8_t)(s_e0[c0][x0 ^ i] ^ s_b13[c13][x0 ^ i]);
                u_loc[i] = uv;
                s_u01[ab][i] = uv;
            }
            uint8_t a0 = u_loc[0], a1 = u_loc[1], a2 = u_loc[2], a3 = (MC == 4) ? u_loc[3] : 0;
            #pragma unroll
            for (int k4 = 0; k4 < 16; k4++) {
                int id = (ab << 4) | k4;
                uint32_t bkt = ((uint32_t)(a0 ^ s_sc_k4[k4][0]))
                             | ((uint32_t)(a1 ^ s_sc_k4[k4][1]) << 4)
                             | ((uint32_t)(a2 ^ s_sc_k4[k4][2]) << 8);
                if (MC == 4) s_hi4[id] = (uint8_t)(a3 ^ s_sc_k4[k4][3]);
                int old = atomicExch(&s_head[bkt], id);
                s_next[id] = (int16_t)old;
            }
        }
        __syncthreads();

        /* Online3 */
        {
            uint8_t c10 = (uint8_t)(tid >> 4);
            uint8_t c7  = (uint8_t)(tid & 0xF);
            uint8_t v23[16];
            #pragma unroll
            for (int i = 0; i < 16; i++)
                v23[i] = (uint8_t)(s_d10[c10][x0 ^ i] ^ s_n7[c7][x0 ^ i]);
            uint8_t v0 = v23[0], v1 = v23[1], v2 = v23[2], v3 = (MC == 4) ? v23[3] : 0;

            for (int kh5 = 0; kh5 < 16; kh5++) {
                uint32_t pbkt = ((uint32_t)(v0 ^ kh5))
                              | ((uint32_t)(v1 ^ kh5) << 4)
                              | ((uint32_t)(v2 ^ kh5) << 8);
                uint8_t phi4 = (MC == 4) ? (uint8_t)(v3 ^ kh5) : 0;

                for (int id = s_head[pbkt]; id != -1; id = (int)s_next[id]) {
                    if (MC == 4 && s_hi4[id] != phi4) continue;
                    int ab = id >> 4;
                    uint8_t c0  = (uint8_t)(ab >> 4);
                    uint8_t c13 = (uint8_t)(ab & 0xF);
                    uint8_t k4  = (uint8_t)(id & 0xF);

                    uint64_t sig = 0;
                    #pragma unroll
                    for (int i = MC; i < 16; i++) {
                        uint8_t z5 = (uint8_t)(s_u01[ab][i] ^ v23[i] ^ kh5);
                        uint8_t w4 = (uint8_t)(d_IS4[z5] ^ k4);
                        sig |= ((uint64_t)w4) << (4 * (i - MC));
                    }
                    l_on_sb += (uint64_t)(16 - MC);
                    l_hp++;

                    int is_true_all = (is_true_k0 && c0 == tk6_0 && c13 == tk6_13 && c10 == tk6_10 &&
                                       c7 == tk6_7 && kh5 == tkh5_0 && k4 == tk4_0);
                    if (!is_true_all) l_npost++;

                    uint32_t hbkt = (uint32_t)(mix64(sig & mask36) & ht.bucket_mask);
                    uint32_t beg = ht.d_offset[hbkt], end = ht.d_offset[hbkt + 1];
                    l_hs += (uint64_t)(end - beg);
                    for (uint32_t p = beg; p < end; p++) {
                        uint64_t diff = ht.d_sigs[p] ^ sig;
                        if (!is_true_all && (diff & mask36) == 0) {
                            l_fp[0]++;
                            if ((diff & mask40) == 0) {
                                l_fp[1]++;
                                if ((diff & mask44) == 0) {
                                    l_fp[2]++;
                                    if ((diff & mask48) == 0) {
                                        l_fp[3]++;
                                        if (MC == 3 && (diff & mask52) == 0) l_fp[4]++;
                                    }
                                }
                            }
                        }
                        if ((diff & full_mask) == 0) {
                            uint32_t m_idx = atomicAdd(&bstats->match_count, 1U);
                            if (m_idx < MAX_MATCHES_PER_BATCH) {
                                gpu_match6_t *m = &matches[m_idx];
                                m->k0_u16    = k0;
                                m->d         = (uint16_t)d;
                                m->payload20 = ht.d_payloads[p];
                                m->x0        = (uint8_t)x0;
                                m->kh6_0     = c0;
                                m->kh6_13    = c13;
                                m->kh6_10    = c10;
                                m->kh6_7     = c7;
                                m->kh5_0     = (uint8_t)kh5;
                                m->k4_0      = k4;
                                m->flags     = (uint8_t)((is_true_all ? 1 : 0) |
                                                         (((end - beg) > 1) ? 2 : 0) |
                                                         (is_true_k0 ? 4 : 0));
                            } else {
                                atomicAdd(&bstats->match_overflow, 1U);
                            }
                        }
                    }
                }
            }
        }
        __syncthreads();
    }

    /* 4. Block-wide reduction -> single atomicAdd per counter into bstats */
    uint64_t vals[15] = {
        l_on_sb, l_hp, l_hs, l_npost, l_npre,
        l_fp[0], l_fp[1], l_fp[2], l_fp[3], l_fp[4],
        l_pre[0], l_pre[1], l_pre[2], l_pre[3], l_pre[4]
    };
    int warp = tid >> 5, lane = tid & 31;
    #pragma unroll
    for (int c = 0; c < 15; c++) {
        uint64_t ws = warp_reduce_sum_u64(vals[c]);
        if (lane == 0) s_red[warp][c] = ws;
    }
    __syncthreads();
    if (tid < 15) {
        uint64_t tot = 0;
        #pragma unroll
        for (int w = 0; w < 8; w++) tot += s_red[w][tid];
        if (tot > 0) {
            if (tid == 0) atomicAdd((unsigned long long *)&bstats->online_sboxes, (unsigned long long)tot);
            else if (tid == 1) atomicAdd((unsigned long long *)&bstats->h_probes,      (unsigned long long)tot);
            else if (tid == 2) atomicAdd((unsigned long long *)&bstats->h_chain_steps, (unsigned long long)tot);
            else if (tid == 3) {
                if (is_true_k0) atomicAdd((unsigned long long *)&bstats->n_post_tk0, (unsigned long long)tot);
                else            atomicAdd((unsigned long long *)&bstats->n_post_wk0, (unsigned long long)tot);
            }
            else if (tid == 4) atomicAdd((unsigned long long *)&bstats->n_pre, (unsigned long long)tot);
            else if (tid >= 5 && tid <= 9) {
                int fi = tid - 5;
                if (is_true_k0) atomicAdd((unsigned long long *)&bstats->fp_post_tk0[fi], (unsigned long long)tot);
                else            atomicAdd((unsigned long long *)&bstats->fp_post_wk0[fi], (unsigned long long)tot);
            } else {
                int fi = tid - 10;
                atomicAdd((unsigned long long *)&bstats->fp_pre[fi], (unsigned long long)tot);
            }
        }
    }
    if (tid == 0) {
        atomicAdd((unsigned long long *)&bstats->s1_ops, (unsigned long long)(8192ULL * (uint64_t)N_TRANS));
    }
}

/* ============================================================================
 * 4. Full 64-Bit Master-Key Recovery From a Single 6-Round H Match (Zero Cheats!)
 * ============================================================================ */
typedef struct { uint64_t dsig60; int32_t next; } hc_entry_t;

static int recover_remaining_col(const uint8_t chat[16][16], int col,
                                 const uint8_t dw3[16][16],
                                 uint8_t out_kh6_diag[4][4], int *n_out,
                                 uint64_t *kr_ops) {
    const int x4_idx[4] = {
        4 * col + 0,
        4 * ((col + 1) & 3) + 1,
        4 * ((col + 2) & 3) + 2,
        4 * ((col + 3) & 3) + 3
    };
    const int c6_idx[4] = {
        4 * col + 0,
        4 * ((col + 3) & 3) + 1,
        4 * ((col + 2) & 3) + 2,
        4 * ((col + 1) & 3) + 3
    };

    uint64_t v0[16], v1[16], v2[16], v3[16];
    for (int x = 0; x < 16; x++) {
        uint64_t a0 = 0, a1 = 0, a2 = 0, a3 = 0;
        uint8_t b0 = GM4[2][S4[x]], b1 = GM4[3][S4[x]], b2 = S4[x], b3 = S4[x];
        for (int i = 1; i < 16; i++) {
            a0 |= ((uint64_t)(GM4[2][S4[x ^ dw3[i][x4_idx[0]]]] ^ b0)) << (4 * (i - 1));
            a1 |= ((uint64_t)(GM4[3][S4[x ^ dw3[i][x4_idx[1]]]] ^ b1)) << (4 * (i - 1));
            a2 |= ((uint64_t)(       S4[x ^ dw3[i][x4_idx[2]]]  ^ b2)) << (4 * (i - 1));
            a3 |= ((uint64_t)(       S4[x ^ dw3[i][x4_idx[3]]]  ^ b3)) << (4 * (i - 1));
        }
        v0[x] = a0; v1[x] = a1; v2[x] = a2; v3[x] = a3;
    }

    int32_t *head = (int32_t *)malloc(65536 * sizeof(int32_t));
    hc_entry_t *ent = (hc_entry_t *)malloc(65536 * sizeof(hc_entry_t));
    assert(head && ent);
    memset(head, -1, 65536 * sizeof(int32_t));
    int pos = 0;
    for (int x0 = 0; x0 < 16; x0++) {
        for (int x1 = 0; x1 < 16; x1++) {
            uint64_t u = v0[x0] ^ v1[x1];
            for (int x2 = 0; x2 < 16; x2++) {
                uint64_t uv = u ^ v2[x2];
                for (int x3 = 0; x3 < 16; x3++) {
                    uint64_t d = uv ^ v3[x3];
                    uint16_t bkt = (uint16_t)(d & 0xFFFFU);
                    ent[pos].dsig60 = d;
                    ent[pos].next = head[bkt];
                    head[bkt] = pos++;
                }
            }
        }
    }

    uint8_t t0[16][16], t1[16][16], t2[16][16], t3[16][16];
    for (int k = 0; k < 16; k++) {
        for (int i = 0; i < 16; i++) {
            t0[k][i] = GM4[0xE][IS4[chat[i][c6_idx[0]] ^ k]];
            t1[k][i] = GM4[0xB][IS4[chat[i][c6_idx[1]] ^ k]];
            t2[k][i] = GM4[0xD][IS4[chat[i][c6_idx[2]] ^ k]];
            t3[k][i] = GM4[0x9][IS4[chat[i][c6_idx[3]] ^ k]];
        }
    }

    int found = 0;
    for (int k0 = 0; k0 < 16; k0++) {
        for (int k1 = 0; k1 < 16; k1++) {
            uint8_t s01[16];
            for (int i = 0; i < 16; i++) s01[i] = (uint8_t)(t0[k0][i] ^ t1[k1][i]);
            for (int k2 = 0; k2 < 16; k2++) {
                uint8_t s012[16];
                for (int i = 0; i < 16; i++) s012[i] = (uint8_t)(s01[i] ^ t2[k2][i]);
                for (int k3 = 0; k3 < 16; k3++) {
                    uint8_t z5_raw[16];
                    for (int i = 0; i < 16; i++) z5_raw[i] = (uint8_t)(s012[i] ^ t3[k3][i]);
                    for (int kh5 = 0; kh5 < 16; kh5++) {
                        uint8_t w4_0 = IS4[z5_raw[0] ^ kh5];
                        uint16_t d16 = (uint16_t)(
                            ((uint16_t)(IS4[z5_raw[1] ^ kh5] ^ w4_0)) |
                            ((uint16_t)(IS4[z5_raw[2] ^ kh5] ^ w4_0) << 4) |
                            ((uint16_t)(IS4[z5_raw[3] ^ kh5] ^ w4_0) << 8) |
                            ((uint16_t)(IS4[z5_raw[4] ^ kh5] ^ w4_0) << 12));
                        int32_t p = head[d16];
                        if (p == -1) continue;
                        uint8_t d5 = (uint8_t)(IS4[z5_raw[5] ^ kh5] ^ w4_0);
                        int need_full = 0;
                        for (int32_t q = p; q != -1; q = ent[q].next)
                            if (((ent[q].dsig60 >> 16) & 0xFULL) == d5) { need_full = 1; break; }
                        if (!need_full) continue;
                        uint64_t d = (uint64_t)d16 | ((uint64_t)d5 << 16);
                        for (int i = 6; i < 16; i++)
                            d |= ((uint64_t)(IS4[z5_raw[i] ^ kh5] ^ w4_0)) << (4 * (i - 1));
                        for (int32_t q = p; q != -1; q = ent[q].next) {
                            if (ent[q].dsig60 == d) {
                                int dup = 0;
                                for (int r = 0; r < found; r++) {
                                    if (out_kh6_diag[r][0] == k0 && out_kh6_diag[r][1] == k1 &&
                                        out_kh6_diag[r][2] == k2 && out_kh6_diag[r][3] == k3) { dup = 1; break; }
                                }
                                if (!dup && found < 4) {
                                    out_kh6_diag[found][0] = (uint8_t)k0;
                                    out_kh6_diag[found][1] = (uint8_t)k1;
                                    out_kh6_diag[found][2] = (uint8_t)k2;
                                    out_kh6_diag[found][3] = (uint8_t)k3;
                                    found++;
                                }
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
    *kr_ops += (1ULL << 20);
    *n_out = found;
    free(head); free(ent);
    return found > 0;
}

static int recover_full_64bit_key_6r(const uint8_t pt0[16], const uint8_t ct0[16],
                                     const uint8_t pt1[16], const uint8_t ct1[16],
                                     const uint8_t chat_ord[16][16],
                                     uint16_t guessed_k0_u16,
                                     const uint8_t kh6_d0[4], uint32_t payload20,
                                     uint8_t mk_out[16], uint64_t *kr_ops) {
    uint8_t x2_0 = (uint8_t)((payload20 >> 16) & 0xF);
    uint8_t x3_0[4] = {
        (uint8_t)((payload20 >> 12) & 0xF),
        (uint8_t)((payload20 >>  8) & 0xF),
        (uint8_t)((payload20 >>  4) & 0xF),
        (uint8_t)( payload20        & 0xF)
    };
    uint8_t y2_base = S4[x2_0];
    uint8_t z3_base[4] = { S4[x3_0[0]], S4[x3_0[1]], S4[x3_0[2]], S4[x3_0[3]] };
    uint8_t dw3[16][16];
    memset(dw3, 0, sizeof(dw3));
    for (int i = 1; i < 16; i++) {
        uint8_t dy2 = (uint8_t)(S4[x2_0 ^ i] ^ y2_base);
        uint8_t dz3[16]; memset(dz3, 0, 16);
        dz3[0]  = (uint8_t)(S4[x3_0[0] ^ GM4[2][dy2]] ^ z3_base[0]);
        dz3[13] = (uint8_t)(S4[x3_0[1] ^ dy2]         ^ z3_base[1]);
        dz3[10] = (uint8_t)(S4[x3_0[2] ^ dy2]         ^ z3_base[2]);
        dz3[7]  = (uint8_t)(S4[x3_0[3] ^ GM4[3][dy2]] ^ z3_base[3]);
        mix_columns4(dz3, dw3[i]);
    }

    uint8_t c1_cand[4][4], c2_cand[4][4], c3_cand[4][4];
    int n1 = 0, n2 = 0, n3 = 0;
    if (!recover_remaining_col(chat_ord, 1, dw3, c1_cand, &n1, kr_ops)) return 0;
    if (!recover_remaining_col(chat_ord, 2, dw3, c2_cand, &n2, kr_ops)) return 0;
    if (!recover_remaining_col(chat_ord, 3, dw3, c3_cand, &n3, kr_ops)) return 0;

    for (int a = 0; a < n1; a++) {
        for (int b = 0; b < n2; b++) {
            for (int c = 0; c < n3; c++) {
                uint8_t kh6[16], k6[16], cand_mk[16], cand_rks[7][16], tc0[16], tc1[16];
                kh6[0]  = kh6_d0[0];     kh6[13] = kh6_d0[1];     kh6[10] = kh6_d0[2];     kh6[7]  = kh6_d0[3];
                kh6[4]  = c1_cand[a][0]; kh6[1]  = c1_cand[a][1]; kh6[14] = c1_cand[a][2]; kh6[11] = c1_cand[a][3];
                kh6[8]  = c2_cand[b][0]; kh6[5]  = c2_cand[b][1]; kh6[2]  = c2_cand[b][2]; kh6[15] = c2_cand[b][3];
                kh6[12] = c3_cand[c][0]; kh6[9]  = c3_cand[c][1]; kh6[6]  = c3_cand[c][2]; kh6[3]  = c3_cand[c][3];
                mix_columns4(kh6, k6);
                sr_key_invert_from_k6(k6, cand_mk);
                uint16_t cand_k0_u16 = (uint16_t)(
                    ((uint16_t)cand_mk[0]) |
                    ((uint16_t)cand_mk[5]  << 4) |
                    ((uint16_t)cand_mk[10] << 8) |
                    ((uint16_t)cand_mk[15] << 12));
                if (cand_k0_u16 != guessed_k0_u16) continue;
                sr_key_expand(cand_mk, 6, cand_rks);
                sr6_encrypt_blackbox(pt0, cand_rks, tc0);
                if (memcmp(tc0, ct0, 16) == 0) {
                    sr6_encrypt_blackbox(pt1, cand_rks, tc1);
                    if (memcmp(tc1, ct1, 16) == 0) {
                        memcpy(mk_out, cand_mk, 16);
                        return 1;
                    }
                }
            }
        }
    }
    return 0;
}

/* ============================================================================
 * 5. Standalone CPU Reference Kernel for Pre-Launch 1:1 Bit-Exact Cross-Check!
 * ============================================================================ */
static void cpu_reference_subset_6r(const uint16_t *struct_chat4, const h_table_t *ht,
                                    int n_translates, uint32_t k0_start, uint32_t k0_cnt,
                                    uint16_t true_k0_u16,
                                    uint8_t tk6_0, uint8_t tk6_13, uint8_t tk6_10, uint8_t tk6_7,
                                    uint8_t tkh5_0, uint8_t tk4_0,
                                    gpu_batch_stats6_t *out) {
    memset(out, 0, sizeof(*out));
    const int mc = ht->mc;
    const uint64_t mask36 = (1ULL << 36) - 1ULL;
    const uint64_t mask40 = (1ULL << 40) - 1ULL;
    const uint64_t mask44 = (1ULL << 44) - 1ULL;
    const uint64_t mask48 = (1ULL << 48) - 1ULL;
    const uint64_t mask52 = (1ULL << 52) - 1ULL;
    const uint64_t full_mask = (mc == 4) ? mask48 : mask52;

    uint8_t sc_k4[16][4];
    for (int k4 = 0; k4 < 16; k4++)
        for (int i = 0; i < mc; i++) sc_k4[k4][i] = S4[ht->c_tgt[i] ^ k4];

    uint64_t sb = 0, s1 = 0, hp = 0, hs = 0, n_wk0 = 0, n_tk0 = 0;
    uint64_t fpw[5] = {0,0,0,0,0}, fpt[5] = {0,0,0,0,0};
    uint32_t mcnt = 0;

    #pragma omp parallel reduction(+:sb,s1,hp,hs,n_wk0,n_tk0,mcnt)
    {
        int16_t s1_head[65536];
        memset(s1_head, -1, sizeof(s1_head));
        int16_t s1_next[4096];
        uint16_t used_bkt[4096];
        uint64_t l_fpw[5] = {0,0,0,0,0}, l_fpt[5] = {0,0,0,0,0};

        #pragma omp for schedule(dynamic, 1)
        for (uint32_t ki = 0; ki < k0_cnt; ki++) {
            uint16_t k0 = (uint16_t)(k0_start + ki);
            int is_tk0 = (k0 == true_k0_u16);
            for (int d = 0; d < D_SMALL; d++) {
                uint8_t e0[16][16], b13[16][16], d10[16][16], n7[16][16];
                for (int x = 0; x < 16; x++) {
                    uint16_t packed = struct_chat4[h_base_x1[(d << 4) | x] ^ k0];
                    uint8_t c0 = packed & 0xF, c13 = (packed >> 4) & 0xF;
                    uint8_t c10 = (packed >> 8) & 0xF, c7 = (packed >> 12) & 0xF;
                    for (int k = 0; k < 16; k++) {
                        e0[k][x]  = GM4[0xE][IS4[c0  ^ k]];
                        b13[k][x] = GM4[0xB][IS4[c13 ^ k]];
                        d10[k][x] = GM4[0xD][IS4[c10 ^ k]];
                        n7[k][x]  = GM4[0x9][IS4[c7  ^ k]];
                    }
                }
                sb += 1024;
                for (int x0 = 0; x0 < n_translates; x0++) {
                    int n_used = 0;
                    uint8_t u01[256][16];
                    for (int c0 = 0; c0 < 16; c0++)
                        for (int c13 = 0; c13 < 16; c13++) {
                            int ab = (c0 << 4) | c13;
                            for (int i = 0; i < 16; i++)
                                u01[ab][i] = (uint8_t)(e0[c0][x0 ^ i] ^ b13[c13][x0 ^ i]);
                        }
                    for (int ab = 0; ab < 256; ab++) {
                        uint8_t a0 = u01[ab][0], a1 = u01[ab][1], a2 = u01[ab][2], a3 = (mc == 4) ? u01[ab][3] : 0;
                        for (int k4 = 0; k4 < 16; k4++) {
                            int id = (ab << 4) | k4;
                            uint16_t key = (uint16_t)(
                                ((uint16_t)(a0 ^ sc_k4[k4][0])) |
                                ((uint16_t)(a1 ^ sc_k4[k4][1]) << 4) |
                                ((uint16_t)(a2 ^ sc_k4[k4][2]) << 8));
                            if (mc == 4) key |= (uint16_t)((uint16_t)(a3 ^ sc_k4[k4][3]) << 12);
                            if (s1_head[key] == -1) used_bkt[n_used++] = key;
                            s1_next[id] = s1_head[key];
                            s1_head[key] = (int16_t)id;
                        }
                    }
                    s1 += 8192;
                    for (int c10 = 0; c10 < 16; c10++) {
                        for (int c7 = 0; c7 < 16; c7++) {
                            uint8_t v23[16];
                            for (int i = 0; i < 16; i++) v23[i] = (uint8_t)(d10[c10][x0 ^ i] ^ n7[c7][x0 ^ i]);
                            uint8_t v0 = v23[0], v1 = v23[1], v2 = v23[2], v3 = (mc == 4) ? v23[3] : 0;
                            for (int kh5 = 0; kh5 < 16; kh5++) {
                                uint16_t pkey = (uint16_t)(
                                    ((uint16_t)(v0 ^ kh5)) |
                                    ((uint16_t)(v1 ^ kh5) << 4) |
                                    ((uint16_t)(v2 ^ kh5) << 8));
                                if (mc == 4) pkey |= (uint16_t)((uint16_t)(v3 ^ kh5) << 12);
                                for (int16_t id = s1_head[pkey]; id != -1; id = s1_next[id]) {
                                    int ab = id >> 4;
                                    uint8_t c0 = (uint8_t)(ab >> 4), c13 = (uint8_t)(ab & 0xF), k4 = (uint8_t)(id & 0xF);
                                    uint64_t sig = 0;
                                    for (int i = mc; i < 16; i++) {
                                        uint8_t z5 = (uint8_t)(u01[ab][i] ^ v23[i] ^ kh5);
                                        sig |= ((uint64_t)(IS4[z5] ^ k4)) << (4 * (i - mc));
                                    }
                                    sb += (uint64_t)(16 - mc);
                                    hp++;
                                    int is_true_all = (is_tk0 && c0 == tk6_0 && c13 == tk6_13 && c10 == tk6_10 &&
                                                       c7 == tk6_7 && kh5 == tkh5_0 && k4 == tk4_0);
                                    if (!is_true_all) {
                                        if (is_tk0) n_tk0++; else n_wk0++;
                                    }
                                    uint32_t hbkt = (uint32_t)(mix64(sig & mask36) & ht->bucket_mask);
                                    uint32_t beg = ht->offset[hbkt], end = ht->offset[hbkt + 1];
                                    hs += (uint64_t)(end - beg);
                                    for (uint32_t p = beg; p < end; p++) {
                                        uint64_t diff = ht->sigs[p] ^ sig;
                                        if (!is_true_all && (diff & mask36) == 0) {
                                            uint64_t *arr = is_tk0 ? l_fpt : l_fpw;
                                            arr[0]++;
                                            if ((diff & mask40) == 0) {
                                                arr[1]++;
                                                if ((diff & mask44) == 0) {
                                                    arr[2]++;
                                                    if ((diff & mask48) == 0) {
                                                        arr[3]++;
                                                        if (mc == 3 && (diff & mask52) == 0) arr[4]++;
                                                    }
                                                }
                                            }
                                        }
                                        if ((diff & full_mask) == 0) mcnt++;
                                    }
                                }
                            }
                        }
                    }
                    for (int u = 0; u < n_used; u++) s1_head[used_bkt[u]] = -1;
                }
            }
        }
        #pragma omp critical
        {
            for (int i = 0; i < 5; i++) { fpw[i] += l_fpw[i]; fpt[i] += l_fpt[i]; }
        }
    }
    out->match_count   = mcnt;
    out->online_sboxes = sb;
    out->s1_ops        = s1;
    out->h_probes      = hp;
    out->h_chain_steps = hs;
    out->n_post_wk0    = n_wk0;
    out->n_post_tk0    = n_tk0;
    for (int i = 0; i < 5; i++) { out->fp_post_wk0[i] = fpw[i]; out->fp_post_tk0[i] = fpt[i]; }
}

/* ============================================================================
 * 6. GPU Context, Per-Key Driver & Statistical Reporter
 * ============================================================================ */
typedef struct {
    int dev_id;
    gpu_h_table_t gh_pack, gh_bao1;
    uint16_t *d_base_x1;
    uint16_t *d_struct_chat4;
    gpu_batch_stats6_t *d_bstats;
    gpu_match6_t *d_matches;
} gpu_ctx6_t;

static void init_gpu_ctx6(gpu_ctx6_t *ctx, int dev_id, const h_table_t *hp, const h_table_t *hb1) {
    ctx->dev_id = dev_id;
    CUDA_CHECK(cudaSetDevice(dev_id));
    upload_constants_to_current_gpu();
    upload_h_table_to_gpu(hp,  &ctx->gh_pack);
    upload_h_table_to_gpu(hb1, &ctx->gh_bao1);
    CUDA_CHECK(cudaMalloc(&ctx->d_base_x1,      STRUCT_SIZE * sizeof(uint16_t)));
    CUDA_CHECK(cudaMalloc(&ctx->d_struct_chat4, STRUCT_SIZE * sizeof(uint16_t)));
    CUDA_CHECK(cudaMalloc(&ctx->d_bstats,       sizeof(gpu_batch_stats6_t)));
    CUDA_CHECK(cudaMalloc(&ctx->d_matches,      MAX_MATCHES_PER_BATCH * sizeof(gpu_match6_t)));
    CUDA_CHECK(cudaMemcpy(ctx->d_base_x1, h_base_x1, STRUCT_SIZE * sizeof(uint16_t), cudaMemcpyHostToDevice));
}

static void free_gpu_ctx6(gpu_ctx6_t *ctx) {
    CUDA_CHECK(cudaSetDevice(ctx->dev_id));
    free_gpu_h_table(&ctx->gh_pack);
    free_gpu_h_table(&ctx->gh_bao1);
    cudaFree(ctx->d_base_x1); cudaFree(ctx->d_struct_chat4);
    cudaFree(ctx->d_bstats);  cudaFree(ctx->d_matches);
}

typedef struct {
    int raw_hit, raw_hit_count, record_read, full_key_ok, wrong_key_accepted, col_bkt_hit;
    uint64_t full_matches_total, false_matches_wk0, false_matches_tk0;
    uint64_t online_sboxes, s1_ops, h_probes, h_chain_steps, kr_ops;
    double gpu_sec, kr_sec;
    uint64_t n_post_wk0, fp_post_wk0[5];
    uint64_t n_post_tk0, fp_post_tk0[5];
    uint64_t n_pre, fp_pre[5];
} trial6_result_t;

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : (da > db) ? 1 : 0;
}

static void report_fp6(const char *label, int N, const trial6_result_t *res, const h_table_t *ht, uint64_t bseed) {
    int nw = (ht->mc == 3) ? 5 : 4;
    const int bits[5] = {36, 40, 44, 48, 52};
    double h_ent = (double)ht->n_entries;
    printf("----------------------------------------------------------------------------------------------------\n");
    printf("[6R FP AUDIT] %s (mc=%d, |H|=%llu, N=%d keys, B=%d key-cluster bootstrap)\n",
           label, ht->mc, (unsigned long long)ht->n_entries, N, BOOTSTRAP_B);
    printf("----------------------------------------------------------------------------------------------------\n");
    double *b_po = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    double *b_pr = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    double *b_ra = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    assert(b_po && b_pr && b_ra);

    for (int bi = 0; bi < nw; bi++) {
        uint64_t s_fw = 0, s_nw = 0, s_ft = 0, s_nt = 0, s_fp = 0, s_np = 0;
        for (int k = 0; k < N; k++) {
            s_fw += res[k].fp_post_wk0[bi]; s_nw += res[k].n_post_wk0;
            s_ft += res[k].fp_post_tk0[bi]; s_nt += res[k].n_post_tk0;
            s_fp += res[k].fp_pre[bi];      s_np += res[k].n_pre;
        }
        double mod_r = ldexp(1.0, -bits[bi]);
        double pairs_all = (double)(s_nw + s_nt) * h_ent;
        double pairs_wk0 = (double)s_nw * h_ent;
        double pairs_tk0 = (double)s_nt * h_ent;
        double pairs_pre = (double)s_np * h_ent;
        double r_all = (double)(s_fw + s_ft) / pairs_all;
        double r_wk0 = (double)s_fw / pairs_wk0;
        double r_tk0 = (pairs_tk0 > 0.0) ? ((double)s_ft / pairs_tk0) : 0.0;
        double r_pre = (double)s_fp / pairs_pre;

        int nv = 0;
        rng_t brng; rng_seed(&brng, bseed + (uint64_t)bi * 997ULL);
        for (int b = 0; b < BOOTSTRAP_B; b++) {
            double bf_po = 0.0, bn_po = 0.0, bf_pr = 0.0, bn_pr = 0.0;
            for (int i = 0; i < N; i++) {
                int idx = (int)(rng_next(&brng) % (uint64_t)N);
                bf_po += (double)(res[idx].fp_post_wk0[bi] + res[idx].fp_post_tk0[bi]);
                bn_po += (double)(res[idx].n_post_wk0 + res[idx].n_post_tk0) * h_ent;
                bf_pr += (double)res[idx].fp_pre[bi];
                bn_pr += (double)res[idx].n_pre * h_ent;
            }
            double rp = bf_po / bn_po, rq = bf_pr / bn_pr;
            b_po[b] = rp / mod_r;
            b_pr[b] = rq / mod_r;
            if (bf_pr > 0.0) b_ra[nv++] = rp / rq;
        }
        qsort(b_po, BOOTSTRAP_B, sizeof(double), cmp_double);
        qsort(b_pr, BOOTSTRAP_B, sizeof(double), cmp_double);
        if (nv > 0) qsort(b_ra, (size_t)nv, sizeof(double), cmp_double);

        printf("  b=%2db (M=%2d) | POST(all): %12llu / %.4e (exp %11.2f, rel=%.4f, boot95 [%.4f, %.4f])\n",
               bits[bi], bits[bi] / 4 + ht->mc, (unsigned long long)(s_fw + s_ft), pairs_all,
               pairs_all * mod_r, r_all / mod_r, b_po[(int)(0.025 * BOOTSTRAP_B)], b_po[(int)(0.975 * BOOTSTRAP_B)]);
        printf("               |   wrong-K0: %12llu (rel=%.4f) | true-K0: %8llu / %.3e (exp %.2f, rel=%.4f)\n",
               (unsigned long long)s_fw, r_wk0 / mod_r, (unsigned long long)s_ft, pairs_tk0, pairs_tk0 * mod_r, r_tk0 / mod_r);
        printf("               | PRE (all) : %12llu / %.4e (exp %11.2f, rel=%.4f, boot95 [%.4f, %.4f])\n",
               (unsigned long long)s_fp, pairs_pre, pairs_pre * mod_r, r_pre / mod_r,
               b_pr[(int)(0.025 * BOOTSTRAP_B)], b_pr[(int)(0.975 * BOOTSTRAP_B)]);
        if (s_fp > 0 && nv >= 40) {
            printf("               | POST/PRE  = %.4f (key-boot 95%% CI [%.4f, %.4f], valid=%d/%d)\n",
                   r_all / r_pre, b_ra[(int)(0.025 * nv)], b_ra[(int)(0.975 * nv)], nv, BOOTSTRAP_B);
        }
    }
    printf("\n");
    free(b_po); free(b_pr); free(b_ra);
}

static void run_one_method_6r(int method_id, int n_gpus, gpu_ctx6_t *gctx,
                              const h_table_t *ht,
                              uint8_t (*struct_pt)[16], uint8_t (*struct_ct)[16],
                              uint8_t (*struct_chat)[16], const uint16_t *struct_chat4,
                              const uint8_t *audit_w4, const uint32_t *audit_p20,
                              const uint8_t true_mk[16], uint16_t true_k0_u16,
                              const uint8_t true_kh6[16], uint8_t true_kh5_0, uint8_t true_k4_0,
                              uint64_t pre_seed, trial6_result_t *out) {
    memset(out, 0, sizeof(*out));
    const int n_trans = (method_id == 0) ? 16 : 1;

    /* [A] External post-hoc raw-hit audit on the TRUE K_0 partitioning */
    for (int d = 0; d < D_SMALL; d++) {
        uint8_t w4[16];
        for (int x = 0; x < 16; x++) w4[x] = audit_w4[h_base_x1[(d << 4) | x] ^ true_k0_u16];
        for (int x0 = 0; x0 < n_trans; x0++) {
            int ok = 1;
            for (int i = 0; i < ht->mc; i++) if (w4[x0 ^ i] != ht->c_tgt[i]) { ok = 0; break; }
            if (ok) { out->raw_hit = 1; out->raw_hit_count++; }
        }
    }

    /* [B] Exhaustive 2^16 K_0 sweep split evenly across n_gpus */
    double t_gpu = omp_get_wtime();
    gpu_match6_t *all_matches = NULL;
    size_t all_m_cnt = 0, all_m_cap = 8192;
    all_matches = (gpu_match6_t *)malloc(all_m_cap * sizeof(gpu_match6_t));
    assert(all_matches != NULL);

    gpu_batch_stats6_t tot_st; memset(&tot_st, 0, sizeof(tot_st));

    #pragma omp parallel num_threads(n_gpus)
    {
        int g = omp_get_thread_num();
        gpu_ctx6_t *ctx = &gctx[g];
        CUDA_CHECK(cudaSetDevice(ctx->dev_id));
        CUDA_CHECK(cudaMemcpy(ctx->d_struct_chat4, struct_chat4, STRUCT_SIZE * sizeof(uint16_t), cudaMemcpyHostToDevice));

        uint32_t k0_lo = (uint32_t)((STRUCT_SIZE * g) / n_gpus);
        uint32_t k0_hi = (uint32_t)((STRUCT_SIZE * (g + 1)) / n_gpus);
        gpu_batch_stats6_t h_bs;
        gpu_match6_t *h_mbuf = (gpu_match6_t *)malloc(MAX_MATCHES_PER_BATCH * sizeof(gpu_match6_t));
        assert(h_mbuf != NULL);

        for (uint32_t k0s = k0_lo; k0s < k0_hi; k0s += K0_BATCH) {
            uint32_t kb = k0_hi - k0s;
            if (kb > K0_BATCH) kb = K0_BATCH;
            CUDA_CHECK(cudaMemset(ctx->d_bstats, 0, sizeof(gpu_batch_stats6_t)));
            if (method_id == 0) {
                kernel_online_6r<4, 16, PRE_PER_DSET_6R><<<dim3(D_SMALL, kb), 256>>>(
                    ctx->d_base_x1, ctx->d_struct_chat4, ctx->gh_pack, k0s,
                    true_k0_u16, true_kh6[0], true_kh6[13], true_kh6[10], true_kh6[7],
                    true_kh5_0, true_k4_0, pre_seed, ctx->d_bstats, ctx->d_matches);
            } else {
                kernel_online_6r<3, 1, PRE_PER_DSET_6R><<<dim3(D_SMALL, kb), 256>>>(
                    ctx->d_base_x1, ctx->d_struct_chat4, ctx->gh_bao1, k0s,
                    true_k0_u16, true_kh6[0], true_kh6[13], true_kh6[10], true_kh6[7],
                    true_kh5_0, true_k4_0, pre_seed, ctx->d_bstats, ctx->d_matches);
            }
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaDeviceSynchronize());
            CUDA_CHECK(cudaMemcpy(&h_bs, ctx->d_bstats, sizeof(gpu_batch_stats6_t), cudaMemcpyDeviceToHost));
            assert(h_bs.match_overflow == 0);
            if (h_bs.match_count > 0) {
                CUDA_CHECK(cudaMemcpy(h_mbuf, ctx->d_matches, (size_t)h_bs.match_count * sizeof(gpu_match6_t), cudaMemcpyDeviceToHost));
            }
            #pragma omp critical
            {
                tot_st.online_sboxes += h_bs.online_sboxes;
                tot_st.s1_ops        += h_bs.s1_ops;
                tot_st.h_probes      += h_bs.h_probes;
                tot_st.h_chain_steps += h_bs.h_chain_steps;
                tot_st.n_post_wk0    += h_bs.n_post_wk0;
                tot_st.n_post_tk0    += h_bs.n_post_tk0;
                tot_st.n_pre         += h_bs.n_pre;
                for (int i = 0; i < 5; i++) {
                    tot_st.fp_post_wk0[i] += h_bs.fp_post_wk0[i];
                    tot_st.fp_post_tk0[i] += h_bs.fp_post_tk0[i];
                    tot_st.fp_pre[i]      += h_bs.fp_pre[i];
                }
                if (all_m_cnt + h_bs.match_count > all_m_cap) {
                    while (all_m_cnt + h_bs.match_count > all_m_cap) all_m_cap *= 2;
                    all_matches = (gpu_match6_t *)realloc(all_matches, all_m_cap * sizeof(gpu_match6_t));
                    assert(all_matches != NULL);
                }
                if (h_bs.match_count > 0) {
                    memcpy(&all_matches[all_m_cnt], h_mbuf, (size_t)h_bs.match_count * sizeof(gpu_match6_t));
                    all_m_cnt += h_bs.match_count;
                }
            }
        }
        free(h_mbuf);
    }
    out->gpu_sec = omp_get_wtime() - t_gpu;

    /* [C] Full 64-bit master-key recovery on EVERY SINGLE full-width match (48 CPU threads!) */
    double t_kr = omp_get_wtime();
    int rec_read = 0, key_ok = 0, wrong_acc = 0, col_hit = 0;
    uint64_t kr_ops = 0, fm_wk0 = 0, fm_tk0 = 0;

    #pragma omp parallel for schedule(dynamic, 16) reduction(+:kr_ops,wrong_acc,fm_wk0,fm_tk0)
    for (size_t mi = 0; mi < all_m_cnt; mi++) {
        const gpu_match6_t *m = &all_matches[mi];
        if (!(m->flags & 1)) {
            if (m->flags & 4) fm_tk0++; else fm_wk0++;
        }
        uint16_t p0_idx = h_base_x1[((int)m->d << 4) | m->x0] ^ m->k0_u16;
        uint16_t p1_idx = h_base_x1[((int)m->d << 4) | (m->x0 ^ 1)] ^ m->k0_u16;
        if ((m->flags & 1) && m->payload20 == audit_p20[p0_idx]) {
            #pragma omp atomic write
            rec_read = 1;
            if (m->flags & 2) {
                #pragma omp atomic write
                col_hit = 1;
            }
        }
        uint8_t chat_ord[16][16];
        for (int i = 0; i < 16; i++) {
            uint16_t pidx = h_base_x1[((int)m->d << 4) | (m->x0 ^ i)] ^ m->k0_u16;
            memcpy(chat_ord[i], struct_chat[pidx], 16);
        }
        uint8_t kh6_d0[4] = { m->kh6_0, m->kh6_13, m->kh6_10, m->kh6_7 };
        uint8_t cand_mk[16];
        uint64_t l_kr = 0;
        int ok = recover_full_64bit_key_6r(
            struct_pt[p0_idx], struct_ct[p0_idx],
            struct_pt[p1_idx], struct_ct[p1_idx],
            chat_ord, m->k0_u16, kh6_d0, m->payload20, cand_mk, &l_kr);
        kr_ops += l_kr;
        if (ok) {
            if (memcmp(cand_mk, true_mk, 16) == 0) {
                #pragma omp atomic write
                key_ok = 1;
            } else {
                wrong_acc++;
            }
        }
    }
    out->kr_sec             = omp_get_wtime() - t_kr;
    out->record_read        = rec_read;
    out->full_key_ok        = key_ok;
    out->wrong_key_accepted = wrong_acc;
    out->col_bkt_hit        = col_hit;
    out->full_matches_total = all_m_cnt;
    out->false_matches_wk0  = fm_wk0;
    out->false_matches_tk0  = fm_tk0;
    out->online_sboxes      = tot_st.online_sboxes;
    out->s1_ops             = tot_st.s1_ops;
    out->h_probes           = tot_st.h_probes;
    out->h_chain_steps      = tot_st.h_chain_steps;
    out->kr_ops             = kr_ops;
    out->n_post_wk0         = tot_st.n_post_wk0;
    out->n_post_tk0         = tot_st.n_post_tk0;
    out->n_pre              = tot_st.n_pre;
    for (int i = 0; i < 5; i++) {
        out->fp_post_wk0[i] = tot_st.fp_post_wk0[i];
        out->fp_post_tk0[i] = tot_st.fp_post_tk0[i];
        out->fp_pre[i]      = tot_st.fp_pre[i];
    }
    free(all_matches);
}

static void build_diagonal_structure(uint64_t mk64, uint64_t const48,
                                     uint8_t mk[16], uint8_t rks[7][16],
                                     uint8_t kh6[16], uint8_t kh5[16], uint16_t *true_k0_u16,
                                     uint8_t (*struct_pt)[16], uint8_t (*struct_ct)[16],
                                     uint8_t (*struct_chat)[16], uint16_t *struct_chat4,
                                     uint8_t *audit_w4, uint32_t *audit_p20) {
    for (int i = 0; i < 16; i++) mk[i] = (uint8_t)((mk64 >> (4 * i)) & 0xF);
    sr_key_expand(mk, 6, rks);
    inv_mix_columns4(rks[6], kh6);
    inv_mix_columns4(rks[5], kh5);
    *true_k0_u16 = (uint16_t)(
        ((uint16_t)mk[0]) | ((uint16_t)mk[5] << 4) | ((uint16_t)mk[10] << 8) | ((uint16_t)mk[15] << 12));

    uint8_t c_pt[16]; memset(c_pt, 0, 16);
    int shift = 0;
    for (int b = 0; b < 16; b++) {
        if (b == 0 || b == 5 || b == 10 || b == 15) continue;
        c_pt[b] = (uint8_t)((const48 >> shift) & 0xF);
        shift += 4;
    }

    #pragma omp parallel for schedule(static)
    for (int p = 0; p < STRUCT_SIZE; p++) {
        uint8_t pt[16]; memcpy(pt, c_pt, 16);
        pt[0]  = (uint8_t)( p        & 0xF);
        pt[5]  = (uint8_t)((p >>  4) & 0xF);
        pt[10] = (uint8_t)((p >>  8) & 0xF);
        pt[15] = (uint8_t)((p >> 12) & 0xF);
        memcpy(struct_pt[p], pt, 16);
        oracle6_encrypt_and_audit(pt, rks, struct_ct[p], &audit_w4[p], &audit_p20[p], NULL);
        inv_mix_columns4(struct_ct[p], struct_chat[p]);
        struct_chat4[p] = (uint16_t)(
            ((uint16_t)struct_chat[p][0]) |
            ((uint16_t)struct_chat[p][13] << 4) |
            ((uint16_t)struct_chat[p][10] << 8) |
            ((uint16_t)struct_chat[p][7]  << 12));
    }
}

int main(int argc, char **argv) {
    init_small_aes_tables();
    if (argc >= 2 && strcmp(argv[1], "--dump-vectors") == 0) {
        printf("SBOX ");
        for (int x = 0; x < 16; x++) printf("%X", S4[x]);
        printf("\n");
        rng_t vrng; rng_seed(&vrng, 0xC36600000100ULL);
        for (int v = 0; v < 100; v++) {
            uint64_t pt64 = rng_next(&vrng);
            uint64_t mk64 = rng_next(&vrng);
            uint8_t pt[16], mk[16], ct[16], rks[7][16];
            for (int i = 0; i < 16; i++) {
                pt[i] = (uint8_t)((pt64 >> (4 * i)) & 0xF);
                mk[i] = (uint8_t)((mk64 >> (4 * i)) & 0xF);
            }
            sr_key_expand(mk, 6, rks);
            sr6_encrypt_blackbox(pt, rks, ct);
            uint64_t ct64 = 0, k6_64 = 0;
            for (int i = 0; i < 16; i++) {
                ct64  |= ((uint64_t)ct[i])     << (4 * i);
                k6_64 |= ((uint64_t)rks[6][i]) << (4 * i);
            }
            printf("VEC 6 %016llx %016llx %016llx %016llx\n",
                   (unsigned long long)pt64, (unsigned long long)mk64,
                   (unsigned long long)ct64, (unsigned long long)k6_64);
        }
        return 0;
    }

    int fixed_key_mode = 0;
    int N_TRIALS = 16;
    const char *csv_path = "exp20_cmr_6r_16keys_perkey.csv";
    uint64_t run_seed = MASTER_SEED_6R;
    if (argc >= 3 && strcmp(argv[1], "--fixed-key") == 0) {
        fixed_key_mode = 1;
        N_TRIALS = atoi(argv[2]);
        if (argc >= 4) csv_path = argv[3];
        if (argc >= 5) run_seed = strtoull(argv[4], NULL, 0);
    } else {
        if (argc >= 2) N_TRIALS = atoi(argv[1]);
        if (argc >= 3) csv_path = argv[2];
        if (argc >= 4) run_seed = strtoull(argv[3], NULL, 0);
    }
    assert(N_TRIALS >= 0 && N_TRIALS <= 200);

    int n_gpus = 0;
    CUDA_CHECK(cudaGetDeviceCount(&n_gpus));
    assert(n_gpus >= 1);
    if (n_gpus > 2) n_gpus = 2;

    printf("====================================================================================================\n");
    if (fixed_key_mode) {
        printf("EXPERIMENT 21b-CMR (6-ROUND FIXED-KEY REPEATED STRUCTURES): EXACT CMR SMALL-AES SR(6, 4, 4, 4)\n");
        printf("  MODE = FIXED-KEY (1 key x %d disjoint 2^16 diag structs) | PRE_PER_DSET = %d | RUN_SEED = 0x%016llx | GPUS = %d\n",
               N_TRIALS, PRE_PER_DSET_6R, (unsigned long long)run_seed, n_gpus);
    } else {
        printf("EXPERIMENT 20-CMR (6-ROUND 1+3+2 FULL BLACK-BOX & WRONG-K0 FP AUDIT): EXACT CMR SR(6, 4, 4, 4)\n");
        printf("  N_KEYS = %d | PRE_PER_DSET = %d | RUN_SEED = 0x%016llx | D = 2^16 CP (1 diag struct) | GPUS = %d\n",
               N_TRIALS, PRE_PER_DSET_6R, (unsigned long long)run_seed, n_gpus);
    }
    printf("  Cipher spec: GF(2^4)/(X^4+X+1), CMR S-box 6B542E7A9DFC3108 (0 fixed pts), cyclic RotWord, last_mc=True\n");
    for (int g = 0; g < n_gpus; g++) {
        cudaDeviceProp prop;
        CUDA_CHECK(cudaGetDeviceProperties(&prop, g));
        printf("  GPU %d: %s (SM %d.%d, %d SMs, %.1f GiB VRAM)\n",
               g, prop.name, prop.major, prop.minor, prop.multiProcessorCount, prop.totalGlobalMem / 1073741824.0);
    }
    printf("  Per-trial CSV log: %s\n", csv_path);
    printf("====================================================================================================\n");
    fflush(stdout);

    /* [Self-Check 1] 6-round K_6 -> K_0 key-schedule inversion */
    {
        rng_t srng; rng_seed(&srng, run_seed ^ 0x6001ULL);
        for (int t = 0; t < 2000; t++) {
            uint8_t mk[16], rks[7][16], rec[16];
            for (int i = 0; i < 16; i++) mk[i] = (uint8_t)(rng_next(&srng) & 0xF);
            sr_key_expand(mk, 6, rks);
            sr_key_invert_from_k6(rks[6], rec);
            assert(memcmp(mk, rec, 16) == 0);
        }
        printf("[Self-Check 1] Exact SR(6,4,4,4) K_6 -> K_0 inverse key schedule: 2000 / 2000 PASS!\n");
    }

    /* Build key-independent Offline H tables ONCE */
    const uint8_t c_asym4[4] = {0, 1, 2, 3};
    const uint8_t c_zero4[4] = {0, 0, 0, 0};
    h_table_t ht_pack4, ht_bao3;
    build_offline_H(&ht_pack4, 4, c_asym4);
    printf("[Offline] Packed (mc=4, c=0,1,2,3): %llu entries (%.2f MiB packed / %.2f MiB RAM) in %.2f s\n",
           (unsigned long long)ht_pack4.n_entries, ht_pack4.packed_bytes / 1048576.0, ht_pack4.actual_ram_bytes / 1048576.0, ht_pack4.build_sec);
    build_offline_H(&ht_bao3, 3, c_zero4);
    printf("[Offline] Bao-A1 (mc=3, c=0,0,0)  : %llu entries (%.2f MiB packed / %.2f MiB RAM) in %.2f s\n",
           (unsigned long long)ht_bao3.n_entries, ht_bao3.packed_bytes / 1048576.0, ht_bao3.actual_ram_bytes / 1048576.0, ht_bao3.build_sec);

    gpu_ctx6_t gctx[2];
    for (int g = 0; g < n_gpus; g++) init_gpu_ctx6(&gctx[g], g, &ht_pack4, &ht_bao3);

    uint8_t  (*struct_pt)[16]   = (uint8_t  (*)[16])malloc(STRUCT_SIZE * 16);
    uint8_t  (*struct_ct)[16]   = (uint8_t  (*)[16])malloc(STRUCT_SIZE * 16);
    uint8_t  (*struct_chat)[16] = (uint8_t  (*)[16])malloc(STRUCT_SIZE * 16);
    uint16_t *struct_chat4      = (uint16_t *)malloc(STRUCT_SIZE * sizeof(uint16_t));
    uint8_t  *audit_w4          = (uint8_t  *)malloc(STRUCT_SIZE);
    uint32_t *audit_p20         = (uint32_t *)malloc(STRUCT_SIZE * sizeof(uint32_t));
    assert(struct_pt && struct_ct && struct_chat && struct_chat4 && audit_w4 && audit_p20);

    /* [Self-Check 2, 3, 4] R1 diagonal bijection + 1:1 CPU-vs-GPU cross-check + live 6R key recovery! */
    {
        rng_t trng; rng_seed(&trng, 0x7E576000ULL);
        uint8_t mk[16], rks[7][16], kh6[16], kh5[16]; uint16_t tk0 = 0;
        /* Find a test key (disjoint seed!) with raw_hit >= 1 for BOTH Packed and Bao-A1 */
        for (int attempt = 0; attempt < 100; attempt++) {
            uint64_t t_mk64 = rng_next(&trng), t_c48 = rng_next(&trng);
            build_diagonal_structure(t_mk64, t_c48, mk, rks, kh6, kh5, &tk0,
                                     struct_pt, struct_ct, struct_chat, struct_chat4, audit_w4, audit_p20);
            int hp_ok = 0, hb_ok = 0;
            for (int d = 0; d < D_SMALL; d++) {
                uint8_t w4[16];
                for (int x = 0; x < 16; x++) w4[x] = audit_w4[h_base_x1[(d << 4) | x] ^ tk0];
                for (int x0 = 0; x0 < 16; x0++)
                    if (w4[x0^0]==0 && w4[x0^1]==1 && w4[x0^2]==2 && w4[x0^3]==3) hp_ok = 1;
                if (w4[0]==0 && w4[1]==0 && w4[2]==0) hb_ok = 1;
            }
            if (hp_ok && hb_ok) break;
        }
        /* Verify ALL 65,536 texts map to exact W^1[0..3] = (w0, d_1, d_2, d_3) */
        for (int d = 0; d < D_SMALL; d++) {
            uint8_t w1 = d & 0xF, w2 = (d >> 4) & 0xF, w3 = (d >> 8) & 0xF;
            for (int w0 = 0; w0 < 16; w0++) {
                uint16_t pidx = h_base_x1[(d << 4) | w0] ^ tk0;
                uint8_t ct_tmp[16], w4_tmp = 0, w1_col[4]; uint32_t p20_tmp = 0;
                oracle6_encrypt_and_audit(struct_pt[pidx], rks, ct_tmp, &w4_tmp, &p20_tmp, w1_col);
                assert(w1_col[0] == w0 && w1_col[1] == w1 && w1_col[2] == w2 && w1_col[3] == w3);
            }
        }
        printf("[Self-Check 2] R1 diagonal partitioning bijection W^1[0..3]=(w0,d1,d2,d3): 65536 / 65536 PASS!\n");

        /* Cross-check 32 K_0 guesses (including tk0 + 31 wrong K_0s) bit-for-bit CPU vs GPU + live 6R KR! */
        uint32_t k0_sub_start = (uint32_t)(tk0 & ~31U);
        const uint32_t k0_sub_cnt = 32;
        CUDA_CHECK(cudaSetDevice(0));
        CUDA_CHECK(cudaMemcpy(gctx[0].d_struct_chat4, struct_chat4, STRUCT_SIZE * sizeof(uint16_t), cudaMemcpyHostToDevice));
        gpu_match6_t *h_mtest = (gpu_match6_t *)malloc(MAX_MATCHES_PER_BATCH * sizeof(gpu_match6_t));
        assert(h_mtest != NULL);
        for (int m = 0; m < 2; m++) {
            gpu_batch_stats6_t cpu_st, gpu_st;
            cpu_reference_subset_6r(struct_chat4, (m == 0) ? &ht_pack4 : &ht_bao3, (m == 0) ? 16 : 1,
                                    k0_sub_start, k0_sub_cnt, tk0,
                                    kh6[0], kh6[13], kh6[10], kh6[7], kh5[0], rks[4][0], &cpu_st);
            CUDA_CHECK(cudaMemset(gctx[0].d_bstats, 0, sizeof(gpu_batch_stats6_t)));
            if (m == 0) {
                kernel_online_6r<4, 16, PRE_PER_DSET_6R><<<dim3(D_SMALL, k0_sub_cnt), 256>>>(
                    gctx[0].d_base_x1, gctx[0].d_struct_chat4, gctx[0].gh_pack, k0_sub_start,
                    tk0, kh6[0], kh6[13], kh6[10], kh6[7], kh5[0], rks[4][0], 12345ULL,
                    gctx[0].d_bstats, gctx[0].d_matches);
            } else {
                kernel_online_6r<3, 1, PRE_PER_DSET_6R><<<dim3(D_SMALL, k0_sub_cnt), 256>>>(
                    gctx[0].d_base_x1, gctx[0].d_struct_chat4, gctx[0].gh_bao1, k0_sub_start,
                    tk0, kh6[0], kh6[13], kh6[10], kh6[7], kh5[0], rks[4][0], 54321ULL,
                    gctx[0].d_bstats, gctx[0].d_matches);
            }
            CUDA_CHECK(cudaDeviceSynchronize());
            CUDA_CHECK(cudaMemcpy(&gpu_st, gctx[0].d_bstats, sizeof(gpu_batch_stats6_t), cudaMemcpyDeviceToHost));
            assert(gpu_st.match_overflow == 0);
            assert(cpu_st.match_count   == gpu_st.match_count);
            assert(cpu_st.online_sboxes == gpu_st.online_sboxes);
            assert(cpu_st.s1_ops        == gpu_st.s1_ops);
            assert(cpu_st.h_probes      == gpu_st.h_probes);
            assert(cpu_st.h_chain_steps == gpu_st.h_chain_steps);
            assert(cpu_st.n_post_wk0    == gpu_st.n_post_wk0);
            assert(cpu_st.n_post_tk0    == gpu_st.n_post_tk0);
            for (int bi = 0; bi < 5; bi++) {
                assert(cpu_st.fp_post_wk0[bi] == gpu_st.fp_post_wk0[bi]);
                assert(cpu_st.fp_post_tk0[bi] == gpu_st.fp_post_tk0[bi]);
            }
            /* Verify live 6-round full 64-bit key recovery from GPU matches! */
            assert(gpu_st.match_count > 0);
            CUDA_CHECK(cudaMemcpy(h_mtest, gctx[0].d_matches, (size_t)gpu_st.match_count * sizeof(gpu_match6_t), cudaMemcpyDeviceToHost));
            int t_rec = 0, t_ok = 0, t_wrong = 0;
            uint64_t t_kr = 0;
            for (uint32_t mi = 0; mi < gpu_st.match_count; mi++) {
                const gpu_match6_t *mt = &h_mtest[mi];
                uint16_t p0_idx = h_base_x1[((int)mt->d << 4) | mt->x0] ^ mt->k0_u16;
                uint16_t p1_idx = h_base_x1[((int)mt->d << 4) | (mt->x0 ^ 1)] ^ mt->k0_u16;
                if ((mt->flags & 1) && mt->payload20 == audit_p20[p0_idx]) t_rec = 1;
                uint8_t chat_ord[16][16], cand_mk[16];
                for (int i = 0; i < 16; i++)
                    memcpy(chat_ord[i], struct_chat[h_base_x1[((int)mt->d << 4) | (mt->x0 ^ i)] ^ mt->k0_u16], 16);
                uint8_t kh6_d0[4] = { mt->kh6_0, mt->kh6_13, mt->kh6_10, mt->kh6_7 };
                if (recover_full_64bit_key_6r(struct_pt[p0_idx], struct_ct[p0_idx],
                                              struct_pt[p1_idx], struct_ct[p1_idx],
                                              chat_ord, mt->k0_u16, kh6_d0, mt->payload20, cand_mk, &t_kr)) {
                    if (memcmp(cand_mk, mk, 16) == 0) t_ok = 1; else t_wrong++;
                }
            }
            assert(t_rec == 1 && t_ok == 1 && t_wrong == 0);
            printf("[Self-Check 3+4] 1:1 CPU-vs-GPU + Live 6R Full-Key Recovery (%s, 32 K0s incl. true K0): "
                   "matches=%u, rec=1, key_ok=1, wrong=0, fp36_wk0=%llu -> 0 DIFFS PASS!\n",
                   (m == 0) ? "Packed" : "Bao-A1", gpu_st.match_count,
                   (unsigned long long)gpu_st.fp_post_wk0[0]);
        }
        free(h_mtest);
        printf("\n");
        fflush(stdout);
    }

    if (N_TRIALS == 0) {
        free(struct_pt); free(struct_ct); free(struct_chat); free(struct_chat4); free(audit_w4); free(audit_p20);
        for (int g = 0; g < n_gpus; g++) free_gpu_ctx6(&gctx[g]);
        free_h_table(&ht_pack4); free_h_table(&ht_bao3);
        return 0;
    }

    trial6_result_t *res_pack = (trial6_result_t *)calloc((size_t)N_TRIALS, sizeof(trial6_result_t));
    trial6_result_t *res_bao1 = (trial6_result_t *)calloc((size_t)N_TRIALS, sizeof(trial6_result_t));
    uint64_t *trial_mk64      = (uint64_t *)calloc((size_t)N_TRIALS, sizeof(uint64_t));
    uint64_t *trial_const48   = (uint64_t *)calloc((size_t)N_TRIALS, sizeof(uint64_t));
    int      *trial_key_id    = (int *)calloc((size_t)N_TRIALS, sizeof(int));
    int      *trial_struct_id = (int *)calloc((size_t)N_TRIALS, sizeof(int));
    assert(res_pack && res_bao1 && trial_mk64 && trial_const48 && trial_key_id && trial_struct_id);

    if (fixed_key_mode) {
        rng_t frng; rng_seed(&frng, run_seed);
        uint64_t fixed_mk = rng_next(&frng);
        for (int r = 0; r < N_TRIALS; r++) {
            uint64_t c48 = rng_next(&frng) & ((1ULL << 48) - 1ULL);
            for (int prev = 0; prev < r; prev++) assert(trial_const48[prev] != c48);
            trial_mk64[r]      = fixed_mk;
            trial_const48[r]   = c48;
            trial_key_id[r]    = 1;
            trial_struct_id[r] = r + 1;
        }
        printf("[Fixed-Key Setup] Blind fixed key mk = %016llx | %d pairwise-distinct 48-bit inactive constants verified!\n\n",
               (unsigned long long)fixed_mk, N_TRIALS);
        fflush(stdout);
    } else {
        for (int k = 0; k < N_TRIALS; k++) {
            rng_t krng;
            rng_seed(&krng, run_seed + (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ULL);
            trial_mk64[k]      = rng_next(&krng);
            trial_const48[k]   = rng_next(&krng) & ((1ULL << 48) - 1ULL);
            trial_key_id[k]    = k + 1;
            trial_struct_id[k] = 1;
            for (int prev = 0; prev < k; prev++) assert(trial_mk64[prev] != trial_mk64[k]);
        }
    }

    FILE *fcsv = fopen(csv_path, "w");
    assert(fcsv != NULL);
    fprintf(fcsv,
        "trial_id,key_id,struct_id,mk_hex,const48_hex,"
        "p_raw,p_rawcnt,p_rec,p_ok,p_wrong,p_col,p_fm_tot,p_fm_wk0,p_fm_tk0,p_gpusec,p_krsec,p_sb,p_s1,p_hp,p_hs,p_kr,"
        "p_nwk0,p_fpw36,p_fpw40,p_fpw44,p_fpw48,p_ntk0,p_fpt36,p_fpt40,p_fpt44,p_fpt48,p_npre,p_pre36,p_pre40,p_pre44,p_pre48,"
        "b1_raw,b1_rawcnt,b1_rec,b1_ok,b1_wrong,b1_col,b1_fm_tot,b1_fm_wk0,b1_fm_tk0,b1_gpusec,b1_krsec,b1_sb,b1_s1,b1_hp,b1_hs,b1_kr,"
        "b1_nwk0,b1_fpw36,b1_fpw40,b1_fpw44,b1_fpw48,b1_fpw52,b1_ntk0,b1_fpt36,b1_fpt40,b1_fpt44,b1_fpt48,b1_fpt52,b1_npre,b1_pre36,b1_pre40,b1_pre44,b1_pre48,b1_pre52\n");
    fflush(fcsv);

    double t_all = omp_get_wtime();
    for (int k = 0; k < N_TRIALS; k++) {
        uint64_t mk64 = trial_mk64[k];
        uint64_t const48 = trial_const48[k];
        uint8_t mk[16], rks[7][16], kh6[16], kh5[16]; uint16_t tk0 = 0;
        build_diagonal_structure(mk64, const48, mk, rks, kh6, kh5, &tk0,
                                 struct_pt, struct_ct, struct_chat, struct_chat4, audit_w4, audit_p20);

        run_one_method_6r(0, n_gpus, gctx, &ht_pack4, struct_pt, struct_ct, struct_chat, struct_chat4,
                          audit_w4, audit_p20, mk, tk0, kh6, kh5[0], rks[4][0],
                          run_seed ^ 0x6A000000ULL ^ (uint64_t)k, &res_pack[k]);
        run_one_method_6r(1, n_gpus, gctx, &ht_bao3, struct_pt, struct_ct, struct_chat, struct_chat4,
                          audit_w4, audit_p20, mk, tk0, kh6, kh5[0], rks[4][0],
                          run_seed ^ 0x6B000000ULL ^ (uint64_t)k, &res_bao1[k]);

        const trial6_result_t *p = &res_pack[k], *b = &res_bao1[k];
        fprintf(fcsv,
            "%d,%d,%d,%016llx,%012llx,"
            "%d,%d,%d,%d,%d,%d,%llu,%llu,%llu,%.2f,%.2f,%llu,%llu,%llu,%llu,%llu,"
            "%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,"
            "%d,%d,%d,%d,%d,%d,%llu,%llu,%llu,%.2f,%.2f,%llu,%llu,%llu,%llu,%llu,"
            "%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
            k + 1, trial_key_id[k], trial_struct_id[k], (unsigned long long)mk64, (unsigned long long)const48,
            p->raw_hit, p->raw_hit_count, p->record_read, p->full_key_ok, p->wrong_key_accepted, p->col_bkt_hit,
            (unsigned long long)p->full_matches_total, (unsigned long long)p->false_matches_wk0, (unsigned long long)p->false_matches_tk0,
            p->gpu_sec, p->kr_sec, (unsigned long long)p->online_sboxes, (unsigned long long)p->s1_ops,
            (unsigned long long)p->h_probes, (unsigned long long)p->h_chain_steps, (unsigned long long)p->kr_ops,
            (unsigned long long)p->n_post_wk0, (unsigned long long)p->fp_post_wk0[0], (unsigned long long)p->fp_post_wk0[1],
            (unsigned long long)p->fp_post_wk0[2], (unsigned long long)p->fp_post_wk0[3],
            (unsigned long long)p->n_post_tk0, (unsigned long long)p->fp_post_tk0[0], (unsigned long long)p->fp_post_tk0[1],
            (unsigned long long)p->fp_post_tk0[2], (unsigned long long)p->fp_post_tk0[3],
            (unsigned long long)p->n_pre, (unsigned long long)p->fp_pre[0], (unsigned long long)p->fp_pre[1],
            (unsigned long long)p->fp_pre[2], (unsigned long long)p->fp_pre[3],
            b->raw_hit, b->raw_hit_count, b->record_read, b->full_key_ok, b->wrong_key_accepted, b->col_bkt_hit,
            (unsigned long long)b->full_matches_total, (unsigned long long)b->false_matches_wk0, (unsigned long long)b->false_matches_tk0,
            b->gpu_sec, b->kr_sec, (unsigned long long)b->online_sboxes, (unsigned long long)b->s1_ops,
            (unsigned long long)b->h_probes, (unsigned long long)b->h_chain_steps, (unsigned long long)b->kr_ops,
            (unsigned long long)b->n_post_wk0, (unsigned long long)b->fp_post_wk0[0], (unsigned long long)b->fp_post_wk0[1],
            (unsigned long long)b->fp_post_wk0[2], (unsigned long long)b->fp_post_wk0[3], (unsigned long long)b->fp_post_wk0[4],
            (unsigned long long)b->n_post_tk0, (unsigned long long)b->fp_post_tk0[0], (unsigned long long)b->fp_post_tk0[1],
            (unsigned long long)b->fp_post_tk0[2], (unsigned long long)b->fp_post_tk0[3], (unsigned long long)b->fp_post_tk0[4],
            (unsigned long long)b->n_pre, (unsigned long long)b->fp_pre[0], (unsigned long long)b->fp_pre[1],
            (unsigned long long)b->fp_pre[2], (unsigned long long)b->fp_pre[3], (unsigned long long)b->fp_pre[4]);
        fflush(fcsv);

        double elapsed = omp_get_wtime() - t_all;
        double eta_min = (elapsed / (double)(k + 1)) * (double)(N_TRIALS - k - 1) / 60.0;
        printf("[%s %2d/%d] mk=%016llx c48=%012llx | Pack: raw=%d rec=%d ok=%d wrong=%d fp48=%llu (%.1fs+%.1fs KR) | "
               "BaoA1: raw=%d rec=%d ok=%d wrong=%d fp52=%llu (%.1fs+%.1fs KR) | ETA=%.1f min\n",
               fixed_key_mode ? "Struct" : "Key", k + 1, N_TRIALS,
               (unsigned long long)mk64, (unsigned long long)const48,
               p->raw_hit, p->record_read, p->full_key_ok, p->wrong_key_accepted, (unsigned long long)p->fp_post_wk0[3], p->gpu_sec, p->kr_sec,
               b->raw_hit, b->record_read, b->full_key_ok, b->wrong_key_accepted, (unsigned long long)b->fp_post_wk0[4], b->gpu_sec, b->kr_sec,
               eta_min);
        fflush(stdout);
    }
    fclose(fcsv);

    double total_sec = omp_get_wtime() - t_all;
    printf("\n====================================================================================================\n");
    printf("COMPLETED %d PAIRED 6-ROUND CMR SR(6,4,4,4) %s IN %.2f s (%.2f min) ACROSS %d GPUS + 48 CPU THREADS\n",
           N_TRIALS, fixed_key_mode ? "FIXED-KEY STRUCTURES" : "KEYS", total_sec, total_sec / 60.0, n_gpus);
    printf("====================================================================================================\n");

    int rawP=0, recP=0, okP=0, wP=0, colP=0, rawB=0, recB=0, okB=0, wB=0, colB=0;
    int both_ok=0, only_P=0, only_B=0, both_fail=0;
    uint64_t fmP=0, fmB=0;
    double gP=0, krP=0, gB=0, krB=0;
    for (int k = 0; k < N_TRIALS; k++) {
        rawP += res_pack[k].raw_hit; recP += res_pack[k].record_read; okP += res_pack[k].full_key_ok;
        wP += res_pack[k].wrong_key_accepted; colP += res_pack[k].col_bkt_hit;
        fmP += res_pack[k].false_matches_wk0 + res_pack[k].false_matches_tk0;
        gP += res_pack[k].gpu_sec; krP += res_pack[k].kr_sec;

        rawB += res_bao1[k].raw_hit; recB += res_bao1[k].record_read; okB += res_bao1[k].full_key_ok;
        wB += res_bao1[k].wrong_key_accepted; colB += res_bao1[k].col_bkt_hit;
        fmB += res_bao1[k].false_matches_wk0 + res_bao1[k].false_matches_tk0;
        gB += res_bao1[k].gpu_sec; krB += res_bao1[k].kr_sec;

        if (res_pack[k].full_key_ok && res_bao1[k].full_key_ok) both_ok++;
        else if (res_pack[k].full_key_ok) only_P++;
        else if (res_bao1[k].full_key_ok) only_B++;
        else both_fail++;
    }
    printf("  [Funnel] Packed    : raw=%d/%d | rec=%d/%d (col_bkt=%d) | key_ok=%d/%d (%.2f%%) | wrong=%d | false_48b_rejected=%llu | avg %.1fs GPU + %.1fs KR\n",
           rawP, N_TRIALS, recP, N_TRIALS, colP, okP, N_TRIALS, 100.0 * okP / N_TRIALS, wP, (unsigned long long)fmP, gP / N_TRIALS, krP / N_TRIALS);
    printf("  [Funnel] Scaled-Bao: raw=%d/%d | rec=%d/%d (col_bkt=%d) | key_ok=%d/%d (%.2f%%) | wrong=%d | false_52b_rejected=%llu | avg %.1fs GPU + %.1fs KR\n",
           rawB, N_TRIALS, recB, N_TRIALS, colB, okB, N_TRIALS, 100.0 * okB / N_TRIALS, wB, (unsigned long long)fmB, gB / N_TRIALS, krB / N_TRIALS);
    printf("  [Paired 2x2] both_ok=%d | only_packed=%d | only_bao=%d | both_fail=%d\n\n", both_ok, only_P, only_B, both_fail);

    report_fp6("6-Round CMR Packed (mc=4, c=0,1,2,3, D=2^16, 16 translates)", N_TRIALS, res_pack, &ht_pack4, 610001ULL);
    report_fp6("6-Round CMR Scaled-Bao A1 (mc=3, c=0,0,0, D=2^16, 1 translate)", N_TRIALS, res_bao1, &ht_bao3, 620001ULL);

    free(trial_mk64); free(trial_const48); free(trial_key_id); free(trial_struct_id);
    free(res_pack); free(res_bao1);
    free(struct_pt); free(struct_ct); free(struct_chat); free(struct_chat4); free(audit_w4); free(audit_p20);
    for (int g = 0; g < n_gpus; g++) free_gpu_ctx6(&gctx[g]);
    free_h_table(&ht_pack4); free_h_table(&ht_bao3);
    return 0;
}
