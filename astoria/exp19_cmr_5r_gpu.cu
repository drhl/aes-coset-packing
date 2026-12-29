/*
 * Experiment 19-CMR & 21a-CMR (Dual-GPU CUDA Engine — Exact CMR Small-AES SR(5, 4, 4, 4)):
 *   64-bit block, 64-bit key, GF(2^4) mod X^4+X+1 (0x13), unstarred last_mc=True,
 *   published CMR Sec. 2.2 S-box 6B542E7A9DFC3108 (0 fixed points, S(1)=B),
 *   standard CMR Sec. 2.3 cyclic AES RotWord key schedule (k1, k2, k3, k0).
 *
 * Modes:
 *   ./exp19_cmr_5r_gpu --dump-vectors
 *   ./exp19_cmr_5r_gpu [N_KEYS] [CSV_PATH] [SEED]
 *   ./exp19_cmr_5r_gpu --fixed-keys <K> <R> [CSV_PATH] [SEED]
 *
 * Compile (RTX PRO 6000 Blackwell, CUDA 13.0):
 *   nvcc -O3 -arch=sm_120 -Xcompiler -O3,-fopenmp,-Wall,-Wextra \
 *        code/exp19_cmr_5r_gpu.cu -o code/exp19_cmr_5r_gpu -lm
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <omp.h>
#include <cuda_runtime.h>

#define MASTER_SEED          0xC351900050000ULL
#define PRE_MARGIN_PP        2.00
#define PRE_MARGIN_FRAC      0.02
#define CHECKPOINT_BATCH     1000
#define GPU_KEY_BATCH        64
#define MAX_MATCHES_PER_KEY  64
#define BOOTSTRAP_B          2000
#define D_SMALL              4096
#define D_LARGE              65536

#define CUDA_CHECK(call) do { \
    cudaError_t _e = (call); \
    if (_e != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(_e)); \
        exit(1); \
    } \
} while (0)

/* ============================================================================
 * 1. Exact Cid-Murphy-Robshaw SR(5, 4, 4, 4) Specification (CPU + GPU)
 * ============================================================================ */
static uint8_t GM4[16][16];
static uint8_t S4[16], IS4[16];
static const uint8_t RCON4[8] = {0x1, 0x2, 0x4, 0x8, 0x3, 0x6, 0xC, 0xB};

__constant__ uint8_t d_GM4[16][16];
__constant__ uint8_t d_S4[16];
__constant__ uint8_t d_IS4[16];
__constant__ uint8_t d_RCON4[8];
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
    for (int a0 = 0; a0 < 16; a0++) {
        uint8_t c0 = GM4[2][a0], c1 = (uint8_t)a0, c2 = (uint8_t)a0, c3 = GM4[3][a0];
        uint8_t r0 = (uint8_t)(GM4[0xE][c0] ^ GM4[0xB][c1] ^ GM4[0xD][c2] ^ GM4[0x9][c3]);
        uint8_t r1 = (uint8_t)(GM4[0x9][c0] ^ GM4[0xE][c1] ^ GM4[0xB][c2] ^ GM4[0xD][c3]);
        uint8_t r2 = (uint8_t)(GM4[0xD][c0] ^ GM4[0x9][c1] ^ GM4[0xE][c2] ^ GM4[0xB][c3]);
        uint8_t r3 = (uint8_t)(GM4[0xB][c0] ^ GM4[0xD][c1] ^ GM4[0x9][c2] ^ GM4[0xE][c3]);
        assert(r0 == a0 && r1 == 0 && r2 == 0 && r3 == 0);
    }
}

static void upload_constants_to_current_gpu(void) {
    uint8_t e_is[16], b_is[16], d_is[16], n_is[16];
    for (int x = 0; x < 16; x++) {
        e_is[x] = GM4[0xE][IS4[x]];
        b_is[x] = GM4[0xB][IS4[x]];
        d_is[x] = GM4[0xD][IS4[x]];
        n_is[x] = GM4[0x9][IS4[x]];
    }
    CUDA_CHECK(cudaMemcpyToSymbol(d_GM4,   GM4,   sizeof(GM4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_S4,    S4,    sizeof(S4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_IS4,   IS4,   sizeof(IS4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_RCON4, RCON4, sizeof(RCON4)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_E_IS4, e_is,  sizeof(e_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_B_IS4, b_is,  sizeof(b_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_D_IS4, d_is,  sizeof(d_is)));
    CUDA_CHECK(cudaMemcpyToSymbol(d_9_IS4, n_is,  sizeof(n_is)));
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

static void sr_key_invert_from_k5(const uint8_t k5[16], uint8_t mk_out[16]) {
    uint8_t W[24][4];
    for (int c = 0; c < 4; c++)
        for (int r = 0; r < 4; r++) W[20 + c][r] = k5[4*c + r];
    for (int i = 23; i >= 4; i--) {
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

static inline void sr5_encrypt_blackbox(const uint8_t pt[16], const uint8_t rks[6][16], uint8_t ct[16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    for (int r = 1; r <= 5; r++) {
        for (int b = 0; b < 16; b++) y[b] = S4[st[b]];
        shift_rows4(y, z);
        mix_columns4(z, w);
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
    }
    memcpy(ct, st, 16);
}

static inline void oracle_encrypt_and_audit(const uint8_t pt[16], const uint8_t rks[6][16],
                                            uint8_t ct[16], uint8_t *true_w3_0, uint32_t *true_p20) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    uint32_t p20 = ((uint32_t)st[0]) << 16;
    for (int r = 1; r <= 5; r++) {
        for (int b = 0; b < 16; b++) y[b] = S4[st[b]];
        shift_rows4(y, z);
        mix_columns4(z, w);
        if (r == 3) *true_w3_0 = w[0];
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
        if (r == 1) {
            p20 |= ((uint32_t)st[0] << 12) | ((uint32_t)st[1] << 8) |
                   ((uint32_t)st[2] << 4)  | ((uint32_t)st[3]);
        }
    }
    *true_p20 = p20;
    memcpy(ct, st, 16);
}

/* Host + Device deterministic PRNG, mix64, and 60-bit bijection perm60 */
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
__host__ __device__ static inline uint64_t perm60(uint64_t x) {
    const uint64_t M60 = (1ULL << 60) - 1ULL;
    x &= M60;
    x ^= x >> 30;
    x = (x * 0xbf58476d1ce4e5b9ULL) & M60;
    x ^= x >> 27;
    x = (x * 0x94d049bb133111ebULL) & M60;
    x ^= x >> 31;
    return x & M60;
}

/* ============================================================================
 * 2. Key-Independent Offline Table H (Host CSR Build + Per-GPU Read-Only Copy)
 * ============================================================================ */
typedef struct {
    uint64_t sig;
    uint32_t payload20;
} raw_h_entry_t;

typedef struct {
    int mc;
    uint8_t c_tgt[4];
    uint32_t nbuckets;
    uint32_t bucket_mask;
    uint32_t *offset;
    uint64_t *sigs;
    uint32_t *payloads;
    uint64_t n_entries;
    uint64_t off_sboxes;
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
    uint64_t total_sb = 0;
    uint64_t est_cap = (mc == 4) ? (1ULL << 20) + (1ULL << 18) : (1ULL << 24) + (1ULL << 21);

    #pragma omp parallel reduction(+:total_sb)
    {
        int tid = omp_get_thread_num();
        uint64_t lcap = (est_cap / (uint64_t)max_t) * 2 + 4096;
        raw_h_entry_t *lb = (raw_h_entry_t *)malloc((size_t)lcap * sizeof(raw_h_entry_t));
        uint64_t lcnt = 0, lsb = 0;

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
            uint8_t x1_0 = (uint8_t)((outer >> 16) & 0xF);
            uint8_t x2_0 = (uint8_t)((outer >> 12) & 0xF);
            uint8_t x2_1 = (uint8_t)((outer >>  8) & 0xF);
            uint8_t x2_2 = (uint8_t)((outer >>  4) & 0xF);
            uint8_t x2_3 = (uint8_t)( outer        & 0xF);

            uint8_t y1_base = S4[x1_0];
            uint8_t z2_0b = S4[x2_0], z2_13b = S4[x2_1], z2_10b = S4[x2_2], z2_7b = S4[x2_3];
            uint8_t dw2_0[16], dw2_5[16], dw2_10[16], dw2_15[16];
            dw2_0[0] = dw2_5[0] = dw2_10[0] = dw2_15[0] = 0;
            for (int i = 1; i < 16; i++) {
                uint8_t dy1 = (uint8_t)(S4[x1_0 ^ i] ^ y1_base);
                uint8_t dz0  = (uint8_t)(S4[x2_0 ^ GM4[2][dy1]] ^ z2_0b);
                uint8_t dz13 = (uint8_t)(S4[x2_1 ^ dy1]         ^ z2_13b);
                uint8_t dz10 = (uint8_t)(S4[x2_2 ^ dy1]         ^ z2_10b);
                uint8_t dz7  = (uint8_t)(S4[x2_3 ^ GM4[3][dy1]] ^ z2_7b);
                dw2_0[i]  = GM4[2][dz0];
                dw2_5[i]  = dz7;
                dw2_10[i] = GM4[2][dz10];
                dw2_15[i] = dz13;
            }
            lsb += 15 * 5;

            uint64_t v0[16], v5[16], v10[16], v15[16];
            for (int x = 0; x < 16; x++) {
                uint64_t a0 = 0, a5 = 0, a10 = 0, a15 = 0;
                for (int i = 0; i < 16; i++) {
                    a0  |= ((uint64_t)GM4[2][S4[x ^ dw2_0[i]]])  << (4 * i);
                    a5  |= ((uint64_t)GM4[3][S4[x ^ dw2_5[i]]])  << (4 * i);
                    a10 |= ((uint64_t)       S4[x ^ dw2_10[i]])  << (4 * i);
                    a15 |= ((uint64_t)       S4[x ^ dw2_15[i]])  << (4 * i);
                }
                v0[x] = a0; v5[x] = a5; v10[x] = a10; v15[x] = a15;
            }
            lsb += 4 * 16 * 16;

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
                    uint64_t full_w3 = ta_vec[a] ^ bv;
                    uint64_t sig = full_w3 >> (4 * mc);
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
        total_sb += lsb;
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
    for (int t = 0; t < max_t; t++) {
        for (uint64_t j = 0; j < tcnt[t]; j++) {
            uint32_t bkt = (uint32_t)(mix64(tbuf[t][j].sig & mask36) & ht->bucket_mask);
            counts[bkt]++;
        }
    }
    uint32_t acc = 0;
    for (uint32_t b = 0; b < nbuckets; b++) {
        ht->offset[b] = acc;
        acc += counts[b];
    }
    ht->offset[nbuckets] = acc;
    assert((uint64_t)acc == tot);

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

    ht->off_sboxes = total_sb;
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
 * 3. GPU Data Structures & Kernels (100% Bit-Exact Zero-Cheat Black-Box!)
 * ============================================================================ */
typedef struct {
    uint64_t mk64;
    uint64_t nonce60;
    uint64_t d_offset;
    int      key_id;
    int      struct_id;
    uint8_t  rks[6][16];
    uint8_t  true_kh5_0, true_kh5_13, true_kh5_10, true_kh5_7;
    uint8_t  true_kh4_0, true_k3_0;
    uint8_t  pad[2];
    uint64_t pre_seed[3];
} gpu_key_info_t;

typedef struct {
    uint32_t d;
    uint32_t payload20;
    uint8_t  x0, k0, k13, k10, k7, kh4, k3, flags; /* bit0=is_true_key, bit1=col_bkt */
} gpu_match_t;

typedef struct {
    uint32_t raw_hit_count;
    uint32_t match_count;
    uint32_t match_overflow;
    uint32_t pad;
    uint64_t online_sboxes;
    uint64_t s1_ops;
    uint64_t h_probes;
    uint64_t h_chain_steps;
    uint64_t n_comp_post;
    uint64_t fp_post[5];
    uint64_t n_comp_pre;
    uint64_t fp_pre[5];
} gpu_key_stats_t;

/* Kernel 1: Black-box SR(5,4,4,4) encryption of 65,536 distinct delta-sets per key
 *           + external post-hoc raw-hit audit for all 3 methods!
 *           Grid: dim3(D_LARGE / 256, k_batch), Block: 256 (1 thread = 1 delta-set of 16 plaintexts) */
__global__ void kernel_oracle_encrypt(const gpu_key_info_t * __restrict__ keys,
                                      uint16_t * __restrict__ d_chat4,
                                      gpu_key_stats_t * __restrict__ st_pack,
                                      gpu_key_stats_t * __restrict__ st_bao1,
                                      gpu_key_stats_t * __restrict__ st_bao2) {
    int d  = blockIdx.x * blockDim.x + threadIdx.x;
    int bk = blockIdx.y;
    if (d >= D_LARGE) return;

    const gpu_key_info_t *ki = &keys[bk];
    uint64_t b60 = perm60((ki->d_offset + (uint64_t)d) ^ ki->nonce60);
    uint8_t base[16];
    base[0] = 0;
    #pragma unroll
    for (int i = 1; i < 16; i++) base[i] = (uint8_t)((b60 >> (4 * (i - 1))) & 0xF);

    uint8_t w3[16];
    uint16_t *out_ptr = d_chat4 + (((size_t)bk * D_LARGE + (size_t)d) << 4);

    for (int x = 0; x < 16; x++) {
        uint8_t st[16], y[16], z[16], w[16];
        st[0] = (uint8_t)((uint8_t)x ^ ki->rks[0][0]);
        #pragma unroll
        for (int b = 1; b < 16; b++) st[b] = (uint8_t)(base[b] ^ ki->rks[0][b]);

        #pragma unroll
        for (int r = 1; r <= 5; r++) {
            #pragma unroll
            for (int b = 0; b < 16; b++) y[b] = d_S4[st[b]];
            z[0]  = y[0];  z[1]  = y[5];  z[2]  = y[10]; z[3]  = y[15];
            z[4]  = y[4];  z[5]  = y[9];  z[6]  = y[14]; z[7]  = y[3];
            z[8]  = y[8];  z[9]  = y[13]; z[10] = y[2];  z[11] = y[7];
            z[12] = y[12]; z[13] = y[1];  z[14] = y[6];  z[15] = y[11];
            #pragma unroll
            for (int c = 0; c < 4; c++) {
                uint8_t a0 = z[4*c], a1 = z[4*c+1], a2 = z[4*c+2], a3 = z[4*c+3];
                w[4*c+0] = (uint8_t)(d_GM4[2][a0] ^ d_GM4[3][a1] ^ a2 ^ a3);
                w[4*c+1] = (uint8_t)(a0 ^ d_GM4[2][a1] ^ d_GM4[3][a2] ^ a3);
                w[4*c+2] = (uint8_t)(a0 ^ a1 ^ d_GM4[2][a2] ^ d_GM4[3][a3]);
                w[4*c+3] = (uint8_t)(d_GM4[3][a0] ^ a1 ^ a2 ^ d_GM4[2][a3]);
            }
            if (r == 3) w3[x] = w[0];
            #pragma unroll
            for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ ki->rks[r][b]);
        }

        /* Compute only the 4 active InvMC nibbles of ciphertext: chat[0], chat[13], chat[10], chat[7]
         *   chat[0]  = row 0 of col 0 (st[0..3])
         *   chat[7]  = row 3 of col 1 (st[4..7])
         *   chat[10] = row 2 of col 2 (st[8..11])
         *   chat[13] = row 1 of col 3 (st[12..15]) */
        uint8_t c0  = (uint8_t)(d_GM4[0xE][st[0]]  ^ d_GM4[0xB][st[1]]  ^ d_GM4[0xD][st[2]]  ^ d_GM4[0x9][st[3]]);
        uint8_t c7  = (uint8_t)(d_GM4[0xB][st[4]]  ^ d_GM4[0xD][st[5]]  ^ d_GM4[0x9][st[6]]  ^ d_GM4[0xE][st[7]]);
        uint8_t c10 = (uint8_t)(d_GM4[0xD][st[8]]  ^ d_GM4[0x9][st[9]]  ^ d_GM4[0xE][st[10]] ^ d_GM4[0xB][st[11]]);
        uint8_t c13 = (uint8_t)(d_GM4[0x9][st[12]] ^ d_GM4[0xE][st[13]] ^ d_GM4[0xB][st[14]] ^ d_GM4[0xD][st[15]]);
        out_ptr[x] = (uint16_t)(c0 | ((uint16_t)c13 << 4) | ((uint16_t)c10 << 8) | ((uint16_t)c7 << 12));
    }

    /* External post-hoc raw-hit audit */
    if (d < D_SMALL) {
        uint32_t ph = 0;
        #pragma unroll
        for (int x0 = 0; x0 < 16; x0++) {
            if (w3[x0 ^ 0] == 0 && w3[x0 ^ 1] == 1 && w3[x0 ^ 2] == 2 && w3[x0 ^ 3] == 3) ph++;
        }
        if (ph) atomicAdd(&st_pack[bk].raw_hit_count, ph);
        if (w3[0] == 0 && w3[1] == 0 && w3[2] == 0) atomicAdd(&st_bao1[bk].raw_hit_count, 1U);
    }
    if (w3[0] == 0 && w3[1] == 0 && w3[2] == 0 && w3[3] == 0) atomicAdd(&st_bao2[bk].raw_hit_count, 1U);
}

/* Warp-level sum reduction for uint64_t */
__device__ static inline uint64_t warp_reduce_sum_u64(uint64_t v) {
    for (int off = 16; off > 0; off >>= 1)
        v += __shfl_down_sync(0xFFFFFFFFU, v, off);
    return v;
}

/* Kernel 2: Lossless Black-Box Online Attack + Pre-Selection FP Baseline!
 *   Template parameters: MC in {3, 4}, N_TRANS in {1, 16}, PRE_PER_DSET in {16, 64, 256}, METHOD_IDX in {0, 1, 2}
 *   Grid : dim3(n_dsets, k_batch)  — 1 block of 256 threads processes 1 delta-set (all N_TRANS translates!)
 *   Shared memory: ~33 KiB/block (s1_head[4096] + s1_next[4096] + s1_hi4[4096] + s_u01[256][16] + e0/b13/d10/n7) */
template<int MC, int N_TRANS, int PRE_PER_DSET, int METHOD_IDX>
__global__ void kernel_online_attack(const gpu_key_info_t * __restrict__ keys,
                                     const uint16_t * __restrict__ d_chat4,
                                     gpu_h_table_t ht,
                                     gpu_key_stats_t * __restrict__ stats,
                                     gpu_match_t * __restrict__ matches) {
    const int d   = blockIdx.x;
    const int bk  = blockIdx.y;
    const int tid = threadIdx.x; /* 0..255 */

    __shared__ uint8_t  s_e0[16][16];
    __shared__ uint8_t  s_b13[16][16];
    __shared__ uint8_t  s_d10[16][16];
    __shared__ uint8_t  s_n7[16][16];
    __shared__ uint8_t  s_u01[256][16];
    __shared__ int32_t  s_head[4096];
    __shared__ int16_t  s_next[4096];
    __shared__ uint8_t  s_hi4[4096];
    __shared__ uint8_t  s_sc_k3[16][4];
    __shared__ uint64_t s_red[8][15]; /* 8 warps x 15 counters */

    const gpu_key_info_t *ki = &keys[bk];
    const uint8_t tk0  = ki->true_kh5_0;
    const uint8_t tk13 = ki->true_kh5_13;
    const uint8_t tk10 = ki->true_kh5_10;
    const uint8_t tk7  = ki->true_kh5_7;
    const uint8_t tkh4 = ki->true_kh4_0;
    const uint8_t tk3  = ki->true_k3_0;

    /* 1. Precompute e0, b13, d10, n7 for this delta-set (256 threads = 16 keys x 16 texts!) */
    {
        int k = tid >> 4;
        int x = tid & 0xF;
        uint16_t packed = d_chat4[(((size_t)bk * D_LARGE + (size_t)d) << 4) + x];
        s_e0[k][x]  = d_E_IS4[( packed        & 0xF) ^ k];
        s_b13[k][x] = d_B_IS4[((packed >>  4) & 0xF) ^ k];
        s_d10[k][x] = d_D_IS4[((packed >>  8) & 0xF) ^ k];
        s_n7[k][x]  = d_9_IS4[((packed >> 12) & 0xF) ^ k];
        if (tid < 16) {
            #pragma unroll
            for (int i = 0; i < MC; i++) s_sc_k3[tid][i] = d_S4[ht.c_tgt[i] ^ tid];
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

    /* 2. Pre-selection FP baseline (uniform random wrong tuples BEFORE mc filter!) */
    if (tid < PRE_PER_DSET) {
        rng_t prng;
        rng_seed(&prng, ki->pre_seed[METHOD_IDX] ^ ((uint64_t)d * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)tid * 0xbf58476d1ce4e5b9ULL));
        uint64_t rv = rng_next(&prng);
        int x0      = (N_TRANS == 16) ? (int)(rv & 0xF) : 0;
        uint8_t k0  = (uint8_t)((rv >>  4) & 0xF);
        uint8_t k13 = (uint8_t)((rv >>  8) & 0xF);
        uint8_t k10 = (uint8_t)((rv >> 12) & 0xF);
        uint8_t k7  = (uint8_t)((rv >> 16) & 0xF);
        uint8_t kh4 = (uint8_t)((rv >> 20) & 0xF);
        uint8_t k3  = (uint8_t)((rv >> 24) & 0xF);
        if (!(k0 == tk0 && k13 == tk13 && k10 == tk10 && k7 == tk7 && kh4 == tkh4 && k3 == tk3)) {
            uint64_t sig = 0;
            #pragma unroll
            for (int i = MC; i < 16; i++) {
                int idx = x0 ^ i;
                uint8_t z4 = (uint8_t)(s_e0[k0][idx] ^ s_b13[k13][idx] ^ s_d10[k10][idx] ^ s_n7[k7][idx] ^ kh4);
                uint8_t w3 = (uint8_t)(d_IS4[z4] ^ k3);
                sig |= ((uint64_t)w3) << (4 * (i - MC));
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

    /* 3. Online attack across all N_TRANS translates of this delta-set */
    for (int x0 = 0; x0 < N_TRANS; x0++) {
        /* Clear s_head[0..4095] in 16 parallel stores per thread */
        #pragma unroll
        for (int j = 0; j < 16; j++) s_head[tid + (j << 8)] = -1;
        __syncthreads();

        /* Online2: thread tid = ab = (k0 << 4) | k13 computes u01[ab][0..15] & inserts 16 entries (k3=0..15) */
        {
            int ab  = tid;
            int k0  = ab >> 4;
            int k13 = ab & 0xF;
            uint8_t u_loc[16];
            #pragma unroll
            for (int i = 0; i < 16; i++) {
                uint8_t uv = (uint8_t)(s_e0[k0][x0 ^ i] ^ s_b13[k13][x0 ^ i]);
                u_loc[i] = uv;
                s_u01[ab][i] = uv;
            }
            uint8_t a0 = u_loc[0], a1 = u_loc[1], a2 = u_loc[2], a3 = (MC == 4) ? u_loc[3] : 0;
            #pragma unroll
            for (int k3 = 0; k3 < 16; k3++) {
                int id = (ab << 4) | k3;
                uint32_t bkt = ((uint32_t)(a0 ^ s_sc_k3[k3][0]))
                             | ((uint32_t)(a1 ^ s_sc_k3[k3][1]) << 4)
                             | ((uint32_t)(a2 ^ s_sc_k3[k3][2]) << 8);
                if (MC == 4) s_hi4[id] = (uint8_t)(a3 ^ s_sc_k3[k3][3]);
                int old = atomicExch(&s_head[bkt], id);
                s_next[id] = (int16_t)old;
            }
        }
        __syncthreads();

        /* Online3: thread tid = (k10 << 4) | k7 probes S_1 for kh4 = 0..15 & scans H chain */
        {
            uint8_t k10 = (uint8_t)(tid >> 4);
            uint8_t k7  = (uint8_t)(tid & 0xF);
            uint8_t v23[16];
            #pragma unroll
            for (int i = 0; i < 16; i++)
                v23[i] = (uint8_t)(s_d10[k10][x0 ^ i] ^ s_n7[k7][x0 ^ i]);
            uint8_t v0 = v23[0], v1 = v23[1], v2 = v23[2], v3 = (MC == 4) ? v23[3] : 0;

            for (int kh4 = 0; kh4 < 16; kh4++) {
                uint32_t pbkt = ((uint32_t)(v0 ^ kh4))
                              | ((uint32_t)(v1 ^ kh4) << 4)
                              | ((uint32_t)(v2 ^ kh4) << 8);
                uint8_t phi4 = (MC == 4) ? (uint8_t)(v3 ^ kh4) : 0;

                for (int id = s_head[pbkt]; id != -1; id = (int)s_next[id]) {
                    if (MC == 4 && s_hi4[id] != phi4) continue;
                    int ab = id >> 4;
                    uint8_t k0  = (uint8_t)(ab >> 4);
                    uint8_t k13 = (uint8_t)(ab & 0xF);
                    uint8_t k3  = (uint8_t)(id & 0xF);

                    uint64_t sig = 0;
                    #pragma unroll
                    for (int i = MC; i < 16; i++) {
                        uint8_t z4 = (uint8_t)(s_u01[ab][i] ^ v23[i] ^ kh4);
                        uint8_t w3 = (uint8_t)(d_IS4[z4] ^ k3);
                        sig |= ((uint64_t)w3) << (4 * (i - MC));
                    }
                    l_on_sb += (uint64_t)(16 - MC);
                    l_hp++;

                    int is_true_key = (k0 == tk0 && k13 == tk13 && k10 == tk10 &&
                                       k7 == tk7 && kh4 == tkh4 && k3 == tk3);
                    if (!is_true_key) l_npost++;

                    uint32_t hbkt = (uint32_t)(mix64(sig & mask36) & ht.bucket_mask);
                    uint32_t beg = ht.d_offset[hbkt], end = ht.d_offset[hbkt + 1];
                    l_hs += (uint64_t)(end - beg);
                    for (uint32_t p = beg; p < end; p++) {
                        uint64_t diff = ht.d_sigs[p] ^ sig;
                        if (!is_true_key && (diff & mask36) == 0) {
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
                            uint32_t m_idx = atomicAdd(&stats[bk].match_count, 1U);
                            if (m_idx < MAX_MATCHES_PER_KEY) {
                                gpu_match_t *m = &matches[(size_t)bk * MAX_MATCHES_PER_KEY + m_idx];
                                m->d         = (uint32_t)d;
                                m->payload20 = ht.d_payloads[p];
                                m->x0        = (uint8_t)x0;
                                m->k0        = k0;
                                m->k13       = k13;
                                m->k10       = k10;
                                m->k7        = k7;
                                m->kh4       = (uint8_t)kh4;
                                m->k3        = k3;
                                m->flags     = (uint8_t)((is_true_key ? 1 : 0) | (((end - beg) > 1) ? 2 : 0));
                            } else {
                                atomicAdd(&stats[bk].match_overflow, 1U);
                            }
                        }
                    }
                }
            }
        }
        __syncthreads();
    }

    /* 4. Block-wide reduction of 15 uint64_t counters -> single global atomicAdd per counter! */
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
            gpu_key_stats_t *st = &stats[bk];
            switch (tid) {
                case  0: atomicAdd((unsigned long long *)&st->online_sboxes, (unsigned long long)tot); break;
                case  1: atomicAdd((unsigned long long *)&st->h_probes,      (unsigned long long)tot); break;
                case  2: atomicAdd((unsigned long long *)&st->h_chain_steps, (unsigned long long)tot); break;
                case  3: atomicAdd((unsigned long long *)&st->n_comp_post,   (unsigned long long)tot); break;
                case  4: atomicAdd((unsigned long long *)&st->n_comp_pre,    (unsigned long long)tot); break;
                case  5: atomicAdd((unsigned long long *)&st->fp_post[0],    (unsigned long long)tot); break;
                case  6: atomicAdd((unsigned long long *)&st->fp_post[1],    (unsigned long long)tot); break;
                case  7: atomicAdd((unsigned long long *)&st->fp_post[2],    (unsigned long long)tot); break;
                case  8: atomicAdd((unsigned long long *)&st->fp_post[3],    (unsigned long long)tot); break;
                case  9: atomicAdd((unsigned long long *)&st->fp_post[4],    (unsigned long long)tot); break;
                case 10: atomicAdd((unsigned long long *)&st->fp_pre[0],     (unsigned long long)tot); break;
                case 11: atomicAdd((unsigned long long *)&st->fp_pre[1],     (unsigned long long)tot); break;
                case 12: atomicAdd((unsigned long long *)&st->fp_pre[2],     (unsigned long long)tot); break;
                case 13: atomicAdd((unsigned long long *)&st->fp_pre[3],     (unsigned long long)tot); break;
                case 14: atomicAdd((unsigned long long *)&st->fp_pre[4],     (unsigned long long)tot); break;
            }
        }
    }
    if (tid == 0) {
        atomicAdd((unsigned long long *)&stats[bk].s1_ops, (unsigned long long)(8192ULL * (uint64_t)N_TRANS));
    }
}

/* ============================================================================
 * 4. Exact CPU Full 64-Bit Master-Key Recovery (Identical to CPU Reference!)
 * ============================================================================ */
typedef struct {
    uint64_t dsig60;
    int32_t next;
} hc_entry_t;

static int recover_remaining_col(const uint8_t chat[16][16], int col,
                                 const uint8_t dw2[16][16],
                                 uint8_t out_kh5_diag[4][4], int *n_out,
                                 uint64_t *kr_ops) {
    const int x3_idx[4] = {
        4 * col + 0,
        4 * ((col + 1) & 3) + 1,
        4 * ((col + 2) & 3) + 2,
        4 * ((col + 3) & 3) + 3
    };
    const int c5_idx[4] = {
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
            a0 |= ((uint64_t)(GM4[2][S4[x ^ dw2[i][x3_idx[0]]]] ^ b0)) << (4 * (i - 1));
            a1 |= ((uint64_t)(GM4[3][S4[x ^ dw2[i][x3_idx[1]]]] ^ b1)) << (4 * (i - 1));
            a2 |= ((uint64_t)(       S4[x ^ dw2[i][x3_idx[2]]]  ^ b2)) << (4 * (i - 1));
            a3 |= ((uint64_t)(       S4[x ^ dw2[i][x3_idx[3]]]  ^ b3)) << (4 * (i - 1));
        }
        v0[x] = a0; v1[x] = a1; v2[x] = a2; v3[x] = a3;
    }

    int32_t *head = (int32_t *)malloc(65536 * sizeof(int32_t));
    hc_entry_t *ent = (hc_entry_t *)malloc(65536 * sizeof(hc_entry_t));
    assert(head != NULL && ent != NULL);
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
            t0[k][i] = GM4[0xE][IS4[chat[i][c5_idx[0]] ^ k]];
            t1[k][i] = GM4[0xB][IS4[chat[i][c5_idx[1]] ^ k]];
            t2[k][i] = GM4[0xD][IS4[chat[i][c5_idx[2]] ^ k]];
            t3[k][i] = GM4[0x9][IS4[chat[i][c5_idx[3]] ^ k]];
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
                    uint8_t z4_raw[16];
                    for (int i = 0; i < 16; i++) z4_raw[i] = (uint8_t)(s012[i] ^ t3[k3][i]);
                    for (int kh4 = 0; kh4 < 16; kh4++) {
                        uint8_t w3_0 = IS4[z4_raw[0] ^ kh4];
                        uint16_t d16 = (uint16_t)(
                            ((uint16_t)(IS4[z4_raw[1] ^ kh4] ^ w3_0)) |
                            ((uint16_t)(IS4[z4_raw[2] ^ kh4] ^ w3_0) << 4) |
                            ((uint16_t)(IS4[z4_raw[3] ^ kh4] ^ w3_0) << 8) |
                            ((uint16_t)(IS4[z4_raw[4] ^ kh4] ^ w3_0) << 12));
                        int32_t p = head[d16];
                        if (p == -1) continue;
                        uint8_t d5 = (uint8_t)(IS4[z4_raw[5] ^ kh4] ^ w3_0);
                        int need_full = 0;
                        for (int32_t q = p; q != -1; q = ent[q].next) {
                            if (((ent[q].dsig60 >> 16) & 0xFULL) == d5) { need_full = 1; break; }
                        }
                        if (!need_full) continue;
                        uint64_t d = (uint64_t)d16 | ((uint64_t)d5 << 16);
                        for (int i = 6; i < 16; i++)
                            d |= ((uint64_t)(IS4[z4_raw[i] ^ kh4] ^ w3_0)) << (4 * (i - 1));
                        for (int32_t q = p; q != -1; q = ent[q].next) {
                            if (ent[q].dsig60 == d) {
                                int dup = 0;
                                for (int r = 0; r < found; r++) {
                                    if (out_kh5_diag[r][0] == k0 && out_kh5_diag[r][1] == k1 &&
                                        out_kh5_diag[r][2] == k2 && out_kh5_diag[r][3] == k3) { dup = 1; break; }
                                }
                                if (!dup && found < 4) {
                                    out_kh5_diag[found][0] = (uint8_t)k0;
                                    out_kh5_diag[found][1] = (uint8_t)k1;
                                    out_kh5_diag[found][2] = (uint8_t)k2;
                                    out_kh5_diag[found][3] = (uint8_t)k3;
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

static int recover_full_64bit_key_from_match(const uint8_t pt0[16], const uint8_t ct0[16],
                                             const uint8_t pt1[16], const uint8_t ct1[16],
                                             const uint8_t chat_ord[16][16],
                                             const uint8_t kh5_d0[4], uint32_t payload20,
                                             uint8_t mk_out[16], uint64_t *kr_ops) {
    uint8_t x1_0 = (uint8_t)((payload20 >> 16) & 0xF);
    uint8_t x2_0[4] = {
        (uint8_t)((payload20 >> 12) & 0xF),
        (uint8_t)((payload20 >>  8) & 0xF),
        (uint8_t)((payload20 >>  4) & 0xF),
        (uint8_t)( payload20        & 0xF)
    };
    uint8_t y1_base = S4[x1_0];
    uint8_t z2_base[4] = { S4[x2_0[0]], S4[x2_0[1]], S4[x2_0[2]], S4[x2_0[3]] };
    uint8_t dw2[16][16];
    memset(dw2, 0, sizeof(dw2));
    for (int i = 1; i < 16; i++) {
        uint8_t dy1 = (uint8_t)(S4[x1_0 ^ i] ^ y1_base);
        uint8_t dz2[16]; memset(dz2, 0, 16);
        dz2[0]  = (uint8_t)(S4[x2_0[0] ^ GM4[2][dy1]] ^ z2_base[0]);
        dz2[13] = (uint8_t)(S4[x2_0[1] ^ dy1]         ^ z2_base[1]);
        dz2[10] = (uint8_t)(S4[x2_0[2] ^ dy1]         ^ z2_base[2]);
        dz2[7]  = (uint8_t)(S4[x2_0[3] ^ GM4[3][dy1]] ^ z2_base[3]);
        mix_columns4(dz2, dw2[i]);
    }

    uint8_t c1_cand[4][4], c2_cand[4][4], c3_cand[4][4];
    int n1 = 0, n2 = 0, n3 = 0;
    if (!recover_remaining_col(chat_ord, 1, dw2, c1_cand, &n1, kr_ops)) return 0;
    if (!recover_remaining_col(chat_ord, 2, dw2, c2_cand, &n2, kr_ops)) return 0;
    if (!recover_remaining_col(chat_ord, 3, dw2, c3_cand, &n3, kr_ops)) return 0;

    for (int a = 0; a < n1; a++) {
        for (int b = 0; b < n2; b++) {
            for (int c = 0; c < n3; c++) {
                uint8_t kh5[16], k5[16], cand_mk[16], cand_rks[6][16], tc0[16], tc1[16];
                kh5[0]  = kh5_d0[0];     kh5[13] = kh5_d0[1];     kh5[10] = kh5_d0[2];     kh5[7]  = kh5_d0[3];
                kh5[4]  = c1_cand[a][0]; kh5[1]  = c1_cand[a][1]; kh5[14] = c1_cand[a][2]; kh5[11] = c1_cand[a][3];
                kh5[8]  = c2_cand[b][0]; kh5[5]  = c2_cand[b][1]; kh5[2]  = c2_cand[b][2]; kh5[15] = c2_cand[b][3];
                kh5[12] = c3_cand[c][0]; kh5[9]  = c3_cand[c][1]; kh5[6]  = c3_cand[c][2]; kh5[3]  = c3_cand[c][3];
                mix_columns4(kh5, k5);
                sr_key_invert_from_k5(k5, cand_mk);
                sr_key_expand(cand_mk, 5, cand_rks);
                sr5_encrypt_blackbox(pt0, cand_rks, tc0);
                if (memcmp(tc0, ct0, 16) == 0) {
                    sr5_encrypt_blackbox(pt1, cand_rks, tc1);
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
 * 5. Host Per-Key Result Struct, GPU Context & Statistical Reporting
 * ============================================================================ */
typedef struct {
    int      raw_hit;
    int      raw_hit_count;
    int      record_read;
    int      full_key_ok;
    int      wrong_key_accepted;
    int      collision_bucket_hit;
    uint64_t online_sboxes;
    uint64_t s1_ops;
    uint64_t h_probes;
    uint64_t h_chain_steps;
    uint64_t kr_ops;
    double   gpu_sec;
    uint64_t n_comp_post;
    uint64_t fp_post[5];
    uint64_t n_comp_pre;
    uint64_t fp_pre[5];
} trial_result_t;

typedef struct {
    int dev_id;
    gpu_h_table_t gh_pack, gh_bao1, gh_bao2;
    gpu_key_info_t  *d_keys;
    uint16_t        *d_chat4;
    gpu_key_stats_t *d_st[3];
    gpu_match_t     *d_matches[3];
    gpu_key_info_t  *h_keys;
    gpu_key_stats_t *h_st[3];
    gpu_match_t     *h_matches[3];
} gpu_ctx_t;

static void init_gpu_ctx(gpu_ctx_t *ctx, int dev_id,
                         const h_table_t *hp, const h_table_t *hb1, const h_table_t *hb2) {
    ctx->dev_id = dev_id;
    CUDA_CHECK(cudaSetDevice(dev_id));
    upload_constants_to_current_gpu();
    upload_h_table_to_gpu(hp,  &ctx->gh_pack);
    upload_h_table_to_gpu(hb1, &ctx->gh_bao1);
    upload_h_table_to_gpu(hb2, &ctx->gh_bao2);

    CUDA_CHECK(cudaMalloc(&ctx->d_keys,  GPU_KEY_BATCH * sizeof(gpu_key_info_t)));
    CUDA_CHECK(cudaMalloc(&ctx->d_chat4, (size_t)GPU_KEY_BATCH * D_LARGE * 16ULL * sizeof(uint16_t)));
    ctx->h_keys = (gpu_key_info_t *)malloc(GPU_KEY_BATCH * sizeof(gpu_key_info_t));
    for (int m = 0; m < 3; m++) {
        CUDA_CHECK(cudaMalloc(&ctx->d_st[m],      GPU_KEY_BATCH * sizeof(gpu_key_stats_t)));
        CUDA_CHECK(cudaMalloc(&ctx->d_matches[m], (size_t)GPU_KEY_BATCH * MAX_MATCHES_PER_KEY * sizeof(gpu_match_t)));
        ctx->h_st[m]      = (gpu_key_stats_t *)malloc(GPU_KEY_BATCH * sizeof(gpu_key_stats_t));
        ctx->h_matches[m] = (gpu_match_t *)malloc((size_t)GPU_KEY_BATCH * MAX_MATCHES_PER_KEY * sizeof(gpu_match_t));
    }
}

static void free_gpu_ctx(gpu_ctx_t *ctx) {
    CUDA_CHECK(cudaSetDevice(ctx->dev_id));
    free_gpu_h_table(&ctx->gh_pack);
    free_gpu_h_table(&ctx->gh_bao1);
    free_gpu_h_table(&ctx->gh_bao2);
    cudaFree(ctx->d_keys);
    cudaFree(ctx->d_chat4);
    free(ctx->h_keys);
    for (int m = 0; m < 3; m++) {
        cudaFree(ctx->d_st[m]);
        cudaFree(ctx->d_matches[m]);
        free(ctx->h_st[m]);
        free(ctx->h_matches[m]);
    }
}

static void process_matches_cpu(const gpu_key_info_t *ki,
                                const gpu_key_stats_t *st,
                                const gpu_match_t *m_arr,
                                double gpu_sec_per_key,
                                trial_result_t *out) {
    memset(out, 0, sizeof(*out));
    out->raw_hit_count = (int)st->raw_hit_count;
    out->raw_hit       = (st->raw_hit_count > 0) ? 1 : 0;
    out->online_sboxes = st->online_sboxes;
    out->s1_ops        = st->s1_ops;
    out->h_probes      = st->h_probes;
    out->h_chain_steps = st->h_chain_steps;
    out->n_comp_post   = st->n_comp_post;
    out->n_comp_pre    = st->n_comp_pre;
    for (int i = 0; i < 5; i++) {
        out->fp_post[i] = st->fp_post[i];
        out->fp_pre[i]  = st->fp_pre[i];
    }
    out->gpu_sec = gpu_sec_per_key;
    assert(st->match_overflow == 0);

    uint8_t true_mk[16];
    for (int i = 0; i < 16; i++) true_mk[i] = (uint8_t)((ki->mk64 >> (4 * i)) & 0xF);

    uint32_t nm = st->match_count;
    for (uint32_t mi = 0; mi < nm; mi++) {
        const gpu_match_t *m = &m_arr[mi];
        /* Recompute ONLY the single matched delta-set d via the black-box oracle */
        uint64_t b60 = perm60((ki->d_offset + (uint64_t)m->d) ^ ki->nonce60);
        uint8_t base[16]; base[0] = 0;
        for (int i = 1; i < 16; i++) base[i] = (uint8_t)((b60 >> (4 * (i - 1))) & 0xF);
        uint8_t pt[16][16], ct[16][16], chat[16][16];
        uint32_t p20[16];
        for (int x = 0; x < 16; x++) {
            pt[x][0] = (uint8_t)x;
            for (int i = 1; i < 16; i++) pt[x][i] = base[i];
            uint8_t w3_tmp = 0;
            oracle_encrypt_and_audit(pt[x], ki->rks, ct[x], &w3_tmp, &p20[x]);
            inv_mix_columns4(ct[x], chat[x]);
        }
        if ((m->flags & 1) && m->payload20 == p20[m->x0]) {
            out->record_read = 1;
            if (m->flags & 2) out->collision_bucket_hit = 1;
        }
        uint8_t chat_ord[16][16];
        for (int i = 0; i < 16; i++) memcpy(chat_ord[i], chat[m->x0 ^ i], 16);
        uint8_t kh5_d0[4] = { m->k0, m->k13, m->k10, m->k7 };
        uint8_t cand_mk[16];
        uint64_t l_kr = 0;
        int ok = recover_full_64bit_key_from_match(
            pt[m->x0], ct[m->x0], pt[m->x0 ^ 1], ct[m->x0 ^ 1],
            chat_ord, kh5_d0, m->payload20, cand_mk, &l_kr);
        out->kr_ops += l_kr;
        if (ok) {
            if (memcmp(cand_mk, true_mk, 16) == 0) out->full_key_ok = 1;
            else out->wrong_key_accepted++;
        }
    }
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : (da > db) ? 1 : 0;
}
static double normal_sf(double z) {
    return 0.5 * erfc(z / 1.4142135623730950488);
}
static void wilson_ci95(int k, int n, double *lo, double *hi) {
    const double z = 1.959963984540054;
    double p = (double)k / (double)n;
    double denom = 1.0 + (z * z) / (double)n;
    double center = (p + (z * z) / (2.0 * (double)n)) / denom;
    double half = (z / denom) * sqrt((p * (1.0 - p) + (z * z) / (4.0 * (double)n)) / (double)n);
    *lo = fmax(0.0, center - half);
    *hi = fmin(1.0, center + half);
}

static void report_fp_audit_method(const char *mname, int N,
                                   const trial_result_t *res, const h_table_t *ht,
                                   uint64_t boot_seed) {
    int n_widths = (ht->mc == 3) ? 5 : 4;
    const int bits[5] = {36, 40, 44, 48, 52};
    printf("----------------------------------------------------------------------------------------------------\n");
    printf("[FP AUDIT] %s (mc=%d, |H|=%llu, ALL %d keys incl. zeros, B=%d key-cluster bootstrap)\n",
           mname, ht->mc, (unsigned long long)ht->n_entries, N, BOOTSTRAP_B);
    printf("----------------------------------------------------------------------------------------------------\n");
    double *b_post  = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    double *b_pre   = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    double *b_ratio = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    assert(b_post && b_pre && b_ratio);

    for (int bi = 0; bi < n_widths; bi++) {
        uint64_t sum_fpost = 0, sum_npost = 0, sum_fpre = 0, sum_npre = 0;
        int z_post = 0, z_pre = 0;
        for (int k = 0; k < N; k++) {
            sum_fpost += res[k].fp_post[bi]; sum_npost += res[k].n_comp_post;
            sum_fpre  += res[k].fp_pre[bi];  sum_npre  += res[k].n_comp_pre;
            if (res[k].fp_post[bi] == 0) z_post++;
            if (res[k].fp_pre[bi]  == 0) z_pre++;
        }
        double h_ent      = (double)ht->n_entries;
        double pairs_post = (double)sum_npost * h_ent;
        double pairs_pre  = (double)sum_npre  * h_ent;
        double mod_r      = ldexp(1.0, -bits[bi]);
        double exp_post   = pairs_post * mod_r;
        double exp_pre    = pairs_pre  * mod_r;
        double r_post     = (double)sum_fpost / pairs_post;
        double r_pre      = (double)sum_fpre  / pairs_pre;

        double *b_ratio_all = (double *)malloc(BOOTSTRAP_B * sizeof(double));
        int    *b_ratio_ok  = (int *)calloc(BOOTSTRAP_B, sizeof(int));
        assert(b_ratio_all && b_ratio_ok);

        #pragma omp parallel for schedule(static)
        for (int b = 0; b < BOOTSTRAP_B; b++) {
            rng_t brng;
            rng_seed(&brng, boot_seed + (uint64_t)bi * 997ULL + (uint64_t)b * 0x9e3779b97f4a7c15ULL);
            double bf_po = 0.0, bn_po = 0.0, bf_pr = 0.0, bn_pr = 0.0;
            for (int i = 0; i < N; i++) {
                int idx = (int)(rng_next(&brng) % (uint64_t)N);
                bf_po += (double)res[idx].fp_post[bi];
                bn_po += (double)res[idx].n_comp_post * h_ent;
                bf_pr += (double)res[idx].fp_pre[bi];
                bn_pr += (double)res[idx].n_comp_pre * h_ent;
            }
            double rp = bf_po / bn_po;
            double rq = bf_pr / bn_pr;
            b_post[b] = rp / mod_r;
            b_pre[b]  = rq / mod_r;
            if (bf_pr > 0.0) { b_ratio_all[b] = rp / rq; b_ratio_ok[b] = 1; }
        }
        int n_ratio_valid = 0;
        for (int b = 0; b < BOOTSTRAP_B; b++)
            if (b_ratio_ok[b]) b_ratio[n_ratio_valid++] = b_ratio_all[b];
        free(b_ratio_all); free(b_ratio_ok);

        qsort(b_post, BOOTSTRAP_B, sizeof(double), cmp_double);
        qsort(b_pre,  BOOTSTRAP_B, sizeof(double), cmp_double);
        if (n_ratio_valid > 0) qsort(b_ratio, (size_t)n_ratio_valid, sizeof(double), cmp_double);

        double po_lo = b_post[(int)(0.025 * BOOTSTRAP_B)], po_hi = b_post[(int)(0.975 * BOOTSTRAP_B)];
        double pr_lo = b_pre [(int)(0.025 * BOOTSTRAP_B)], pr_hi = b_pre [(int)(0.975 * BOOTSTRAP_B)];
        printf("  b=%2db (M=%2d) | POST: %10llu / %.4e pairs (exp %10.2f, rel=%.4f, boot95 [%.4f, %.4f], z=%d/%d)\n",
               bits[bi], bits[bi] / 4 + ht->mc, (unsigned long long)sum_fpost, pairs_post,
               exp_post, r_post / mod_r, po_lo, po_hi, z_post, N);
        printf("               | PRE : %10llu / %.4e pairs (exp %10.2f, rel=%.4f, boot95 [%.4f, %.4f], z=%d/%d)\n",
               (unsigned long long)sum_fpre, pairs_pre,
               exp_pre, r_pre / mod_r, pr_lo, pr_hi, z_pre, N);
        if (sum_fpre > 0 && n_ratio_valid >= 40) {
            double ra_lo = b_ratio[(int)(0.025 * n_ratio_valid)];
            double ra_hi = b_ratio[(int)(0.975 * n_ratio_valid)];
            printf("               | POST/PRE pooled ratio = %.4f (key-boot 95%% CI [%.4f, %.4f], valid=%d/%d)\n",
                   r_post / r_pre, ra_lo, ra_hi, n_ratio_valid, BOOTSTRAP_B);
        } else {
            printf("               | POST/PRE pooled ratio = undef (pre_hits=%llu, valid_boot=%d/%d)\n",
                   (unsigned long long)sum_fpre, n_ratio_valid, BOOTSTRAP_B);
        }
    }
    printf("\n");
    free(b_post); free(b_pre); free(b_ratio);
}

static void report_cross_post_fp(int N, const trial_result_t *resP, const h_table_t *htP,
                                 const trial_result_t *resB2, const h_table_t *htB2) {
    printf("----------------------------------------------------------------------------------------------------\n");
    printf("[CROSS-METHOD POST FP] Packed (16 translates / 2^12 dsets) vs Bao-A2 (1 translate / 2^16 dsets)\n");
    printf("----------------------------------------------------------------------------------------------------\n");
    const int bits[4] = {36, 40, 44, 48};
    double *b_rat = (double *)malloc(BOOTSTRAP_B * sizeof(double));
    assert(b_rat != NULL);
    for (int bi = 0; bi < 4; bi++) {
        uint64_t fpP = 0, npP = 0, fpB = 0, npB = 0;
        for (int k = 0; k < N; k++) {
            fpP += resP[k].fp_post[bi];  npP += resP[k].n_comp_post;
            fpB += resB2[k].fp_post[bi]; npB += resB2[k].n_comp_post;
        }
        double rP = (double)fpP / ((double)npP * (double)htP->n_entries);
        double rB = (double)fpB / ((double)npB * (double)htB2->n_entries);
        double *b_rat_all = (double *)malloc(BOOTSTRAP_B * sizeof(double));
        int    *b_rat_ok  = (int *)calloc(BOOTSTRAP_B, sizeof(int));
        assert(b_rat_all && b_rat_ok);
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < BOOTSTRAP_B; b++) {
            rng_t brng;
            rng_seed(&brng, 777001ULL + (uint64_t)bi * 53ULL + (uint64_t)b * 0x9e3779b97f4a7c15ULL);
            double f1 = 0.0, n1 = 0.0, f2 = 0.0, n2 = 0.0;
            for (int i = 0; i < N; i++) {
                int idx = (int)(rng_next(&brng) % (uint64_t)N);
                f1 += (double)resP[idx].fp_post[bi];  n1 += (double)resP[idx].n_comp_post * (double)htP->n_entries;
                f2 += (double)resB2[idx].fp_post[bi]; n2 += (double)resB2[idx].n_comp_post * (double)htB2->n_entries;
            }
            if (f2 > 0.0) { b_rat_all[b] = (f1 / n1) / (f2 / n2); b_rat_ok[b] = 1; }
        }
        int nv = 0;
        for (int b = 0; b < BOOTSTRAP_B; b++) if (b_rat_ok[b]) b_rat[nv++] = b_rat_all[b];
        free(b_rat_all); free(b_rat_ok);
        qsort(b_rat, (size_t)nv, sizeof(double), cmp_double);
        double lo = (nv > 0) ? b_rat[(int)(0.025 * nv)] : 0.0;
        double hi = (nv > 0) ? b_rat[(int)(0.975 * nv)] : 0.0;
        printf("  b=%2db (M=%2d) | r_post(Packed)/r_post(Bao-A2) = %.4f (paired key-boot 95%% CI [%.4f, %.4f])\n",
               bits[bi], bits[bi] / 4 + 4, (rB > 0.0) ? (rP / rB) : 0.0, lo, hi);
    }
    printf("\n");
    free(b_rat);
}

static void report_paired_comparison(const char *label, int N,
                                     const trial_result_t *resP, const h_table_t *htP,
                                     const trial_result_t *resBao, const h_table_t *htBao) {
    int both_ok = 0, only_P = 0, only_Bao = 0, both_fail = 0;
    int rawP = 0, recP = 0, okP = 0, wrongP = 0, colP = 0;
    int rawB = 0, recB = 0, okB = 0, wrongB = 0, colB = 0;
    uint64_t rawCntP = 0, rawCntB = 0;
    uint64_t sbP = 0, s1P = 0, hpP = 0, hsP = 0, krP = 0;
    uint64_t sbB = 0, s1B = 0, hpB = 0, hsB = 0, krB = 0;
    double secP = 0.0, secB = 0.0;

    for (int k = 0; k < N; k++) {
        if (resP[k].raw_hit) rawP++;
        rawCntP += (uint64_t)resP[k].raw_hit_count;
        if (resP[k].record_read) recP++;
        if (resP[k].full_key_ok) okP++;
        wrongP += resP[k].wrong_key_accepted;
        colP   += resP[k].collision_bucket_hit;

        if (resBao[k].raw_hit) rawB++;
        rawCntB += (uint64_t)resBao[k].raw_hit_count;
        if (resBao[k].record_read) recB++;
        if (resBao[k].full_key_ok) okB++;
        wrongB += resBao[k].wrong_key_accepted;
        colB   += resBao[k].collision_bucket_hit;

        if (resP[k].full_key_ok && resBao[k].full_key_ok) both_ok++;
        else if (resP[k].full_key_ok && !resBao[k].full_key_ok) only_P++;
        else if (!resP[k].full_key_ok && resBao[k].full_key_ok) only_Bao++;
        else both_fail++;

        sbP += resP[k].online_sboxes; s1P += resP[k].s1_ops; hpP += resP[k].h_probes;
        hsP += resP[k].h_chain_steps; krP += resP[k].kr_ops; secP += resP[k].gpu_sec;
        sbB += resBao[k].online_sboxes; s1B += resBao[k].s1_ops; hpB += resBao[k].h_probes;
        hsB += resBao[k].h_chain_steps; krB += resBao[k].kr_ops; secB += resBao[k].gpu_sec;
    }

    double pP = (double)okP / N, pB = (double)okB / N;
    double wP_lo, wP_hi, wB_lo, wB_hi;
    wilson_ci95(okP, N, &wP_lo, &wP_hi);
    wilson_ci95(okB, N, &wB_lo, &wB_hi);
    const double p_theory = 1.0 - exp(-1.0);
    double zP_th = (pP - p_theory) / sqrt(p_theory * (1.0 - p_theory) / N);
    double zB_th = (pB - p_theory) / sqrt(p_theory * (1.0 - p_theory) / N);

    double diff = pP - pB;
    double p10 = (double)only_P / N, p01 = (double)only_Bao / N;
    double se_diff = sqrt(fmax(0.0, (p10 + p01 - diff * diff) / N));
    double ci90_lo = diff - 1.6448536269514722 * se_diff, ci90_hi = diff + 1.6448536269514722 * se_diff;
    double ci95_lo = diff - 1.9599639845400540 * se_diff, ci95_hi = diff + 1.9599639845400540 * se_diff;
    double tost_p = 1.0;
    if (se_diff > 0.0) {
        double p_lo = normal_sf((diff + PRE_MARGIN_FRAC) / se_diff);
        double p_hi = normal_sf((PRE_MARGIN_FRAC - diff) / se_diff);
        tost_p = fmax(p_lo, p_hi);
    }
    int pass_tost90 = (ci90_lo >= -PRE_MARGIN_FRAC && ci90_hi <= PRE_MARGIN_FRAC);
    int pass_strict95 = (ci95_lo >= -PRE_MARGIN_FRAC && ci95_hi <= PRE_MARGIN_FRAC);
    double mcnemar_z = (only_P + only_Bao > 0) ? ((double)(only_P - only_Bao) / sqrt((double)(only_P + only_Bao))) : 0.0;
    double mcnemar_p = 2.0 * normal_sf(fabs(mcnemar_z));

    printf("====================================================================================================\n");
    printf("%s (N = %d paired random 64-bit keys)\n", label, N);
    printf("====================================================================================================\n");
    printf("  [Funnel] Packed    : raw=%d/%d (mean hits=%.4f) | rec=%d/%d (col_bkt=%d) | key_ok=%d/%d (%.3f%%, Wilson95 [%.3f%%, %.3f%%]) | wrong=%d\n",
           rawP, N, (double)rawCntP / N, recP, N, colP, okP, N, 100.0 * pP, 100.0 * wP_lo, 100.0 * wP_hi, wrongP);
    printf("                       vs random-model 63.212%%: z = %+.2f (two-sided p = %.4g)\n",
           zP_th, 2.0 * normal_sf(fabs(zP_th)));
    printf("  [Funnel] Scaled-Bao: raw=%d/%d (mean hits=%.4f) | rec=%d/%d (col_bkt=%d) | key_ok=%d/%d (%.3f%%, Wilson95 [%.3f%%, %.3f%%]) | wrong=%d\n",
           rawB, N, (double)rawCntB / N, recB, N, colB, okB, N, 100.0 * pB, 100.0 * wB_lo, 100.0 * wB_hi, wrongB);
    printf("                       vs random-model 63.212%%: z = %+.2f (two-sided p = %.4g)\n",
           zB_th, 2.0 * normal_sf(fabs(zB_th)));
    printf("  [Paired 2x2] both_ok=%d | only_packed=%d | only_bao=%d | both_fail=%d | discordant=%.3f%%\n",
           both_ok, only_P, only_Bao, both_fail, 100.0 * (p10 + p01));
    printf("  [Paired Diff] p_Packed - p_Bao = %+.3f pp (SE = %.3f pp)\n", 100.0 * diff, 100.0 * se_diff);
    printf("                90%% CI [%+.3f, %+.3f] pp | 95%% CI [%+.3f, %+.3f] pp\n",
           100.0 * ci90_lo, 100.0 * ci90_hi, 100.0 * ci95_lo, 100.0 * ci95_hi);
    printf("  [Pre-Registered Equivalence (margin +/-%.2f pp)]\n", PRE_MARGIN_PP);
    printf("                TOST (alpha=0.05, 90%% CI): %s (TOST p = %.4g)\n", pass_tost90 ? "PASS" : "FAIL", tost_p);
    printf("                Strict 95%% CI inside band: %s | McNemar two-sided z = %+.3f (p = %.4g)\n",
           pass_strict95 ? "PASS" : "FAIL", mcnemar_z, mcnemar_p);
    printf("  [Work & Cost per Recovered Key (incl. ALL failed trials!)]\n");
    printf("    Packed    : Offline H = %llu entries (%.2f MiB packed / %.2f MiB RAM, build %.2f s)\n",
           (unsigned long long)htP->n_entries, htP->packed_bytes / 1048576.0, htP->actual_ram_bytes / 1048576.0, htP->build_sec);
    printf("                Online/key    : %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.4f gpu-s/key\n",
           (double)sbP / N, (double)s1P / N, (double)hpP / N, (double)hsP / N, (double)krP / N, secP / N);
    if (okP > 0)
        printf("                Online/SUCCESS: %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.4f gpu-s/ok\n",
               (double)sbP / okP, (double)s1P / okP, (double)hpP / okP, (double)hsP / okP, (double)krP / okP, secP / okP);
    printf("    Scaled-Bao: Offline H = %llu entries (%.2f MiB packed / %.2f MiB RAM, build %.2f s)\n",
           (unsigned long long)htBao->n_entries, htBao->packed_bytes / 1048576.0, htBao->actual_ram_bytes / 1048576.0, htBao->build_sec);
    printf("                Online/key    : %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.4f gpu-s/key\n",
           (double)sbB / N, (double)s1B / N, (double)hpB / N, (double)hsB / N, (double)krB / N, secB / N);
    if (okB > 0)
        printf("                Online/SUCCESS: %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.4f gpu-s/ok\n",
               (double)sbB / okB, (double)s1B / okB, (double)hpB / okB, (double)hsB / okB, (double)krB / okB, secB / okB);
    printf("\n");
}

static void report_fixed_key_breakdown(int K_FIXED, int R_STRUCTS,
                                       const gpu_key_info_t *all_keys,
                                       const trial_result_t *resP,
                                       const trial_result_t *resB1,
                                       const trial_result_t *resB2) {
    printf("====================================================================================================\n");
    printf("[FIXED-KEY WITHIN-KEY vs BETWEEN-KEY BREAKDOWN] K = %d fixed keys x R = %d disjoint structures\n",
           K_FIXED, R_STRUCTS);
    printf("====================================================================================================\n");
    printf("  Key |       mk_hex     |  Pack ok/R (rate%%)  | BaoA1 ok/R (rate%%)  | BaoA2 ok/R (rate%%)  | P-A1(pp) | P_fp48 | B1_fp52 | B2_fp48\n");
    printf("  ----+------------------+---------------------+---------------------+---------------------+----------+--------+---------+--------\n");
    double tot_p = 0.0, tot_b1 = 0.0, tot_b2 = 0.0;
    int *ok_p = (int *)calloc((size_t)K_FIXED, sizeof(int));
    int *ok_b1 = (int *)calloc((size_t)K_FIXED, sizeof(int));
    int *ok_b2 = (int *)calloc((size_t)K_FIXED, sizeof(int));
    assert(ok_p && ok_b1 && ok_b2);
    for (int fk = 0; fk < K_FIXED; fk++) {
        uint64_t fp_p = 0, fp_b1 = 0, fp_b2 = 0;
        for (int r = 0; r < R_STRUCTS; r++) {
            int idx = fk * R_STRUCTS + r;
            ok_p[fk]  += resP[idx].full_key_ok;
            ok_b1[fk] += resB1[idx].full_key_ok;
            ok_b2[fk] += resB2[idx].full_key_ok;
            fp_p  += resP[idx].fp_post[3];
            fp_b1 += resB1[idx].fp_post[4];
            fp_b2 += resB2[idx].fp_post[3];
        }
        tot_p += ok_p[fk]; tot_b1 += ok_b1[fk]; tot_b2 += ok_b2[fk];
        double rp = 100.0 * ok_p[fk] / R_STRUCTS;
        double rb1 = 100.0 * ok_b1[fk] / R_STRUCTS;
        double rb2 = 100.0 * ok_b2[fk] / R_STRUCTS;
        printf("  %3d | %016llx | %4d/%d (%6.2f%%) | %4d/%d (%6.2f%%) | %4d/%d (%6.2f%%) | %+7.2f  | %6llu | %7llu | %7llu\n",
               fk + 1, (unsigned long long)all_keys[fk * R_STRUCTS].mk64,
               ok_p[fk], R_STRUCTS, rp, ok_b1[fk], R_STRUCTS, rb1, ok_b2[fk], R_STRUCTS, rb2,
               rp - rb1, (unsigned long long)fp_p, (unsigned long long)fp_b1, (unsigned long long)fp_b2);
    }
    double N_tot = (double)K_FIXED * (double)R_STRUCTS;
    double mp = tot_p / N_tot, mb1 = tot_b1 / N_tot, mb2 = tot_b2 / N_tot;
    double chi_p = 0.0, chi_b1 = 0.0, chi_b2 = 0.0;
    for (int fk = 0; fk < K_FIXED; fk++) {
        double dp = ok_p[fk] - R_STRUCTS * mp;
        double db1 = ok_b1[fk] - R_STRUCTS * mb1;
        double db2 = ok_b2[fk] - R_STRUCTS * mb2;
        chi_p  += (dp * dp)   / (R_STRUCTS * mp  * (1.0 - mp));
        chi_b1 += (db1 * db1) / (R_STRUCTS * mb1 * (1.0 - mb1));
        chi_b2 += (db2 * db2) / (R_STRUCTS * mb2 * (1.0 - mb2));
    }
    printf("  [Between-Key Homogeneity Pearson chi^2 (df=%d)] Packed: %.3f | Bao-A1: %.3f | Bao-A2: %.3f (expected mean = %d.0)\n\n",
           K_FIXED - 1, chi_p, chi_b1, chi_b2, K_FIXED - 1);
    free(ok_p); free(ok_b1); free(ok_b2);
}

int main(int argc, char **argv) {
    init_small_aes_tables();
    if (argc >= 2 && strcmp(argv[1], "--dump-vectors") == 0) {
        printf("SBOX ");
        for (int x = 0; x < 16; x++) printf("%X", S4[x]);
        printf("\n");
        rng_t vrng; rng_seed(&vrng, 0xC35500000100ULL);
        for (int v = 0; v < 100; v++) {
            uint64_t pt64 = rng_next(&vrng);
            uint64_t mk64 = rng_next(&vrng);
            uint8_t pt[16], mk[16], ct[16], rks[6][16];
            for (int i = 0; i < 16; i++) {
                pt[i] = (uint8_t)((pt64 >> (4 * i)) & 0xF);
                mk[i] = (uint8_t)((mk64 >> (4 * i)) & 0xF);
            }
            sr_key_expand(mk, 5, rks);
            sr5_encrypt_blackbox(pt, rks, ct);
            uint64_t ct64 = 0, k5_64 = 0;
            for (int i = 0; i < 16; i++) {
                ct64  |= ((uint64_t)ct[i])     << (4 * i);
                k5_64 |= ((uint64_t)rks[5][i]) << (4 * i);
            }
            printf("VEC 5 %016llx %016llx %016llx %016llx\n",
                   (unsigned long long)pt64, (unsigned long long)mk64,
                   (unsigned long long)ct64, (unsigned long long)k5_64);
        }
        return 0;
    }

    int fixed_mode = 0, K_FIXED = 0, R_STRUCTS = 1;
    int N_KEYS = 50000;
    const char *csv_path = "exp19_cmr_5r_50k_perkey.csv";
    uint64_t run_seed = MASTER_SEED;
    if (argc >= 4 && strcmp(argv[1], "--fixed-keys") == 0) {
        fixed_mode = 1;
        K_FIXED = atoi(argv[2]);
        R_STRUCTS = atoi(argv[3]);
        assert(K_FIXED >= 1 && R_STRUCTS >= 1);
        N_KEYS = K_FIXED * R_STRUCTS;
        if (argc >= 5) csv_path = argv[4];
        if (argc >= 6) run_seed = strtoull(argv[5], NULL, 0);
    } else {
        if (argc >= 2) N_KEYS = atoi(argv[1]);
        if (argc >= 3) csv_path = argv[2];
        if (argc >= 4) run_seed = strtoull(argv[3], NULL, 0);
    }
    assert(N_KEYS >= 1 && N_KEYS <= 500000);

    int n_gpus = 0;
    CUDA_CHECK(cudaGetDeviceCount(&n_gpus));
    assert(n_gpus >= 1);
    if (n_gpus > 2) n_gpus = 2;

    printf("====================================================================================================\n");
    if (fixed_mode) {
        printf("EXPERIMENT 21a-CMR (FIXED-KEY REPEATED STRUCTURES — DUAL-GPU CUDA): EXACT CMR SR(5, 4, 4, 4)\n");
        printf("  K_FIXED = %d keys x R_STRUCTS = %d disjoint structures = %d runs | RUN_SEED = 0x%016llx | GPUS = %d\n",
               K_FIXED, R_STRUCTS, N_KEYS, (unsigned long long)run_seed, n_gpus);
    } else {
        printf("EXPERIMENT 19-CMR (PRE-REGISTERED 50k — DUAL-GPU CUDA): EXACT CMR SMALL-AES SR(5, 4, 4, 4)\n");
        printf("  N_KEYS = %d | RUN_SEED = 0x%016llx | PRE-REGISTERED MARGIN = +/-%.2f pp | GPUS = %d\n",
               N_KEYS, (unsigned long long)run_seed, PRE_MARGIN_PP, n_gpus);
    }
    printf("  Cipher spec: GF(2^4)/(X^4+X+1), CMR S-box 6B542E7A9DFC3108 (0 fixed pts), cyclic RotWord, last_mc=True\n");
    for (int g = 0; g < n_gpus; g++) {
        cudaDeviceProp prop;
        CUDA_CHECK(cudaGetDeviceProperties(&prop, g));
        printf("  GPU %d: %s (SM %d.%d, %d SMs, %.1f GiB VRAM)\n",
               g, prop.name, prop.major, prop.minor, prop.multiProcessorCount, prop.totalGlobalMem / 1073741824.0);
    }
    printf("  Per-run CSV log: %s\n", csv_path);
    printf("====================================================================================================\n");
    fflush(stdout);

    /* 0. Algebraic self-check */
    {
        rng_t srng; rng_seed(&srng, run_seed ^ 0x1111ULL);
        for (int t = 0; t < 2000; t++) {
            uint8_t mk[16], rks[6][16], rec[16];
            for (int i = 0; i < 16; i++) mk[i] = (uint8_t)(rng_next(&srng) & 0xF);
            sr_key_expand(mk, 5, rks);
            sr_key_invert_from_k5(rks[5], rec);
            assert(memcmp(mk, rec, 16) == 0);
        }
        printf("[Self-Check] Exact SR(5,4,4,4) K_5 -> K_0 inverse key schedule: 2000 / 2000 PASS!\n");
    }

    /* 1. Build key-independent Offline tables ONCE before seeing ANY keys */
    const uint8_t c_asym4[4] = {0, 1, 2, 3};
    const uint8_t c_zero4[4] = {0, 0, 0, 0};
    h_table_t ht_pack4, ht_bao3, ht_bao4;
    build_offline_H(&ht_pack4, 4, c_asym4);
    printf("[Offline] Packed   (mc=4, c=0,1,2,3): %llu entries (%.2f MiB packed / %.2f MiB RAM) built in %.2f s\n",
           (unsigned long long)ht_pack4.n_entries, ht_pack4.packed_bytes / 1048576.0, ht_pack4.actual_ram_bytes / 1048576.0, ht_pack4.build_sec);
    build_offline_H(&ht_bao3, 3, c_zero4);
    printf("[Offline] Bao-A1   (mc=3, c=0,0,0)  : %llu entries (%.2f MiB packed / %.2f MiB RAM) built in %.2f s\n",
           (unsigned long long)ht_bao3.n_entries, ht_bao3.packed_bytes / 1048576.0, ht_bao3.actual_ram_bytes / 1048576.0, ht_bao3.build_sec);
    build_offline_H(&ht_bao4, 4, c_zero4);
    printf("[Offline] Bao-A2   (mc=4, c=0,0,0,0): %llu entries (%.2f MiB packed / %.2f MiB RAM) built in %.2f s\n\n",
           (unsigned long long)ht_bao4.n_entries, ht_bao4.packed_bytes / 1048576.0, ht_bao4.actual_ram_bytes / 1048576.0, ht_bao4.build_sec);
    fflush(stdout);

    /* 2. Initialize GPU contexts & upload read-only H tables to all GPUs */
    gpu_ctx_t gctx[2];
    for (int g = 0; g < n_gpus; g++) init_gpu_ctx(&gctx[g], g, &ht_pack4, &ht_bao3, &ht_bao4);

    /* 3. Pre-generate all N_KEYS deterministic run infos (exact match to CPU reference!) */
    gpu_key_info_t *all_keys = (gpu_key_info_t *)calloc((size_t)N_KEYS, sizeof(gpu_key_info_t));
    trial_result_t *res_pack = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    trial_result_t *res_bao1 = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    trial_result_t *res_bao2 = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    assert(all_keys && res_pack && res_bao1 && res_bao2);

    if (fixed_mode) {
        for (int fk = 0; fk < K_FIXED; fk++) {
            rng_t krng;
            rng_seed(&krng, run_seed + (uint64_t)(fk + 1) * 0x9e3779b97f4a7c15ULL);
            uint64_t f_mk64  = rng_next(&krng);
            uint64_t f_nonce = rng_next(&krng) & ((1ULL << 60) - 1ULL);
            /* Verify distinct fixed keys */
            for (int prev = 0; prev < fk; prev++)
                assert(all_keys[prev * R_STRUCTS].mk64 != f_mk64);
            uint8_t mk[16], rks[6][16], kh5[16], kh4[16];
            for (int i = 0; i < 16; i++) mk[i] = (uint8_t)((f_mk64 >> (4 * i)) & 0xF);
            sr_key_expand(mk, 5, rks);
            inv_mix_columns4(rks[5], kh5);
            inv_mix_columns4(rks[4], kh4);
            for (int r = 0; r < R_STRUCTS; r++) {
                int idx = fk * R_STRUCTS + r;
                all_keys[idx].mk64      = f_mk64;
                all_keys[idx].nonce60   = f_nonce;
                all_keys[idx].d_offset  = (uint64_t)r * (uint64_t)D_LARGE;
                all_keys[idx].key_id    = fk + 1;
                all_keys[idx].struct_id = r + 1;
                memcpy(all_keys[idx].rks, rks, sizeof(rks));
                all_keys[idx].true_kh5_0  = kh5[0];
                all_keys[idx].true_kh5_13 = kh5[13];
                all_keys[idx].true_kh5_10 = kh5[10];
                all_keys[idx].true_kh5_7  = kh5[7];
                all_keys[idx].true_kh4_0  = kh4[0];
                all_keys[idx].true_k3_0   = rks[3][0];
                all_keys[idx].pre_seed[0] = run_seed ^ 0xA1000000ULL ^ (uint64_t)idx;
                all_keys[idx].pre_seed[1] = run_seed ^ 0xB1000000ULL ^ (uint64_t)idx;
                all_keys[idx].pre_seed[2] = run_seed ^ 0xB2000000ULL ^ (uint64_t)idx;
            }
        }
    } else {
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < N_KEYS; k++) {
            rng_t krng;
            rng_seed(&krng, run_seed + (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ULL);
            uint64_t mk64 = rng_next(&krng);
            uint64_t nonce60 = rng_next(&krng) & ((1ULL << 60) - 1ULL);
            uint8_t mk[16], kh5[16], kh4[16];
            for (int i = 0; i < 16; i++) mk[i] = (uint8_t)((mk64 >> (4 * i)) & 0xF);
            all_keys[k].mk64      = mk64;
            all_keys[k].nonce60   = nonce60;
            all_keys[k].d_offset  = 0ULL;
            all_keys[k].key_id    = k + 1;
            all_keys[k].struct_id = 1;
            sr_key_expand(mk, 5, all_keys[k].rks);
            inv_mix_columns4(all_keys[k].rks[5], kh5);
            inv_mix_columns4(all_keys[k].rks[4], kh4);
            all_keys[k].true_kh5_0  = kh5[0];
            all_keys[k].true_kh5_13 = kh5[13];
            all_keys[k].true_kh5_10 = kh5[10];
            all_keys[k].true_kh5_7  = kh5[7];
            all_keys[k].true_kh4_0  = kh4[0];
            all_keys[k].true_k3_0   = all_keys[k].rks[3][0];
            all_keys[k].pre_seed[0] = run_seed ^ 0xA1000000ULL ^ (uint64_t)k;
            all_keys[k].pre_seed[1] = run_seed ^ 0xB1000000ULL ^ (uint64_t)k;
            all_keys[k].pre_seed[2] = run_seed ^ 0xB2000000ULL ^ (uint64_t)k;
        }
    }

    FILE *fcsv = fopen(csv_path, "w");
    assert(fcsv != NULL);
    fprintf(fcsv,
        "run_id,key_id,struct_id,mk_hex,"
        "p_raw,p_rec,p_ok,p_wrong,p_col,p_sec,p_sb,p_s1,p_hp,p_hs,p_kr,p_npost,p_fp36,p_fp40,p_fp44,p_fp48,p_npre,p_pre36,p_pre40,p_pre44,p_pre48,"
        "b1_raw,b1_rec,b1_ok,b1_wrong,b1_col,b1_sec,b1_sb,b1_s1,b1_hp,b1_hs,b1_kr,b1_npost,b1_fp36,b1_fp40,b1_fp44,b1_fp48,b1_fp52,b1_npre,b1_pre36,b1_pre40,b1_pre44,b1_pre48,b1_pre52,"
        "b2_raw,b2_rec,b2_ok,b2_wrong,b2_col,b2_sec,b2_sb,b2_s1,b2_hp,b2_hs,b2_kr,b2_npost,b2_fp36,b2_fp40,b2_fp44,b2_fp48,b2_npre,b2_pre36,b2_pre40,b2_pre44,b2_pre48\n");
    fflush(fcsv);

    /* Temporary batch buffers for CPU parallel KR across each checkpoint batch */
    gpu_key_stats_t *b_st[3];
    gpu_match_t     *b_ma[3];
    double          *b_sec[3];
    for (int m = 0; m < 3; m++) {
        b_st[m]  = (gpu_key_stats_t *)malloc(CHECKPOINT_BATCH * sizeof(gpu_key_stats_t));
        b_ma[m]  = (gpu_match_t *)malloc((size_t)CHECKPOINT_BATCH * MAX_MATCHES_PER_KEY * sizeof(gpu_match_t));
        b_sec[m] = (double *)malloc(CHECKPOINT_BATCH * sizeof(double));
        assert(b_st[m] && b_ma[m] && b_sec[m]);
    }

    /* 4. Execute all N_KEYS across both GPUs in checkpointed batches of CHECKPOINT_BATCH */
    double t_all = omp_get_wtime();
    for (int c_start = 0; c_start < N_KEYS; c_start += CHECKPOINT_BATCH) {
        int c_end = c_start + CHECKPOINT_BATCH;
        if (c_end > N_KEYS) c_end = N_KEYS;
        int c_cnt = c_end - c_start;

        /* Split this checkpoint batch evenly across n_gpus concurrently */
        #pragma omp parallel num_threads(n_gpus)
        {
            int g = omp_get_thread_num();
            gpu_ctx_t *ctx = &gctx[g];
            CUDA_CHECK(cudaSetDevice(ctx->dev_id));

            int g_lo = (c_cnt * g) / n_gpus;
            int g_hi = (c_cnt * (g + 1)) / n_gpus;

            for (int off = g_lo; off < g_hi; off += GPU_KEY_BATCH) {
                int kb = g_hi - off;
                if (kb > GPU_KEY_BATCH) kb = GPU_KEY_BATCH;

                memcpy(ctx->h_keys, &all_keys[c_start + off], (size_t)kb * sizeof(gpu_key_info_t));
                CUDA_CHECK(cudaMemcpy(ctx->d_keys, ctx->h_keys, (size_t)kb * sizeof(gpu_key_info_t), cudaMemcpyHostToDevice));
                for (int m = 0; m < 3; m++)
                    CUDA_CHECK(cudaMemset(ctx->d_st[m], 0, (size_t)kb * sizeof(gpu_key_stats_t)));

                /* Oracle encryption + post-hoc raw-hit audit */
                kernel_oracle_encrypt<<<dim3(D_LARGE / 256, kb), 256>>>(
                    ctx->d_keys, ctx->d_chat4, ctx->d_st[0], ctx->d_st[1], ctx->d_st[2]);
                CUDA_CHECK(cudaGetLastError());
                CUDA_CHECK(cudaDeviceSynchronize());

                /* Method 0: Packed (mc=4, 4096 dsets x 16 translates, 256 PRE/dset -> 2^20 PRE/key) */
                double tp0 = omp_get_wtime();
                kernel_online_attack<4, 16, 256, 0><<<dim3(D_SMALL, kb), 256>>>(
                    ctx->d_keys, ctx->d_chat4, ctx->gh_pack, ctx->d_st[0], ctx->d_matches[0]);
                CUDA_CHECK(cudaGetLastError());
                CUDA_CHECK(cudaDeviceSynchronize());
                double dt_pack = (omp_get_wtime() - tp0) / (double)kb;

                /* Method 1: Scaled-Bao A1 (mc=3, 4096 dsets x 1 translate, 64 PRE/dset -> 2^18 PRE/key) */
                double tb1 = omp_get_wtime();
                kernel_online_attack<3, 1, 64, 1><<<dim3(D_SMALL, kb), 256>>>(
                    ctx->d_keys, ctx->d_chat4, ctx->gh_bao1, ctx->d_st[1], ctx->d_matches[1]);
                CUDA_CHECK(cudaGetLastError());
                CUDA_CHECK(cudaDeviceSynchronize());
                double dt_bao1 = (omp_get_wtime() - tb1) / (double)kb;

                /* Method 2: Scaled-Bao A2 (mc=4, 65536 dsets x 1 translate, 16 PRE/dset -> 2^20 PRE/key) */
                double tb2 = omp_get_wtime();
                kernel_online_attack<4, 1, 16, 2><<<dim3(D_LARGE, kb), 256>>>(
                    ctx->d_keys, ctx->d_chat4, ctx->gh_bao2, ctx->d_st[2], ctx->d_matches[2]);
                CUDA_CHECK(cudaGetLastError());
                CUDA_CHECK(cudaDeviceSynchronize());
                double dt_bao2 = (omp_get_wtime() - tb2) / (double)kb;

                double dts[3] = { dt_pack, dt_bao1, dt_bao2 };
                for (int m = 0; m < 3; m++) {
                    CUDA_CHECK(cudaMemcpy(&b_st[m][off], ctx->d_st[m],
                                          (size_t)kb * sizeof(gpu_key_stats_t), cudaMemcpyDeviceToHost));
                    CUDA_CHECK(cudaMemcpy(&b_ma[m][(size_t)off * MAX_MATCHES_PER_KEY], ctx->d_matches[m],
                                          (size_t)kb * MAX_MATCHES_PER_KEY * sizeof(gpu_match_t), cudaMemcpyDeviceToHost));
                    for (int j = 0; j < kb; j++) b_sec[m][off + j] = dts[m];
                }
            }
        }

        /* Run exact CPU full 64-bit master-key recovery across all 48 threads for all matched entries */
        #pragma omp parallel for schedule(dynamic, 4)
        for (int i = 0; i < c_cnt; i++) {
            int k = c_start + i;
            process_matches_cpu(&all_keys[k], &b_st[0][i], &b_ma[0][(size_t)i * MAX_MATCHES_PER_KEY], b_sec[0][i], &res_pack[k]);
            process_matches_cpu(&all_keys[k], &b_st[1][i], &b_ma[1][(size_t)i * MAX_MATCHES_PER_KEY], b_sec[1][i], &res_bao1[k]);
            process_matches_cpu(&all_keys[k], &b_st[2][i], &b_ma[2][(size_t)i * MAX_MATCHES_PER_KEY], b_sec[2][i], &res_bao2[k]);
        }

        /* Flush completed checkpoint batch to per-key CSV */
        for (int k = c_start; k < c_end; k++) {
            const trial_result_t *p = &res_pack[k], *b1 = &res_bao1[k], *b2 = &res_bao2[k];
            fprintf(fcsv,
                "%d,%d,%d,%016llx,"
                "%d,%d,%d,%d,%d,%.5f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,"
                "%d,%d,%d,%d,%d,%.5f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,"
                "%d,%d,%d,%d,%d,%.5f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
                k + 1, all_keys[k].key_id, all_keys[k].struct_id, (unsigned long long)all_keys[k].mk64,
                p->raw_hit, p->record_read, p->full_key_ok, p->wrong_key_accepted, p->collision_bucket_hit,
                p->gpu_sec, (unsigned long long)p->online_sboxes, (unsigned long long)p->s1_ops,
                (unsigned long long)p->h_probes, (unsigned long long)p->h_chain_steps, (unsigned long long)p->kr_ops,
                (unsigned long long)p->n_comp_post, (unsigned long long)p->fp_post[0], (unsigned long long)p->fp_post[1],
                (unsigned long long)p->fp_post[2], (unsigned long long)p->fp_post[3],
                (unsigned long long)p->n_comp_pre, (unsigned long long)p->fp_pre[0], (unsigned long long)p->fp_pre[1],
                (unsigned long long)p->fp_pre[2], (unsigned long long)p->fp_pre[3],
                b1->raw_hit, b1->record_read, b1->full_key_ok, b1->wrong_key_accepted, b1->collision_bucket_hit,
                b1->gpu_sec, (unsigned long long)b1->online_sboxes, (unsigned long long)b1->s1_ops,
                (unsigned long long)b1->h_probes, (unsigned long long)b1->h_chain_steps, (unsigned long long)b1->kr_ops,
                (unsigned long long)b1->n_comp_post, (unsigned long long)b1->fp_post[0], (unsigned long long)b1->fp_post[1],
                (unsigned long long)b1->fp_post[2], (unsigned long long)b1->fp_post[3], (unsigned long long)b1->fp_post[4],
                (unsigned long long)b1->n_comp_pre, (unsigned long long)b1->fp_pre[0], (unsigned long long)b1->fp_pre[1],
                (unsigned long long)b1->fp_pre[2], (unsigned long long)b1->fp_pre[3], (unsigned long long)b1->fp_pre[4],
                b2->raw_hit, b2->record_read, b2->full_key_ok, b2->wrong_key_accepted, b2->collision_bucket_hit,
                b2->gpu_sec, (unsigned long long)b2->online_sboxes, (unsigned long long)b2->s1_ops,
                (unsigned long long)b2->h_probes, (unsigned long long)b2->h_chain_steps, (unsigned long long)b2->kr_ops,
                (unsigned long long)b2->n_comp_post, (unsigned long long)b2->fp_post[0], (unsigned long long)b2->fp_post[1],
                (unsigned long long)b2->fp_post[2], (unsigned long long)b2->fp_post[3],
                (unsigned long long)b2->n_comp_pre, (unsigned long long)b2->fp_pre[0], (unsigned long long)b2->fp_pre[1],
                (unsigned long long)b2->fp_pre[2], (unsigned long long)b2->fp_pre[3]);
        }
        fflush(fcsv);

        double elapsed = omp_get_wtime() - t_all;
        double rate = (double)c_end / elapsed;
        double eta_min = (double)(N_KEYS - c_end) / (rate * 60.0);
        printf("[Checkpoint] %6d / %d keys done | elapsed = %7.1f s | rate = %7.2f keys/s | ETA = %6.2f min\n",
               c_end, N_KEYS, elapsed, rate, eta_min);
        fflush(stdout);
    }
    fclose(fcsv);

    double total_sec = omp_get_wtime() - t_all;
    printf("\n====================================================================================================\n");
    printf("COMPLETED %d PAIRED KEYS IN %.2f s (%.2f min | %.2f keys/s across %d GPUs + 48 CPU threads)\n",
           N_KEYS, total_sec, total_sec / 60.0, (double)N_KEYS / total_sec, n_gpus);
    printf("====================================================================================================\n\n");

    if (fixed_mode && K_FIXED > 1) {
        report_fixed_key_breakdown(K_FIXED, R_STRUCTS, all_keys, res_pack, res_bao1, res_bao2);
    }

    report_paired_comparison("[A1] EQUAL DATA (D=2^16 CP, identical ciphertexts): Packed(mc=4, H=2^20) vs Scaled-Bao-A1(mc=3, H=2^24)",
                             N_KEYS, res_pack, &ht_pack4, res_bao1, &ht_bao3);
    report_paired_comparison("[A2] DATA SAVINGS (equal mc=4, H=2^20): Packed(D=2^16 CP) vs Scaled-Bao-A2(D=2^20 CP)",
                             N_KEYS, res_pack, &ht_pack4, res_bao2, &ht_bao4);

    report_fp_audit_method("Packed (mc=4, c=0,1,2,3, D=2^16, 16 translates)", N_KEYS, res_pack, &ht_pack4, 510001ULL);
    report_fp_audit_method("Scaled-Bao A1 (mc=3, c=0,0,0, D=2^16, 1 translate)", N_KEYS, res_bao1, &ht_bao3, 520001ULL);
    report_fp_audit_method("Scaled-Bao A2 (mc=4, c=0,0,0,0, D=2^20, 1 translate)", N_KEYS, res_bao2, &ht_bao4, 530001ULL);
    report_cross_post_fp(N_KEYS, res_pack, &ht_pack4, res_bao2, &ht_bao4);

    for (int m = 0; m < 3; m++) { free(b_st[m]); free(b_ma[m]); free(b_sec[m]); }
    for (int g = 0; g < n_gpus; g++) free_gpu_ctx(&gctx[g]);
    free(all_keys); free(res_pack); free(res_bao1); free(res_bao2);
    free_h_table(&ht_pack4); free_h_table(&ht_bao3); free_h_table(&ht_bao4);
    return 0;
}
