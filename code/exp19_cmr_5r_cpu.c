/*
 * Experiment 19-CMR (CPU Reference — Exact Cid-Murphy-Robshaw Small-AES SR(5, 4, 4, 4)):
 *   64-bit block, 64-bit key, GF(2^4) mod X^4+X+1 (0x13), unstarred last_mc=True,
 *   published CMR Sec. 2.2 S-box 6B542E7A9DFC3108 (0 fixed points, S(1)=B),
 *   standard CMR Sec. 2.3 cyclic AES RotWord key schedule (k1, k2, k3, k0).
 *
 * Modes:
 *   ./exp19_cmr_5r_cpu --dump-vectors
 *   ./exp19_cmr_5r_cpu [N_KEYS] [CSV_PATH] [SEED]
 *   ./exp19_cmr_5r_cpu --fixed-keys <K> <R> [CSV_PATH] [SEED]
 *
 * Compile: gcc -O3 -march=native -Wall -Wextra -Werror -fopenmp \
 *              code/exp19_cmr_5r_cpu.c -o code/exp19_cmr_5r_cpu -lm
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <omp.h>

#define MASTER_SEED       0xC351900050000ULL
#define PRE_MARGIN_PP     2.00
#define PRE_MARGIN_FRAC   0.02
#define BATCH_SIZE        1000
#define BOOTSTRAP_B       2000

/* ============================================================================
 * 1. Exact Cid-Murphy-Robshaw SR(5, 4, 4, 4) Specification (FSE 2005)
 * ============================================================================ */
static uint8_t GM4[16][16];
static uint8_t S4[16], IS4[16];
static const uint8_t RCON4[8] = {0x1, 0x2, 0x4, 0x8, 0x3, 0x6, 0xC, 0xB};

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

/* Black-box SR(5, 4, 4, 4) oracle (last_mc = 1) */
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

/* External auditor helper (NEVER called by attacker!): encrypt + capture true W^3[0] & payload20 */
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

/* Deterministic PRNG & 60-bit Bijection (guarantees 100% distinct chosen delta-sets!) */
typedef struct { uint64_t s[2]; } rng_t;
static inline uint64_t rng_next(rng_t *r) {
    uint64_t s1 = r->s[0], s0 = r->s[1];
    r->s[0] = s0; s1 ^= s1 << 23;
    r->s[1] = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
    return r->s[1] + s0;
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[0] = z ^ (z >> 31);
    z = seed + 0x3c6ef372fe94f82bULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[1] = z ^ (z >> 31);
}
static inline uint64_t mix64(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
    return k ^ (k >> 33);
}
static inline uint64_t perm60(uint64_t x) {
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
 * 2. Key-Independent Offline Table H (Collision-Preserving Contiguous CSR SoA!)
 *
 * Contiguous CSR storage (zero pointer chasing, smaller cache footprint):
 *   - offset[bkt] .. offset[bkt+1]-1 holds ALL entries whose low 36 sig bits hash to bkt.
 *   - sigs[p]     : (16 - mc) nibbles packed LSB-first (48 bits for mc=4, 52 bits for mc=3)
 *   - payloads[p] : 20-bit (X1_0[0], X2_0[0..3]) — touched ONLY on an actual full-width match!
 *   - ZERO entries ever dropped on hash or signature collisions!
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
    uint32_t *offset;     /* length nbuckets + 1 */
    uint64_t *sigs;       /* length n_entries */
    uint32_t *payloads;   /* length n_entries */
    uint64_t n_entries;
    uint64_t off_sboxes;
    double   build_sec;
    size_t   packed_bytes;
    size_t   actual_ram_bytes;
} h_table_t;

static void free_h_table(h_table_t *ht) {
    free(ht->offset); free(ht->sigs); free(ht->payloads);
    memset(ht, 0, sizeof(*ht));
}

static void build_offline_H(h_table_t *ht, int mc, const uint8_t c_tgt[4]) {
    double t0 = omp_get_wtime();
    memset(ht, 0, sizeof(*ht));
    ht->mc = mc;
    for (int i = 0; i < mc; i++) ht->c_tgt[i] = c_tgt[i];
    /* Use 2^21 buckets for mc=4 (load ~0.5, 8 MiB offset + 8 MiB sigs = 16 MiB hot!)
     * Use 2^24 buckets for mc=3 (load ~1.0, 64 MiB offset + 128 MiB sigs = 192 MiB hot!) */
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

/* ============================================================================
 * 3. Full 64-Bit Master-Key Recovery From a Single H Match (Zero Cheats!)
 *    Lossless 16-bit prefix filter on H_c (i=1..4) -> exact 60-bit dsig check!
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
 * 4. Complete Single-Thread Black-Box Attack Engine (1 Key per Thread -> 48x Parallel!)
 * ============================================================================ */
typedef struct {
    int      raw_hit;
    int      raw_hit_count;
    int      record_read;           /* exact 20-bit true payload20 physically read from H! */
    int      full_key_ok;           /* exact 64-bit master key verified via black-box encryption */
    int      wrong_key_accepted;    /* safety counter: MUST be 0! */
    int      collision_bucket_hit;  /* true record read from a bucket with >1 entries */
    uint64_t online_sboxes;
    uint64_t s1_ops;
    uint64_t h_probes;
    uint64_t h_chain_steps;
    uint64_t kr_ops;
    double   thread_sec;
    /* FP telemetry for b in {36, 40, 44, 48, 52} bits (slot 4 used only for mc=3) */
    uint64_t n_comp_post;
    uint64_t fp_post[5];
    uint64_t n_comp_pre;
    uint64_t fp_pre[5];
} trial_result_t;

static trial_result_t run_blackbox_attack_st(const h_table_t *ht, int n_dsets, int n_translates,
                                             int pre_per_dset,
                                             uint8_t (*dsets_pt)[16][16],
                                             uint8_t (*dsets_ct)[16][16],
                                             uint8_t (*dsets_chat)[16][16],
                                             uint8_t (*audit_w3)[16],
                                             uint32_t (*audit_p20)[16],
                                             const uint8_t true_mk[16],
                                             const uint8_t true_kh5[16],
                                             uint8_t true_kh4_0, uint8_t true_k3_0,
                                             uint64_t pre_seed) {
    double t0 = omp_get_wtime();
    trial_result_t res; memset(&res, 0, sizeof(res));
    const int mc = ht->mc;
    const uint64_t mask36 = (1ULL << 36) - 1ULL;
    const uint64_t mask40 = (1ULL << 40) - 1ULL;
    const uint64_t mask44 = (1ULL << 44) - 1ULL;
    const uint64_t mask48 = (1ULL << 48) - 1ULL;
    const uint64_t mask52 = (1ULL << 52) - 1ULL;
    const uint64_t full_mask = (mc == 4) ? mask48 : mask52;

    /* [A] External post-hoc raw-hit audit (reads audit_w3 only, zero interaction with attacker) */
    for (int d = 0; d < n_dsets; d++) {
        for (int x0 = 0; x0 < n_translates; x0++) {
            int ok = 1;
            for (int i = 0; i < mc; i++) {
                if (audit_w3[d][x0 ^ i] != ht->c_tgt[i]) { ok = 0; break; }
            }
            if (ok) { res.raw_hit = 1; res.raw_hit_count++; }
        }
    }

    /* [B] True Zero-Cheat Black-Box Online Phase + Pre-Selection FP Baseline */
    const int n_bkt = (mc == 4) ? 65536 : 4096;
    int16_t s1_head[65536];
    memset(s1_head, -1, (size_t)n_bkt * sizeof(int16_t));
    int16_t s1_next[4096];
    uint16_t used_bkt[4096];
    uint8_t sc_k3[16][4];
    for (int k3 = 0; k3 < 16; k3++)
        for (int i = 0; i < mc; i++) sc_k3[k3][i] = S4[ht->c_tgt[i] ^ k3];

    rng_t prng; rng_seed(&prng, pre_seed);
    uint64_t on_sb = 0, s1_ops = 0, h_probes = 0, h_steps = 0, kr_ops = 0;
    uint64_t n_post = 0, fp_post[5] = {0,0,0,0,0};
    uint64_t n_pre  = 0, fp_pre[5]  = {0,0,0,0,0};

    for (int d = 0; d < n_dsets; d++) {
        /* Precompute per-nibble inv-Sbox tables ONCE per delta-set */
        uint8_t e0[16][16], b13[16][16], d10[16][16], n7[16][16];
        for (int k = 0; k < 16; k++) {
            for (int x = 0; x < 16; x++) {
                e0[k][x]  = GM4[0xE][IS4[dsets_chat[d][x][0]  ^ k]];
                b13[k][x] = GM4[0xB][IS4[dsets_chat[d][x][13] ^ k]];
                d10[k][x] = GM4[0xD][IS4[dsets_chat[d][x][10] ^ k]];
                n7[k][x]  = GM4[0x9][IS4[dsets_chat[d][x][7]  ^ k]];
            }
        }
        on_sb += 4 * 16 * 16;

        /* Pre-selection FP baseline on this delta-set (uniform random wrong tuples BEFORE mc filter!) */
        for (int s = 0; s < pre_per_dset; s++) {
            uint64_t rv = rng_next(&prng);
            int x0      = (n_translates == 16) ? (int)(rv & 0xF) : 0;
            uint8_t k0  = (uint8_t)((rv >>  4) & 0xF);
            uint8_t k13 = (uint8_t)((rv >>  8) & 0xF);
            uint8_t k10 = (uint8_t)((rv >> 12) & 0xF);
            uint8_t k7  = (uint8_t)((rv >> 16) & 0xF);
            uint8_t kh4 = (uint8_t)((rv >> 20) & 0xF);
            uint8_t k3  = (uint8_t)((rv >> 24) & 0xF);
            if (k0 == true_kh5[0] && k13 == true_kh5[13] && k10 == true_kh5[10] &&
                k7 == true_kh5[7] && kh4 == true_kh4_0 && k3 == true_k3_0) continue;
            uint64_t sig = 0;
            for (int i = mc; i < 16; i++) {
                int idx = x0 ^ i;
                uint8_t z4 = (uint8_t)(e0[k0][idx] ^ b13[k13][idx] ^ d10[k10][idx] ^ n7[k7][idx] ^ kh4);
                uint8_t w3 = (uint8_t)(IS4[z4] ^ k3);
                sig |= ((uint64_t)w3) << (4 * (i - mc));
            }
            n_pre++;
            uint32_t bkt = (uint32_t)(mix64(sig & mask36) & ht->bucket_mask);
            uint32_t beg = ht->offset[bkt], end = ht->offset[bkt + 1];
            for (uint32_t p = beg; p < end; p++) {
                uint64_t diff = ht->sigs[p] ^ sig;
                if ((diff & mask36) == 0) {
                    fp_pre[0]++;
                    if ((diff & mask40) == 0) {
                        fp_pre[1]++;
                        if ((diff & mask44) == 0) {
                            fp_pre[2]++;
                            if ((diff & mask48) == 0) {
                                fp_pre[3]++;
                                if (mc == 3 && (diff & mask52) == 0) fp_pre[4]++;
                            }
                        }
                    }
                }
            }
        }

        /* Online attack across all translates x0 of this delta-set */
        for (int x0 = 0; x0 < n_translates; x0++) {
            int n_used = 0;
            uint8_t u01[256][16];
            for (int k0 = 0; k0 < 16; k0++) {
                for (int k13 = 0; k13 < 16; k13++) {
                    int ab = (k0 << 4) | k13;
                    for (int i = 0; i < 16; i++)
                        u01[ab][i] = (uint8_t)(e0[k0][x0 ^ i] ^ b13[k13][x0 ^ i]);
                }
            }
            for (int ab = 0; ab < 256; ab++) {
                uint8_t a0 = u01[ab][0], a1 = u01[ab][1], a2 = u01[ab][2], a3 = (mc == 4) ? u01[ab][3] : 0;
                for (int k3 = 0; k3 < 16; k3++) {
                    int id = (ab << 4) | k3;
                    uint16_t key = (uint16_t)(
                        ((uint16_t)(a0 ^ sc_k3[k3][0])) |
                        ((uint16_t)(a1 ^ sc_k3[k3][1]) << 4) |
                        ((uint16_t)(a2 ^ sc_k3[k3][2]) << 8));
                    if (mc == 4) key |= (uint16_t)((uint16_t)(a3 ^ sc_k3[k3][3]) << 12);
                    if (s1_head[key] == -1) used_bkt[n_used++] = key;
                    s1_next[id] = s1_head[key];
                    s1_head[key] = (int16_t)id;
                }
            }
            s1_ops += 4096;

            for (int k10 = 0; k10 < 16; k10++) {
                for (int k7 = 0; k7 < 16; k7++) {
                    uint8_t v23[16];
                    for (int i = 0; i < 16; i++)
                        v23[i] = (uint8_t)(d10[k10][x0 ^ i] ^ n7[k7][x0 ^ i]);
                    uint8_t v0 = v23[0], v1 = v23[1], v2 = v23[2], v3 = (mc == 4) ? v23[3] : 0;
                    for (int kh4 = 0; kh4 < 16; kh4++) {
                        uint16_t pkey = (uint16_t)(
                            ((uint16_t)(v0 ^ kh4)) |
                            ((uint16_t)(v1 ^ kh4) << 4) |
                            ((uint16_t)(v2 ^ kh4) << 8));
                        if (mc == 4) pkey |= (uint16_t)((uint16_t)(v3 ^ kh4) << 12);
                        s1_ops++;
                        for (int16_t id = s1_head[pkey]; id != -1; id = s1_next[id]) {
                            int ab = id >> 4;
                            uint8_t k0  = (uint8_t)(ab >> 4);
                            uint8_t k13 = (uint8_t)(ab & 0xF);
                            uint8_t k3  = (uint8_t)(id & 0xF);

                            uint64_t sig = 0;
                            for (int i = mc; i < 16; i++) {
                                uint8_t z4 = (uint8_t)(u01[ab][i] ^ v23[i] ^ kh4);
                                uint8_t w3 = (uint8_t)(IS4[z4] ^ k3);
                                sig |= ((uint64_t)w3) << (4 * (i - mc));
                            }
                            on_sb += (uint64_t)(16 - mc);
                            h_probes++;

                            int is_true_key = (k0 == true_kh5[0] && k13 == true_kh5[13] &&
                                               k10 == true_kh5[10] && k7 == true_kh5[7] &&
                                               kh4 == true_kh4_0 && k3 == true_k3_0);
                            if (!is_true_key) n_post++;

                            /* Collision-preserving full CSR bucket scan (NO early break!) */
                            uint32_t bkt = (uint32_t)(mix64(sig & mask36) & ht->bucket_mask);
                            uint32_t beg = ht->offset[bkt], end = ht->offset[bkt + 1];
                            h_steps += (uint64_t)(end - beg);
                            for (uint32_t p = beg; p < end; p++) {
                                uint64_t diff = ht->sigs[p] ^ sig;
                                if (!is_true_key && (diff & mask36) == 0) {
                                    fp_post[0]++;
                                    if ((diff & mask40) == 0) {
                                        fp_post[1]++;
                                        if ((diff & mask44) == 0) {
                                            fp_post[2]++;
                                            if ((diff & mask48) == 0) {
                                                fp_post[3]++;
                                                if (mc == 3 && (diff & mask52) == 0) fp_post[4]++;
                                            }
                                        }
                                    }
                                }
                                if ((diff & full_mask) == 0) {
                                    if (is_true_key && ht->payloads[p] == audit_p20[d][x0]) {
                                        res.record_read = 1;
                                        if ((end - beg) > 1) res.collision_bucket_hit = 1;
                                    }
                                    uint8_t chat_ord[16][16];
                                    for (int i = 0; i < 16; i++)
                                        memcpy(chat_ord[i], dsets_chat[d][x0 ^ i], 16);
                                    uint8_t kh5_d0[4] = { k0, k13, k10, k7 };
                                    uint8_t cand_mk[16];
                                    uint64_t l_kr = 0;
                                    int ok = recover_full_64bit_key_from_match(
                                        dsets_pt[d][x0], dsets_ct[d][x0],
                                        dsets_pt[d][x0 ^ 1], dsets_ct[d][x0 ^ 1],
                                        chat_ord, kh5_d0, ht->payloads[p],
                                        cand_mk, &l_kr);
                                    kr_ops += l_kr;
                                    if (ok) {
                                        if (memcmp(cand_mk, true_mk, 16) == 0) res.full_key_ok = 1;
                                        else res.wrong_key_accepted++;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for (int u = 0; u < n_used; u++) s1_head[used_bkt[u]] = -1;
        }
    }

    res.online_sboxes = on_sb;
    res.s1_ops        = s1_ops;
    res.h_probes      = h_probes;
    res.h_chain_steps = h_steps;
    res.kr_ops        = kr_ops;
    res.n_comp_post   = n_post;
    res.n_comp_pre    = n_pre;
    for (int i = 0; i < 5; i++) {
        res.fp_post[i] = fp_post[i];
        res.fp_pre[i]  = fp_pre[i];
    }
    res.thread_sec = omp_get_wtime() - t0;
    return res;
}

/* ============================================================================
 * 5. Statistical Analysis: Paired TOST, McNemar, Wilson CIs, Cluster Bootstrap
 * ============================================================================ */
static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : (da > db) ? 1 : 0;
}

static double normal_sf(double z) {
    /* Upper-tail survival probability P(Z >= z) for standard normal */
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
        for (int b = 0; b < BOOTSTRAP_B; b++) {
            if (b_ratio_ok[b]) b_ratio[n_ratio_valid++] = b_ratio_all[b];
        }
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
        hsP += resP[k].h_chain_steps; krP += resP[k].kr_ops; secP += resP[k].thread_sec;
        sbB += resBao[k].online_sboxes; s1B += resBao[k].s1_ops; hpB += resBao[k].h_probes;
        hsB += resBao[k].h_chain_steps; krB += resBao[k].kr_ops; secB += resBao[k].thread_sec;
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
    printf("                Online/key    : %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.3f th-s/key\n",
           (double)sbP / N, (double)s1P / N, (double)hpP / N, (double)hsP / N, (double)krP / N, secP / N);
    if (okP > 0)
        printf("                Online/SUCCESS: %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.3f th-s/ok\n",
               (double)sbP / okP, (double)s1P / okP, (double)hpP / okP, (double)hsP / okP, (double)krP / okP, secP / okP);
    printf("    Scaled-Bao: Offline H = %llu entries (%.2f MiB packed / %.2f MiB RAM, build %.2f s)\n",
           (unsigned long long)htBao->n_entries, htBao->packed_bytes / 1048576.0, htBao->actual_ram_bytes / 1048576.0, htBao->build_sec);
    printf("                Online/key    : %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.3f th-s/key\n",
           (double)sbB / N, (double)s1B / N, (double)hpB / N, (double)hsB / N, (double)krB / N, secB / N);
    if (okB > 0)
        printf("                Online/SUCCESS: %.4e SB | %.4e S1 | %.4e H-prb (%.4e stp) | %.4e KR | %.3f th-s/ok\n",
               (double)sbB / okB, (double)s1B / okB, (double)hpB / okB, (double)hsB / okB, (double)krB / okB, secB / okB);
    printf("\n");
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
    const char *csv_path = "exp19_cmr_5r_cpu_perrun.csv";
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
    assert(N_KEYS >= 1 && N_KEYS <= 200000);

    int n_threads = omp_get_max_threads();
    printf("====================================================================================================\n");
    printf("EXPERIMENT 19-CMR (CPU REFERENCE): EXACT CMR SMALL-AES SR(5, 4, 4, 4) [S-box 6B542E7A9DFC3108]\n");
    if (fixed_mode) {
        printf("  MODE = FIXED-KEYS (K=%d keys x R=%d disjoint structures = %d runs) | RUN_SEED = 0x%016llx | THREADS = %d\n",
               K_FIXED, R_STRUCTS, N_KEYS, (unsigned long long)run_seed, n_threads);
    } else {
        printf("  MODE = RANDOM-KEYS (N=%d paired keys) | RUN_SEED = 0x%016llx | MARGIN = +/-%.2f pp | THREADS = %d\n",
               N_KEYS, (unsigned long long)run_seed, PRE_MARGIN_PP, n_threads);
    }
    printf("  Cipher spec: GF(2^4)/(X^4+X+1), CMR S-box 6B542E7A9DFC3108 (0 fixed pts), cyclic RotWord, last_mc=True\n");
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

    /* 2. Pre-allocate per-thread scratch ciphertext buffers (~52 MiB/thread -> ~2.5 GiB across 48 threads) */
    const int D_SMALL = 4096;
    const int D_LARGE = 65536;
    uint8_t  (**t_pt)  [16][16] = malloc((size_t)n_threads * sizeof(*t_pt));
    uint8_t  (**t_ct)  [16][16] = malloc((size_t)n_threads * sizeof(*t_ct));
    uint8_t  (**t_chat)[16][16] = malloc((size_t)n_threads * sizeof(*t_chat));
    uint8_t  (**t_aw3) [16]     = malloc((size_t)n_threads * sizeof(*t_aw3));
    uint32_t (**t_ap20)[16]     = malloc((size_t)n_threads * sizeof(*t_ap20));
    assert(t_pt && t_ct && t_chat && t_aw3 && t_ap20);
    for (int t = 0; t < n_threads; t++) {
        t_pt[t]   = malloc((size_t)D_LARGE * sizeof(*t_pt[t]));
        t_ct[t]   = malloc((size_t)D_LARGE * sizeof(*t_ct[t]));
        t_chat[t] = malloc((size_t)D_LARGE * sizeof(*t_chat[t]));
        t_aw3[t]  = malloc((size_t)D_LARGE * sizeof(*t_aw3[t]));
        t_ap20[t] = malloc((size_t)D_LARGE * sizeof(*t_ap20[t]));
        assert(t_pt[t] && t_ct[t] && t_chat[t] && t_aw3[t] && t_ap20[t]);
    }

    trial_result_t *res_pack = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    trial_result_t *res_bao1 = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    trial_result_t *res_bao2 = (trial_result_t *)calloc((size_t)N_KEYS, sizeof(trial_result_t));
    uint64_t       *mk_hex   = (uint64_t *)calloc((size_t)N_KEYS, sizeof(uint64_t));
    int            *key_ids  = (int *)calloc((size_t)N_KEYS, sizeof(int));
    int            *str_ids  = (int *)calloc((size_t)N_KEYS, sizeof(int));
    uint64_t       *nonces60 = (uint64_t *)calloc((size_t)N_KEYS, sizeof(uint64_t));
    uint64_t       *d_offs   = (uint64_t *)calloc((size_t)N_KEYS, sizeof(uint64_t));
    assert(res_pack && res_bao1 && res_bao2 && mk_hex && key_ids && str_ids && nonces60 && d_offs);

    if (fixed_mode) {
        for (int fk = 0; fk < K_FIXED; fk++) {
            rng_t krng;
            rng_seed(&krng, run_seed + (uint64_t)(fk + 1) * 0x9e3779b97f4a7c15ULL);
            uint64_t f_mk64 = rng_next(&krng);
            uint64_t f_nonce = rng_next(&krng) & ((1ULL << 60) - 1ULL);
            for (int r = 0; r < R_STRUCTS; r++) {
                int idx = fk * R_STRUCTS + r;
                mk_hex[idx]   = f_mk64;
                key_ids[idx]  = fk + 1;
                str_ids[idx]  = r + 1;
                nonces60[idx] = f_nonce;
                d_offs[idx]   = (uint64_t)r * (uint64_t)D_LARGE;
            }
        }
    } else {
        for (int k = 0; k < N_KEYS; k++) {
            rng_t krng;
            rng_seed(&krng, run_seed + (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ULL);
            mk_hex[k]   = rng_next(&krng);
            key_ids[k]  = k + 1;
            str_ids[k]  = 1;
            nonces60[k] = rng_next(&krng) & ((1ULL << 60) - 1ULL);
            d_offs[k]   = 0ULL;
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

    /* 3. Execute all N_KEYS in checkpointed batches of BATCH_SIZE (48x key-level parallelism!) */
    double t_all = omp_get_wtime();
    for (int b_start = 0; b_start < N_KEYS; b_start += BATCH_SIZE) {
        int b_end = b_start + BATCH_SIZE;
        if (b_end > N_KEYS) b_end = N_KEYS;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int k = b_start; k < b_end; k++) {
            int tid = omp_get_thread_num();
            uint8_t  (*d_pt)  [16][16] = t_pt[tid];
            uint8_t  (*d_ct)  [16][16] = t_ct[tid];
            uint8_t  (*d_chat)[16][16] = t_chat[tid];
            uint8_t  (*d_aw3) [16]     = t_aw3[tid];
            uint32_t (*d_ap20)[16]     = t_ap20[tid];

            uint64_t mk64 = mk_hex[k];
            uint8_t mk[16], rks[6][16], kh5[16], kh4[16];
            for (int i = 0; i < 16; i++) mk[i] = (uint8_t)((mk64 >> (4 * i)) & 0xF);
            sr_key_expand(mk, 5, rks);
            inv_mix_columns4(rks[5], kh5);
            inv_mix_columns4(rks[4], kh4);

            /* Query black-box oracle on 2^16 STRICTLY DISTINCT random delta-sets via 60-bit bijection! */
            uint64_t nonce60 = nonces60[k];
            uint64_t d_off   = d_offs[k];
            for (int d = 0; d < D_LARGE; d++) {
                uint64_t b60 = perm60((d_off + (uint64_t)d) ^ nonce60);
                uint8_t base[16];
                base[0] = 0;
                for (int i = 1; i < 16; i++) base[i] = (uint8_t)((b60 >> (4 * (i - 1))) & 0xF);
                for (int x = 0; x < 16; x++) {
                    d_pt[d][x][0] = (uint8_t)x;
                    for (int i = 1; i < 16; i++) d_pt[d][x][i] = base[i];
                    oracle_encrypt_and_audit(d_pt[d][x], rks, d_ct[d][x], &d_aw3[d][x], &d_ap20[d][x]);
                    inv_mix_columns4(d_ct[d][x], d_chat[d][x]);
                }
            }

            /* 1) Packed: D=2^16 (4096 dsets x 16 translates), 256 PRE/dset -> 2^20 PRE/run */
            res_pack[k] = run_blackbox_attack_st(&ht_pack4, D_SMALL, 16, 256,
                                                 d_pt, d_ct, d_chat, d_aw3, d_ap20,
                                                 mk, kh5, kh4[0], rks[3][0],
                                                 run_seed ^ 0xA1000000ULL ^ (uint64_t)k);
            /* 2) Scaled-Bao A1: EXACT SAME D=2^16 (4096 dsets x 1 translate), 64 PRE/dset -> 2^18 PRE/run */
            res_bao1[k] = run_blackbox_attack_st(&ht_bao3, D_SMALL, 1, 64,
                                                 d_pt, d_ct, d_chat, d_aw3, d_ap20,
                                                 mk, kh5, kh4[0], rks[3][0],
                                                 run_seed ^ 0xB1000000ULL ^ (uint64_t)k);
            /* 3) Scaled-Bao A2: D=2^20 (65536 dsets x 1 translate), 16 PRE/dset -> 2^20 PRE/run */
            res_bao2[k] = run_blackbox_attack_st(&ht_bao4, D_LARGE, 1, 16,
                                                 d_pt, d_ct, d_chat, d_aw3, d_ap20,
                                                 mk, kh5, kh4[0], rks[3][0],
                                                 run_seed ^ 0xB2000000ULL ^ (uint64_t)k);
        }

        /* Flush completed batch to per-run CSV checkpoint */
        for (int k = b_start; k < b_end; k++) {
            const trial_result_t *p = &res_pack[k], *b1 = &res_bao1[k], *b2 = &res_bao2[k];
            fprintf(fcsv,
                "%d,%d,%d,%016llx,"
                "%d,%d,%d,%d,%d,%.4f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,"
                "%d,%d,%d,%d,%d,%.4f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,"
                "%d,%d,%d,%d,%d,%.4f,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
                k + 1, key_ids[k], str_ids[k], (unsigned long long)mk_hex[k],
                p->raw_hit, p->record_read, p->full_key_ok, p->wrong_key_accepted, p->collision_bucket_hit,
                p->thread_sec, (unsigned long long)p->online_sboxes, (unsigned long long)p->s1_ops,
                (unsigned long long)p->h_probes, (unsigned long long)p->h_chain_steps, (unsigned long long)p->kr_ops,
                (unsigned long long)p->n_comp_post, (unsigned long long)p->fp_post[0], (unsigned long long)p->fp_post[1],
                (unsigned long long)p->fp_post[2], (unsigned long long)p->fp_post[3],
                (unsigned long long)p->n_comp_pre, (unsigned long long)p->fp_pre[0], (unsigned long long)p->fp_pre[1],
                (unsigned long long)p->fp_pre[2], (unsigned long long)p->fp_pre[3],
                b1->raw_hit, b1->record_read, b1->full_key_ok, b1->wrong_key_accepted, b1->collision_bucket_hit,
                b1->thread_sec, (unsigned long long)b1->online_sboxes, (unsigned long long)b1->s1_ops,
                (unsigned long long)b1->h_probes, (unsigned long long)b1->h_chain_steps, (unsigned long long)b1->kr_ops,
                (unsigned long long)b1->n_comp_post, (unsigned long long)b1->fp_post[0], (unsigned long long)b1->fp_post[1],
                (unsigned long long)b1->fp_post[2], (unsigned long long)b1->fp_post[3], (unsigned long long)b1->fp_post[4],
                (unsigned long long)b1->n_comp_pre, (unsigned long long)b1->fp_pre[0], (unsigned long long)b1->fp_pre[1],
                (unsigned long long)b1->fp_pre[2], (unsigned long long)b1->fp_pre[3], (unsigned long long)b1->fp_pre[4],
                b2->raw_hit, b2->record_read, b2->full_key_ok, b2->wrong_key_accepted, b2->collision_bucket_hit,
                b2->thread_sec, (unsigned long long)b2->online_sboxes, (unsigned long long)b2->s1_ops,
                (unsigned long long)b2->h_probes, (unsigned long long)b2->h_chain_steps, (unsigned long long)b2->kr_ops,
                (unsigned long long)b2->n_comp_post, (unsigned long long)b2->fp_post[0], (unsigned long long)b2->fp_post[1],
                (unsigned long long)b2->fp_post[2], (unsigned long long)b2->fp_post[3],
                (unsigned long long)b2->n_comp_pre, (unsigned long long)b2->fp_pre[0], (unsigned long long)b2->fp_pre[1],
                (unsigned long long)b2->fp_pre[2], (unsigned long long)b2->fp_pre[3]);
        }
        fflush(fcsv);

        double elapsed = omp_get_wtime() - t_all;
        double rate = (double)b_end / elapsed;
        double eta_min = (double)(N_KEYS - b_end) / (rate * 60.0);
        printf("[Checkpoint] %6d / %d keys done | elapsed = %7.1f s | rate = %6.2f keys/s | ETA = %6.1f min\n",
               b_end, N_KEYS, elapsed, rate, eta_min);
        fflush(stdout);
    }
    fclose(fcsv);

    double total_sec = omp_get_wtime() - t_all;
    printf("\n====================================================================================================\n");
    printf("COMPLETED %d PAIRED KEYS IN %.2f s (%.2f min | %.2f keys/s aggregate across %d threads)\n",
           N_KEYS, total_sec, total_sec / 60.0, (double)N_KEYS / total_sec, n_threads);
    printf("====================================================================================================\n\n");

    report_paired_comparison("[A1] EQUAL DATA (D=2^16 CP, identical ciphertexts): Packed(mc=4, H=2^20) vs Scaled-Bao-A1(mc=3, H=2^24)",
                             N_KEYS, res_pack, &ht_pack4, res_bao1, &ht_bao3);
    report_paired_comparison("[A2] DATA SAVINGS (equal mc=4, H=2^20): Packed(D=2^16 CP) vs Scaled-Bao-A2(D=2^20 CP)",
                             N_KEYS, res_pack, &ht_pack4, res_bao2, &ht_bao4);

    report_fp_audit_method("Packed (mc=4, c=0,1,2,3, D=2^16, 16 translates)", N_KEYS, res_pack, &ht_pack4, 510001ULL);
    report_fp_audit_method("Scaled-Bao A1 (mc=3, c=0,0,0, D=2^16, 1 translate)", N_KEYS, res_bao1, &ht_bao3, 520001ULL);
    report_fp_audit_method("Scaled-Bao A2 (mc=4, c=0,0,0,0, D=2^20, 1 translate)", N_KEYS, res_bao2, &ht_bao4, 530001ULL);
    report_cross_post_fp(N_KEYS, res_pack, &ht_pack4, res_bao2, &ht_bao4);

    for (int t = 0; t < n_threads; t++) {
        free(t_pt[t]); free(t_ct[t]); free(t_chat[t]); free(t_aw3[t]); free(t_ap20[t]);
    }
    free(t_pt); free(t_ct); free(t_chat); free(t_aw3); free(t_ap20);
    free(res_pack); free(res_bao1); free(res_bao2); free(mk_hex);
    free(key_ids); free(str_ids); free(nonces60); free(d_offs);
    free_h_table(&ht_pack4); free_h_table(&ht_bao3); free_h_table(&ht_bao4);
    return 0;
}
