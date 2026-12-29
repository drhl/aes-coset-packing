/*
 * Verbatim Reduced-Domain Verification of Algorithms 1 and 2 (7-Round AES-128, +MC)
 *
 * Strictly portable C (no ISA intrinsics). Executes Algorithms 1 and 2 verbatim under
 * the +MC final-round convention and exact Y^2[12]-indexed reference-anchored delta-sets:
 *   - Online guesses (K_0[12,1,6,11], K_1[12]) and indexes F = {T_x} by
 *     x = Y^2[12] = S(W^1[12] ^ K_1[12]), forming P_a = (T_{a^i})_{i=0}^{31}.
 *   - Algorithm 1 (Offline): outer slice of X^3_0[12..15] using exact
 *     Delta X^3_i[12..15] = (2i, i, i, 3i)^T (no x0_g offline loop), three independent
 *     branches L_A, L_B, L_C, direct 36-bit early join J_C = (C_1..C_4, low4(C_5))
 *     preserving all bucket collisions, writing 27-byte suffixes (Delta z_5..Delta z_31)
 *     into table H.
 *   - Algorithm 2 (Online): strictly black-box ciphertexts C = E_K(P); nested outer
 *     Khat_7 / inner Khat_6 loops in Online1 and Online2 (neither Khat_6[9] nor Khat_6[12]
 *     pinned); enforces BOTH Eq. (10) key-schedule invariants k = k' and ell = ell';
 *     enforces Line 9 early low4(Delta z_5) = 0 filter BEFORE decrypting i = 6..31;
 *     probes H; completes Khat_7, computes K_7 = MC(Khat_7), inverts the full 128-bit
 *     AES-128 key schedule to K_0, checks consistency with guessed round-key bytes, and
 *     verifies K_0 via black-box trial encryption on two known (P, C) pairs.
 *
 * Compile:
 *   gcc -O3 -Wall -Wextra -Werror -fopenmp verify_alg1_alg2_verbatim.c -o verify_alg1_alg2_verbatim
 * Run:
 *   ./verify_alg1_alg2_verbatim
 */

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <omp.h>

/* ============================================================================
 * 1. Portable AES-128 (+MC) Primitives & Full Key-Schedule Inversion
 * ============================================================================ */
static uint8_t GM[256][256];
static uint8_t SBOX[256], ISBOX[256];
static const uint8_t RCON[10] = {
    0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80, 0x1b, 0x36
};

static void init_aes_tables(void) {
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t p = 0, aa = (uint8_t)a, bb = (uint8_t)b;
            for (int k = 0; k < 8; k++) {
                if (bb & 1) p ^= aa;
                uint8_t hi = aa & 0x80;
                aa = (uint8_t)(aa << 1);
                if (hi) aa ^= 0x1b;
                bb >>= 1;
            }
            GM[a][b] = p;
        }
    }
    uint8_t inv[256];
    inv[0] = 0;
    for (int a = 1; a < 256; a++) {
        for (int b = 1; b < 256; b++) {
            if (GM[a][b] == 1) { inv[a] = (uint8_t)b; break; }
        }
    }
    for (int x = 0; x < 256; x++) {
        uint8_t b = inv[x];
        uint8_t r = (uint8_t)(b ^ ((b << 1) | (b >> 7)) ^ ((b << 2) | (b >> 6))
                              ^ ((b << 3) | (b >> 5)) ^ ((b << 4) | (b >> 4)) ^ 0x63);
        SBOX[x] = r;
        ISBOX[r] = (uint8_t)x;
    }
}

static void shift_rows(const uint8_t in[16], uint8_t out[16]) {
    out[0]  = in[0];  out[1]  = in[5];  out[2]  = in[10]; out[3]  = in[15];
    out[4]  = in[4];  out[5]  = in[9];  out[6]  = in[14]; out[7]  = in[3];
    out[8]  = in[8];  out[9]  = in[13]; out[10] = in[2];  out[11] = in[7];
    out[12] = in[12]; out[13] = in[1];  out[14] = in[6];  out[15] = in[11];
}

static void mix_columns(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0 = in[4*c], a1 = in[4*c+1], a2 = in[4*c+2], a3 = in[4*c+3];
        out[4*c+0] = (uint8_t)(GM[2][a0] ^ GM[3][a1] ^ a2 ^ a3);
        out[4*c+1] = (uint8_t)(a0 ^ GM[2][a1] ^ GM[3][a2] ^ a3);
        out[4*c+2] = (uint8_t)(a0 ^ a1 ^ GM[2][a2] ^ GM[3][a3]);
        out[4*c+3] = (uint8_t)(GM[3][a0] ^ a1 ^ a2 ^ GM[2][a3]);
    }
}

static void inv_mix_columns(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0 = in[4*c], a1 = in[4*c+1], a2 = in[4*c+2], a3 = in[4*c+3];
        out[4*c+0] = (uint8_t)(GM[0x0e][a0] ^ GM[0x0b][a1] ^ GM[0x0d][a2] ^ GM[0x09][a3]);
        out[4*c+1] = (uint8_t)(GM[0x09][a0] ^ GM[0x0e][a1] ^ GM[0x0b][a2] ^ GM[0x0d][a3]);
        out[4*c+2] = (uint8_t)(GM[0x0d][a0] ^ GM[0x09][a1] ^ GM[0x0e][a2] ^ GM[0x0b][a3]);
        out[4*c+3] = (uint8_t)(GM[0x0b][a0] ^ GM[0x0d][a1] ^ GM[0x09][a2] ^ GM[0x0e][a3]);
    }
}

static void aes128_key_expand(const uint8_t mk[16], uint8_t rks[8][16]) {
    uint8_t W[32][4];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) W[i][j] = mk[4*i + j];
    for (int i = 4; i < 32; i++) {
        uint8_t t[4];
        memcpy(t, W[i-1], 4);
        if (i % 4 == 0) {
            uint8_t t0 = t[0];
            t[0] = (uint8_t)(SBOX[t[1]] ^ RCON[i/4 - 1]);
            t[1] = SBOX[t[2]];
            t[2] = SBOX[t[3]];
            t[3] = SBOX[t0];
        }
        for (int j = 0; j < 4; j++) W[i][j] = (uint8_t)(W[i-4][j] ^ t[j]);
    }
    for (int r = 0; r < 8; r++)
        for (int c = 0; c < 4; c++)
            for (int row = 0; row < 4; row++) rks[r][4*c + row] = W[4*r + c][row];
}

static void aes128_invert_from_k7(const uint8_t k7[16], uint8_t rks_out[8][16]) {
    uint8_t W[32][4];
    for (int c = 0; c < 4; c++)
        for (int row = 0; row < 4; row++) W[28 + c][row] = k7[4*c + row];
    for (int i = 31; i >= 4; i--) {
        uint8_t t[4];
        memcpy(t, W[i-1], 4);
        if (i % 4 == 0) {
            uint8_t t0 = t[0];
            t[0] = (uint8_t)(SBOX[t[1]] ^ RCON[i/4 - 1]);
            t[1] = SBOX[t[2]];
            t[2] = SBOX[t[3]];
            t[3] = SBOX[t0];
        }
        for (int j = 0; j < 4; j++) W[i-4][j] = (uint8_t)(W[i][j] ^ t[j]);
    }
    for (int r = 0; r < 8; r++)
        for (int c = 0; c < 4; c++)
            for (int row = 0; row < 4; row++) rks_out[r][4*c + row] = W[4*r + c][row];
}

/* Black-box 7-round AES-128 (+MC) encryption oracle */
static void aes7_encrypt_mc(const uint8_t pt[16], const uint8_t rks[8][16], uint8_t ct[16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    for (int r = 1; r <= 7; r++) {
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        mix_columns(z, w);
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
    }
    memcpy(ct, st, 16);
}

/* External setup/audit trace helper (NEVER called by Online) */
static void aes7_trace_mc(const uint8_t pt[16], const uint8_t rks[8][16],
                          uint8_t X_out[8][16], uint8_t W_out[8][16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = (uint8_t)(pt[b] ^ rks[0][b]);
    for (int r = 1; r <= 7; r++) {
        memcpy(X_out[r], st, 16);
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        mix_columns(z, w);
        memcpy(W_out[r], w, 16);
        for (int b = 0; b < 16; b++) st[b] = (uint8_t)(w[b] ^ rks[r][b]);
    }
}

static inline void fwd_diag_to_col(const uint8_t in[4], uint8_t out[4]) {
    uint8_t a0 = SBOX[in[0]], a1 = SBOX[in[1]], a2 = SBOX[in[2]], a3 = SBOX[in[3]];
    out[0] = (uint8_t)(GM[2][a0] ^ GM[3][a1] ^ a2 ^ a3);
    out[1] = (uint8_t)(a0 ^ GM[2][a1] ^ GM[3][a2] ^ a3);
    out[2] = (uint8_t)(a0 ^ a1 ^ GM[2][a2] ^ GM[3][a3]);
    out[3] = (uint8_t)(GM[3][a0] ^ a1 ^ a2 ^ GM[2][a3]);
}

static void invert_r1_col3(const uint8_t w1_c3[4], const uint8_t k0_d3[4], uint8_t p_d3[4]) {
    uint8_t z[4];
    z[0] = (uint8_t)(GM[0x0e][w1_c3[0]] ^ GM[0x0b][w1_c3[1]] ^ GM[0x0d][w1_c3[2]] ^ GM[0x09][w1_c3[3]]);
    z[1] = (uint8_t)(GM[0x09][w1_c3[0]] ^ GM[0x0e][w1_c3[1]] ^ GM[0x0b][w1_c3[2]] ^ GM[0x0d][w1_c3[3]]);
    z[2] = (uint8_t)(GM[0x0d][w1_c3[0]] ^ GM[0x09][w1_c3[1]] ^ GM[0x0e][w1_c3[2]] ^ GM[0x0b][w1_c3[3]]);
    z[3] = (uint8_t)(GM[0x0b][w1_c3[0]] ^ GM[0x0d][w1_c3[1]] ^ GM[0x09][w1_c3[2]] ^ GM[0x0e][w1_c3[3]]);
    for (int j = 0; j < 4; j++) p_d3[j] = (uint8_t)(ISBOX[z[j]] ^ k0_d3[j]);
}

/* ============================================================================
 * 2. PRNG and Hashing Helpers
 * ============================================================================ */
typedef struct { uint64_t s[2]; } rng_t;
static inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t s0 = r->s[0], s1 = r->s[1], res = s0 + s1;
    s1 ^= s0;
    r->s[0] = rotl64(s0, 55) ^ s1 ^ (s1 << 14);
    r->s[1] = rotl64(s1, 36);
    return res;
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
static void rng_bytes(rng_t *r, uint8_t *buf, int len) {
    for (int i = 0; i < len; i++) buf[i] = (uint8_t)(rng_next(r) >> 56);
}
static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    return x ^ (x >> 33);
}
static inline uint64_t hash_bytes(const uint8_t *p, int n) {
    uint64_t h = 14695981039346656037ULL;
    for (int i = 0; i < n; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}

/* ============================================================================
 * 3. Algorithm 1 Verbatim: Offline Three-Branch 36-Bit Early Join
 *    (Exact Delta X^3_i[12..15] = (2i,i,i,3i)^T, NO x0_g offline loop)
 * ============================================================================ */
#define H_BKT_BITS 14
#define H_BKT_CNT  (1U << H_BKT_BITS)
#define H_BKT_MASK (H_BKT_CNT - 1U)

typedef struct {
    uint8_t sig[27]; /* (Delta z_5, ..., Delta z_31) */
    int32_t next;
} h_node_t;

typedef struct {
    int32_t  head[H_BKT_CNT];
    h_node_t *nodes;
    uint32_t count;
    uint32_t cap;
} h_table_t;

static void h_init(h_table_t *ht, uint32_t init_cap) {
    for (uint32_t i = 0; i < H_BKT_CNT; i++) ht->head[i] = -1;
    ht->cap = init_cap;
    ht->count = 0;
    ht->nodes = (h_node_t *)malloc((size_t)init_cap * sizeof(h_node_t));
    assert(ht->nodes != NULL);
}

static void h_free(h_table_t *ht) {
    free(ht->nodes);
    ht->nodes = NULL;
    ht->count = ht->cap = 0;
}

static void h_insert(h_table_t *ht, const uint8_t sig[27]) {
    if (ht->count == ht->cap) {
        ht->cap *= 2;
        ht->nodes = (h_node_t *)realloc(ht->nodes, (size_t)ht->cap * sizeof(h_node_t));
        assert(ht->nodes != NULL);
    }
    uint32_t bkt = (uint32_t)(hash_bytes(sig, 27) & H_BKT_MASK);
    int32_t id = (int32_t)ht->count++;
    memcpy(ht->nodes[id].sig, sig, 27);
    ht->nodes[id].next = ht->head[bkt];
    ht->head[bkt] = id;
}

static int h_contains(const h_table_t *ht, const uint8_t sig[27]) {
    uint32_t bkt = (uint32_t)(hash_bytes(sig, 27) & H_BKT_MASK);
    for (int32_t id = ht->head[bkt]; id != -1; id = ht->nodes[id].next) {
        if (memcmp(ht->nodes[id].sig, sig, 27) == 0) return 1;
    }
    return 0;
}

/* Reduced-domain parameter slice anchoring the true reference state inside each loop */
typedef struct {
    uint8_t x3_0[4];       /* X^3_0[12..15] */
    uint8_t x4_0[16];      /* X^4_0 diagonals D_0, D_1, D_3 */
    int     n_x3_12;       /* outer loop size over X^3_0[12] (contains true value) */
    int     n_x4_branch;   /* per-branch sweep on first diagonal byte (x 256 values of K_4) */
} offline_slice_t;

typedef struct {
    uint8_t c_suf[27];     /* C_5 .. C_31 */
    uint64_t jc;           /* full 36-bit index key J_C = (C_1..C_4, low4(C_5)) */
    int32_t next;
} lc_node_t;

/* Algorithm 1 verbatim on the reduced slice */
static void algorithm1_offline_early_join(const offline_slice_t *sl,
                                          const uint8_t d_tgt[4],
                                          h_table_t *H) {
    static const int d0i[4] = {0, 5, 10, 15};
    static const int d1i[4] = {4, 9, 14, 3};
    static const int d3i[4] = {12, 1, 6, 11};
    const int nb = sl->n_x4_branch * 256;

    uint8_t (*LA)[32] = (uint8_t (*)[32])malloc((size_t)nb * 32);
    uint8_t (*LB)[32] = (uint8_t (*)[32])malloc((size_t)nb * 32);
    lc_node_t *LC     = (lc_node_t *)malloc((size_t)nb * sizeof(lc_node_t));
    assert(LA && LB && LC);

    enum { LC_BKT_CNT = 4096, LC_BKT_MASK = LC_BKT_CNT - 1 };
    int32_t headC[LC_BKT_CNT];

    /* Line 2: outer loop over X^3_0[12..15] slice */
    for (int ox = 0; ox < sl->n_x3_12; ox++) {
        uint8_t x3_base[4] = {
            (uint8_t)(sl->x3_0[0] ^ (uint8_t)ox),
            sl->x3_0[1], sl->x3_0[2], sl->x3_0[3]
        };

        /* Line 3: X^3_i[12..15] = X^3_0[12..15] ^ (2i,i,i,3i)^T (with Delta Y^3_i[0..11]=0) */
        uint8_t z3_0[16] = {0}, w3_0[16];
        z3_0[12] = SBOX[x3_base[0]];
        z3_0[9]  = SBOX[x3_base[1]];
        z3_0[6]  = SBOX[x3_base[2]];
        z3_0[3]  = SBOX[x3_base[3]];
        mix_columns(z3_0, w3_0);

        uint8_t dx4[32][16];
        for (int i = 0; i < 32; i++) {
            uint8_t z3_i[16] = {0}, w3_i[16];
            z3_i[12] = SBOX[x3_base[0] ^ GM[2][i]];
            z3_i[9]  = SBOX[x3_base[1] ^ (uint8_t)i];
            z3_i[6]  = SBOX[x3_base[2] ^ (uint8_t)i];
            z3_i[3]  = SBOX[x3_base[3] ^ GM[3][i]];
            mix_columns(z3_i, w3_i);
            for (int b = 0; b < 16; b++) dx4[i][b] = (uint8_t)(w3_i[b] ^ w3_0[b]);
        }

        /* Lines 5-6: Branch A (D_0, K_4[1]) -> A_i = Delta Z^5_i[13] */
        int posA = 0;
        for (int bx = 0; bx < sl->n_x4_branch; bx++) {
            uint8_t w4_1[32];
            for (int i = 0; i < 32; i++) {
                uint8_t inA[4], outA[4];
                for (int j = 0; j < 4; j++)
                    inA[j] = (uint8_t)(sl->x4_0[d0i[j]] ^ (j == 0 ? (uint8_t)bx : 0) ^ dx4[i][d0i[j]]);
                fwd_diag_to_col(inA, outA);
                w4_1[i] = outA[1];
            }
            for (int k4_1 = 0; k4_1 < 256; k4_1++) {
                uint8_t z0 = SBOX[w4_1[0] ^ (uint8_t)k4_1];
                LA[posA][0] = 0;
                for (int i = 1; i < 32; i++)
                    LA[posA][i] = (uint8_t)(SBOX[w4_1[i] ^ (uint8_t)k4_1] ^ z0);
                posA++;
            }
        }

        /* Lines 7-8: Branch B (D_1, K_4[6]) -> B_i = 2 * Delta Z^5_i[14] */
        int posB = 0;
        for (int bx = 0; bx < sl->n_x4_branch; bx++) {
            uint8_t w4_6[32];
            for (int i = 0; i < 32; i++) {
                uint8_t inB[4], outB[4];
                for (int j = 0; j < 4; j++)
                    inB[j] = (uint8_t)(sl->x4_0[d1i[j]] ^ (j == 0 ? (uint8_t)bx : 0) ^ dx4[i][d1i[j]]);
                fwd_diag_to_col(inB, outB);
                w4_6[i] = outB[2];
            }
            for (int k4_6 = 0; k4_6 < 256; k4_6++) {
                uint8_t z0 = GM[2][SBOX[w4_6[0] ^ (uint8_t)k4_6]];
                LB[posB][0] = 0;
                for (int i = 1; i < 32; i++)
                    LB[posB][i] = (uint8_t)(GM[2][SBOX[w4_6[i] ^ (uint8_t)k4_6]] ^ z0);
                posB++;
            }
        }

        /* Lines 9-11: Branch C (D_3, K_4[12]) -> C_i = 3 * Delta Z^5_i[12], 36-bit bucket L_C[J_C] */
        for (int b = 0; b < LC_BKT_CNT; b++) headC[b] = -1;
        int posC = 0;
        for (int bx = 0; bx < sl->n_x4_branch; bx++) {
            uint8_t w4_12[32];
            for (int i = 0; i < 32; i++) {
                uint8_t inC[4], outC[4];
                for (int j = 0; j < 4; j++)
                    inC[j] = (uint8_t)(sl->x4_0[d3i[j]] ^ (j == 0 ? (uint8_t)bx : 0) ^ dx4[i][d3i[j]]);
                fwd_diag_to_col(inC, outC);
                w4_12[i] = outC[0];
            }
            for (int k4_12 = 0; k4_12 < 256; k4_12++) {
                uint8_t z0 = GM[3][SBOX[w4_12[0] ^ (uint8_t)k4_12]];
                uint8_t cv[32];
                cv[0] = 0;
                for (int i = 1; i < 32; i++)
                    cv[i] = (uint8_t)(GM[3][SBOX[w4_12[i] ^ (uint8_t)k4_12]] ^ z0);
                uint64_t jc = (uint64_t)cv[1]
                            | ((uint64_t)cv[2] << 8)
                            | ((uint64_t)cv[3] << 16)
                            | ((uint64_t)cv[4] << 24)
                            | ((uint64_t)(cv[5] & 0x0F) << 32);
                uint32_t bkt = (uint32_t)(mix64(jc) & LC_BKT_MASK);
                memcpy(LC[posC].c_suf, &cv[5], 27);
                LC[posC].jc = jc;
                LC[posC].next = headC[bkt];
                headC[bkt] = posC++;
            }
        }

        /* Lines 12-16: Direct 36-bit early join L_C[J_AB] preserving all collisions */
        for (int ia = 0; ia < nb; ia++) {
            const uint8_t *A = LA[ia];
            for (int ib = 0; ib < nb; ib++) {
                const uint8_t *B = LB[ib];
                uint64_t jab = (uint64_t)(uint8_t)(d_tgt[0] ^ A[1] ^ B[1])
                             | ((uint64_t)(uint8_t)(d_tgt[1] ^ A[2] ^ B[2]) << 8)
                             | ((uint64_t)(uint8_t)(d_tgt[2] ^ A[3] ^ B[3]) << 16)
                             | ((uint64_t)(uint8_t)(d_tgt[3] ^ A[4] ^ B[4]) << 24)
                             | ((uint64_t)((A[5] ^ B[5]) & 0x0F) << 32);
                uint32_t bkt = (uint32_t)(mix64(jab) & LC_BKT_MASK);
                for (int32_t ic = headC[bkt]; ic != -1; ic = LC[ic].next) {
                    if (LC[ic].jc != jab) continue;
                    uint8_t sig[27];
                    for (int i = 5; i < 32; i++)
                        sig[i - 5] = (uint8_t)(A[i] ^ B[i] ^ LC[ic].c_suf[i - 5]);
                    assert((sig[0] & 0x0F) == 0);
                    h_insert(H, sig);
                }
            }
        }
    }

    free(LA);
    free(LB);
    free(LC);
}

/* ============================================================================
 * 4. Algorithm 2 Verbatim: Nested Online1 / Online2 (+MC) + Full 128-bit Recovery
 * ============================================================================ */
#define S_BKT_BITS 18
#define S_BKT_CNT  (1U << S_BKT_BITS)
#define S_BKT_MASK (S_BKT_CNT - 1U)

typedef struct {
    uint64_t key40;      /* (u_1, u_2, u_3, u_4, k) */
    uint8_t  kh7_id2[4]; /* Khat_7[2, 5, 8, 15] */
    uint8_t  kh6_9;
    uint8_t  ell;        /* Khat_6[9] ^ Khat_7[5] */
    uint8_t  x6_13_0;    /* X^6_0[13] */
    int32_t  next;
} s_node_t;

typedef struct {
    int32_t  head[S_BKT_CNT];
    s_node_t *nodes;
    uint32_t count;
    uint32_t cap;
} s_table_t;

typedef struct {
    uint8_t k0_d3[4];    /* guessed K_0[12,1,6,11] */
    uint8_t k1_12;       /* guessed K_1[12] */
    uint8_t kh7_base[16];/* reduced-slice anchor for unvaried bytes of Khat_7 */
    int     n_kh7_5;     /* number of Khat_7[5] guesses in Online1 outer loop */
    int     n_kh7_9;     /* number of Khat_7[9] guesses in Online2 outer loop */
    int     n_kh7_0_rec; /* number of Khat_7[0] guesses in final reconstruction */
} online_slice_t;

typedef struct {
    uint64_t s_matches;
    uint64_t ell_survivors;
    uint64_t low4_rejected;
    uint64_t low4_survivors;
    uint64_t h_matches;
    int      key_recovered;
    uint8_t  recovered_mk[16];
    int      wrong_key_accepted;
} online_stats_t;

static inline uint8_t dec_w6h_9_from_id2(const uint8_t w7h[16], const uint8_t kh7_id2[4]) {
    /* ID_2 = {2, 5, 8, 15} -> Z^7[8,5,2,15] -> InvSR -> Y^7[8,9,10,11] -> InvSB -> X^7[8..11]
     * -> InvMC row 1 -> What^6[9] */
    uint8_t x7_8  = ISBOX[w7h[8]  ^ kh7_id2[2]];
    uint8_t x7_9  = ISBOX[w7h[5]  ^ kh7_id2[1]];
    uint8_t x7_10 = ISBOX[w7h[2]  ^ kh7_id2[0]];
    uint8_t x7_11 = ISBOX[w7h[15] ^ kh7_id2[3]];
    return (uint8_t)(GM[0x09][x7_8] ^ GM[0x0e][x7_9] ^ GM[0x0b][x7_10] ^ GM[0x0d][x7_11]);
}

static inline uint8_t dec_w6h_12_from_id3(const uint8_t w7h[16], const uint8_t kh7_id3[4]) {
    /* ID_3 = {3, 6, 9, 12} -> Z^7[12,9,6,3] -> InvSR -> Y^7[12,13,14,15] -> InvSB -> X^7[12..15]
     * -> InvMC row 0 -> What^6[12] */
    uint8_t x7_12 = ISBOX[w7h[12] ^ kh7_id3[3]];
    uint8_t x7_13 = ISBOX[w7h[9]  ^ kh7_id3[2]];
    uint8_t x7_14 = ISBOX[w7h[6]  ^ kh7_id3[1]];
    uint8_t x7_15 = ISBOX[w7h[3]  ^ kh7_id3[0]];
    return (uint8_t)(GM[0x0e][x7_12] ^ GM[0x0b][x7_13] ^ GM[0x0d][x7_14] ^ GM[0x09][x7_15]);
}

/* Algorithm 2 Online1 verbatim: outer Khat_7[2,5,8,15], inner Khat_6[9] (NOT pinned) */
static void algorithm2_online1(const uint8_t P_w7h[32][16],
                               const online_slice_t *os,
                               s_table_t *S) {
    for (uint32_t i = 0; i < S_BKT_CNT; i++) S->head[i] = -1;
    S->count = 0;

    for (int g5 = 0; g5 < os->n_kh7_5; g5++) {
        uint8_t kh7_5 = (uint8_t)(os->kh7_base[5] ^ (uint8_t)g5);
        for (int g8 = 0; g8 < 256; g8++) {
            uint8_t kh7_id2[4] = {
                os->kh7_base[2], kh7_5, (uint8_t)g8, os->kh7_base[15]
            };
            /* Outer step: compute What^6_i[9] ONCE for i in {0..4} */
            uint8_t w6h_9[5];
            for (int i = 0; i < 5; i++)
                w6h_9[i] = dec_w6h_9_from_id2(P_w7h[i], kh7_id2);

            /* Inner step: sweep ALL 256 guesses of Khat_6[9] (5 inverse S-boxes each) */
            for (int k6_9 = 0; k6_9 < 256; k6_9++) {
                uint8_t x0 = ISBOX[w6h_9[0] ^ (uint8_t)k6_9];
                uint8_t u1 = (uint8_t)(ISBOX[w6h_9[1] ^ (uint8_t)k6_9] ^ x0);
                uint8_t u2 = (uint8_t)(ISBOX[w6h_9[2] ^ (uint8_t)k6_9] ^ x0);
                uint8_t u3 = (uint8_t)(ISBOX[w6h_9[3] ^ (uint8_t)k6_9] ^ x0);
                uint8_t u4 = (uint8_t)(ISBOX[w6h_9[4] ^ (uint8_t)k6_9] ^ x0);
                uint8_t k  = kh7_id2[2]; /* Khat_7[8] */
                uint8_t ell = (uint8_t)((uint8_t)k6_9 ^ kh7_5);

                uint64_t key40 = (uint64_t)u1 | ((uint64_t)u2 << 8)
                               | ((uint64_t)u3 << 16) | ((uint64_t)u4 << 24)
                               | ((uint64_t)k << 32);
                uint32_t bkt = (uint32_t)(mix64(key40) & S_BKT_MASK);
                assert(S->count < S->cap);
                int32_t id = (int32_t)S->count++;
                S->nodes[id].key40 = key40;
                memcpy(S->nodes[id].kh7_id2, kh7_id2, 4);
                S->nodes[id].kh6_9 = (uint8_t)k6_9;
                S->nodes[id].ell = ell;
                S->nodes[id].x6_13_0 = x0;
                S->nodes[id].next = S->head[bkt];
                S->head[bkt] = id;
            }
        }
    }
}

/* Algorithm 2 Online2 verbatim: outer Khat_7[3,6,9,12], inner Khat_6[12],
 * k=k' lookup, ell=ell' filter, Line 9 early low4(Delta z_5)=0 filter BEFORE i=6..31,
 * H probe, and full 128-bit master-key inversion + black-box trial encryption. */
static void algorithm2_online2(const h_table_t *H,
                               const uint8_t P_pt[32][16],
                               const uint8_t P_ct[32][16],
                               const uint8_t P_w7h[32][16],
                               const s_table_t *S,
                               const uint8_t d_tgt[4],
                               const online_slice_t *os,
                               const uint8_t true_mk[16],
                               online_stats_t *st) {
    memset(st, 0, sizeof(*st));

    for (int g9 = 0; g9 < os->n_kh7_9; g9++) {
        uint8_t kh7_9 = (uint8_t)(os->kh7_base[9] ^ (uint8_t)g9);
        for (int g12 = 0; g12 < 256; g12++) {
            uint8_t kh7_id3[4] = {
                os->kh7_base[3], os->kh7_base[6], kh7_9, (uint8_t)g12
            };
            /* Outer step: compute What^6_i[12] ONCE for i in {0..4} */
            uint8_t w6h_12[5];
            for (int i = 0; i < 5; i++)
                w6h_12[i] = dec_w6h_12_from_id3(P_w7h[i], kh7_id3);

            /* Inner step: sweep ALL 256 guesses of Khat_6[12] (5 inverse S-boxes each) */
            for (int k6_12 = 0; k6_12 < 256; k6_12++) {
                uint8_t x0 = ISBOX[w6h_12[0] ^ (uint8_t)k6_12];
                uint8_t v1 = (uint8_t)(ISBOX[w6h_12[1] ^ (uint8_t)k6_12] ^ x0);
                uint8_t v2 = (uint8_t)(ISBOX[w6h_12[2] ^ (uint8_t)k6_12] ^ x0);
                uint8_t v3 = (uint8_t)(ISBOX[w6h_12[3] ^ (uint8_t)k6_12] ^ x0);
                uint8_t v4 = (uint8_t)(ISBOX[w6h_12[4] ^ (uint8_t)k6_12] ^ x0);
                uint8_t k_prime   = (uint8_t)(kh7_id3[3] ^ (uint8_t)k6_12);
                uint8_t ell_prime = kh7_9;

                uint64_t need40 = (uint64_t)(uint8_t)(v1 ^ d_tgt[0])
                                | ((uint64_t)(uint8_t)(v2 ^ d_tgt[1]) << 8)
                                | ((uint64_t)(uint8_t)(v3 ^ d_tgt[2]) << 16)
                                | ((uint64_t)(uint8_t)(v4 ^ d_tgt[3]) << 24)
                                | ((uint64_t)k_prime << 32);
                uint32_t bkt = (uint32_t)(mix64(need40) & S_BKT_MASK);

                for (int32_t id = S->head[bkt]; id != -1; id = S->nodes[id].next) {
                    if (S->nodes[id].key40 != need40) continue;
                    st->s_matches++;

                    /* Line 7: 8-bit key-schedule filter ell == ell' */
                    if (S->nodes[id].ell != ell_prime) continue;
                    st->ell_survivors++;

                    /* Line 8: Decrypt ONLY text i = 5 to obtain Delta z_5 (reusing stored X^6_0[13]) */
                    uint8_t z0 = (uint8_t)(x0 ^ S->nodes[id].x6_13_0);
                    uint8_t x6_13_5 = ISBOX[dec_w6h_9_from_id2(P_w7h[5], S->nodes[id].kh7_id2) ^ S->nodes[id].kh6_9];
                    uint8_t x6_12_5 = ISBOX[dec_w6h_12_from_id3(P_w7h[5], kh7_id3) ^ (uint8_t)k6_12];
                    uint8_t dz5 = (uint8_t)((x6_12_5 ^ x6_13_5) ^ z0);

                    /* Line 9: 4-bit early filter low4(Delta z_5) == 0 BEFORE i = 6..31 */
                    if ((dz5 & 0x0F) != 0) {
                        st->low4_rejected++;
                        continue;
                    }
                    st->low4_survivors++;

                    /* Line 10: Decrypt texts i = 6..31 and probe H */
                    uint8_t sig[27];
                    sig[0] = dz5;
                    for (int i = 6; i < 32; i++) {
                        uint8_t x13 = ISBOX[dec_w6h_9_from_id2(P_w7h[i], S->nodes[id].kh7_id2) ^ S->nodes[id].kh6_9];
                        uint8_t x12 = ISBOX[dec_w6h_12_from_id3(P_w7h[i], kh7_id3) ^ (uint8_t)k6_12];
                        sig[i - 5] = (uint8_t)((x12 ^ x13) ^ z0);
                    }
                    if (!h_contains(H, sig)) continue;
                    st->h_matches++;

                    /* Lines 11-14: Complete Khat_7 -> K_7 = MC(Khat_7) -> K_0, verify consistency & trial encrypt */
                    uint8_t kh7_cand[16];
                    memcpy(kh7_cand, os->kh7_base, 16);
                    kh7_cand[2]  = S->nodes[id].kh7_id2[0];
                    kh7_cand[5]  = S->nodes[id].kh7_id2[1];
                    kh7_cand[8]  = S->nodes[id].kh7_id2[2];
                    kh7_cand[15] = S->nodes[id].kh7_id2[3];
                    kh7_cand[3]  = kh7_id3[0];
                    kh7_cand[6]  = kh7_id3[1];
                    kh7_cand[9]  = kh7_id3[2];
                    kh7_cand[12] = kh7_id3[3];

                    for (int g0 = 0; g0 < os->n_kh7_0_rec; g0++) {
                        kh7_cand[0] = (uint8_t)(os->kh7_base[0] ^ (uint8_t)g0);
                        uint8_t k7_cand[16], rks_cand[8][16], kh6_cand[16];
                        mix_columns(kh7_cand, k7_cand);
                        aes128_invert_from_k7(k7_cand, rks_cand);
                        inv_mix_columns(rks_cand[6], kh6_cand);

                        /* Check consistency with guessed (K_0[12,1,6,11], K_1[12], Khat_6[9,12]) */
                        if (rks_cand[0][12] != os->k0_d3[0] ||
                            rks_cand[0][1]  != os->k0_d3[1] ||
                            rks_cand[0][6]  != os->k0_d3[2] ||
                            rks_cand[0][11] != os->k0_d3[3] ||
                            rks_cand[1][12] != os->k1_12 ||
                            kh6_cand[9]     != S->nodes[id].kh6_9 ||
                            kh6_cand[12]    != (uint8_t)k6_12) {
                            continue;
                        }

                        /* Black-box trial encryption on two known (P, C) pairs */
                        uint8_t c_test0[16], c_test1[16];
                        aes7_encrypt_mc(P_pt[0], rks_cand, c_test0);
                        if (memcmp(c_test0, P_ct[0], 16) != 0) continue;
                        aes7_encrypt_mc(P_pt[1], rks_cand, c_test1);
                        if (memcmp(c_test1, P_ct[1], 16) != 0) continue;

                        if (memcmp(rks_cand[0], true_mk, 16) == 0) {
                            st->key_recovered = 1;
                            memcpy(st->recovered_mk, rks_cand[0], 16);
                        } else {
                            st->wrong_key_accepted++;
                        }
                    }
                }
            }
        }
    }
}

/* Online forward partitioning of 256 texts from a D_3 structure into F = {T_x : x = Y^2[12]} */
static void online_index_full_deltaset(const uint8_t Q_pt[256][16],
                                       const uint8_t Q_ct[256][16],
                                       const uint8_t k0_d3_guess[4],
                                       uint8_t k1_12_guess,
                                       uint8_t F_pt[256][16],
                                       uint8_t F_ct[256][16],
                                       uint8_t F_w7h[256][16]) {
    int seen[256] = {0};
    for (int t = 0; t < 256; t++) {
        uint8_t in_d3[4] = {
            (uint8_t)(Q_pt[t][12] ^ k0_d3_guess[0]),
            (uint8_t)(Q_pt[t][1]  ^ k0_d3_guess[1]),
            (uint8_t)(Q_pt[t][6]  ^ k0_d3_guess[2]),
            (uint8_t)(Q_pt[t][11] ^ k0_d3_guess[3])
        };
        uint8_t w1_c3[4];
        fwd_diag_to_col(in_d3, w1_c3);
        uint8_t x = SBOX[w1_c3[0] ^ k1_12_guess]; /* x = Y^2[12] */
        assert(!seen[x]);
        seen[x] = 1;
        memcpy(F_pt[x], Q_pt[t], 16);
        memcpy(F_ct[x], Q_ct[t], 16);
        inv_mix_columns(Q_ct[t], F_w7h[x]);
    }
}

/* ============================================================================
 * 5. Suite A: All 256 Reference Anchorings x 4 Random Keys (1,024 Instances)
 * ============================================================================ */
static void run_suite_all_256_references(void) {
    printf("==============================================================================\n");
    printf("[SUITE A] VERBATIM ALG 1 & ALG 2 ON ALL 256 Y^2[12]-INDEXED REFERENCES (+MC)\n");
    printf("==============================================================================\n");

    const int N_KEYS = 4;
    long total_refs = 0, conforming = 0, recovered = 0;
    long coverage_fail = 0, unexpected_rec = 0, wrong_accepted = 0;
    long total_s_matches = 0, total_ell_surv = 0, total_low4_rej = 0, total_low4_surv = 0;
    long dx3_checks = 0;

    double t0 = omp_get_wtime();

    for (int kidx = 0; kidx < N_KEYS; kidx++) {
        rng_t rng;
        rng_seed(&rng, 0xA1B2C3D40000ULL + (uint64_t)kidx);
        uint8_t mk[16], rks[8][16], rksh[8][16];
        rng_bytes(&rng, mk, 16);
        aes128_key_expand(mk, rks);
        for (int r = 0; r < 8; r++) inv_mix_columns(rks[r], rksh[r]);

        uint8_t base_p[16], w1_const[3];
        rng_bytes(&rng, base_p, 16);
        rng_bytes(&rng, w1_const, 3);
        uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};

        /* Query black-box oracle on one 256-text delta-set inside a D_3 structure */
        uint8_t Q_pt[256][16], Q_ct[256][16];
        for (int w = 0; w < 256; w++) {
            uint8_t w1_c3[4] = {(uint8_t)w, w1_const[0], w1_const[1], w1_const[2]};
            uint8_t p_d3[4];
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            memcpy(Q_pt[w], base_p, 16);
            Q_pt[w][12] = p_d3[0]; Q_pt[w][1] = p_d3[1];
            Q_pt[w][6]  = p_d3[2]; Q_pt[w][11] = p_d3[3];
            aes7_encrypt_mc(Q_pt[w], rks, Q_ct[w]);
        }

        /* Online guesses (K_0[D_3], K_1[12]) and indexes F = {T_x : x = Y^2[12]} */
        uint8_t F_pt[256][16], F_ct[256][16], F_w7h[256][16];
        online_index_full_deltaset(Q_pt, Q_ct, k0_d3, rks[1][12], F_pt, F_ct, F_w7h);

        /* Precompute audit traces for slice anchoring and exact Delta X^3 check */
        uint8_t X_tr[256][8][16], W_tr[256][8][16];
        for (int x = 0; x < 256; x++)
            aes7_trace_mc(F_pt[x], rks, X_tr[x], W_tr[x]);

        #pragma omp parallel for schedule(dynamic) \
            reduction(+:total_refs,conforming,recovered,coverage_fail,unexpected_rec, \
                        wrong_accepted,total_s_matches,total_ell_surv,total_low4_rej, \
                        total_low4_surv,dx3_checks)
        for (int a = 0; a < 256; a++) {
            /* Form reference-anchored partial delta-set P_a = (T_{a^i})_{i=0}^{31} */
            uint8_t P_pt[32][16], P_ct[32][16], P_w7h[32][16];
            for (int i = 0; i < 32; i++) {
                int idx = a ^ i;
                memcpy(P_pt[i],  F_pt[idx],  16);
                memcpy(P_ct[i],  F_ct[idx],  16);
                memcpy(P_w7h[i], F_w7h[idx], 16);

                /* Verify exact Eq. (4): Delta X^3_i[12..15] = (2i,i,i,3i)^T, [0..11] = 0 */
                for (int b = 0; b < 12; b++)
                    assert((X_tr[idx][3][b] ^ X_tr[a][3][b]) == 0);
                assert((X_tr[idx][3][12] ^ X_tr[a][3][12]) == GM[2][i]);
                assert((X_tr[idx][3][13] ^ X_tr[a][3][13]) == (uint8_t)i);
                assert((X_tr[idx][3][14] ^ X_tr[a][3][14]) == (uint8_t)i);
                assert((X_tr[idx][3][15] ^ X_tr[a][3][15]) == GM[3][i]);
                dx3_checks++;
            }

            /* Set (d_1..d_4) to true differences of P_a; leave low4(Delta z_5) untouched */
            uint8_t z0_true = (uint8_t)(W_tr[a][5][12] ^ W_tr[a][5][13]);
            uint8_t d_tgt[4];
            for (int i = 1; i <= 4; i++) {
                uint8_t zi = (uint8_t)(W_tr[a ^ i][5][12] ^ W_tr[a ^ i][5][13]);
                d_tgt[i - 1] = (uint8_t)(zi ^ z0_true);
            }
            uint8_t dz5_true = (uint8_t)((W_tr[a ^ 5][5][12] ^ W_tr[a ^ 5][5][13]) ^ z0_true);
            int is_conforming = ((dz5_true & 0x0F) == 0);

            /* Algorithm 1 verbatim on reduced parameter slice */
            offline_slice_t sl;
            for (int j = 0; j < 4; j++) sl.x3_0[j] = X_tr[a][3][12 + j];
            memcpy(sl.x4_0, X_tr[a][4], 16);
            sl.n_x3_12 = 2;
            sl.n_x4_branch = 1; /* 256 entries per branch -> 65,536 probes/outer */

            h_table_t H;
            h_init(&H, 256);
            algorithm1_offline_early_join(&sl, d_tgt, &H);

            /* Algorithm 2 verbatim on reduced key slice (Khat_6[9] and Khat_6[12] unpinned) */
            online_slice_t os;
            memcpy(os.k0_d3, k0_d3, 4);
            os.k1_12 = rks[1][12];
            memcpy(os.kh7_base, rksh[7], 16);
            os.n_kh7_5 = 2;      /* 2 x 256 = 512 outer Khat_7 x 256 inner Khat_6[9] = 131,072 entries */
            os.n_kh7_9 = 2;      /* 2 x 256 = 512 outer Khat_7 x 256 inner Khat_6[12] = 131,072 probes */
            os.n_kh7_0_rec = 256;/* sweep all 256 values of Khat_7[0] in reconstruction */

            s_table_t S;
            S.cap = (uint32_t)(os.n_kh7_5 * 256 * 256);
            S.nodes = (s_node_t *)malloc((size_t)S.cap * sizeof(s_node_t));
            assert(S.nodes != NULL);

            algorithm2_online1(P_w7h, &os, &S);
            online_stats_t st;
            algorithm2_online2(&H, P_pt, P_ct, P_w7h, &S, d_tgt, &os, mk, &st);

            total_refs++;
            conforming      += is_conforming;
            recovered       += st.key_recovered;
            if (is_conforming && !st.key_recovered) coverage_fail++;
            if (!is_conforming && st.key_recovered) unexpected_rec++;
            wrong_accepted  += st.wrong_key_accepted;
            total_s_matches += (long)st.s_matches;
            total_ell_surv  += (long)st.ell_survivors;
            total_low4_rej  += (long)st.low4_rejected;
            total_low4_surv += (long)st.low4_survivors;

            free(S.nodes);
            h_free(&H);
        }
    }

    double dt = omp_get_wtime() - t0;
    printf("  Keys tested            : %d (all 256 references each -> %ld anchored instances)\n",
           N_KEYS, total_refs);
    printf("  Eq. (4) Delta X^3 check: %ld / %ld anchored texts exact\n", dx3_checks, total_refs * 32);
    printf("  Conforming (low4=0)    : %ld / %ld (expected %.1f)\n",
           conforming, total_refs, (double)total_refs / 16.0);
    printf("  Full 128-bit K_0 recov.: %ld / %ld conforming (coverage_fail=%ld, unexpected=%ld)\n",
           recovered, conforming, coverage_fail, unexpected_rec);
    printf("  Wrong keys accepted    : %ld\n", wrong_accepted);
    printf("  Online2 funnel totals  : S_matches=%ld -> ell_surv=%ld -> low4_rej=%ld, low4_surv=%ld\n",
           total_s_matches, total_ell_surv, total_low4_rej, total_low4_surv);
    printf("  Elapsed                : %.2f s\n", dt);
    assert(coverage_fail == 0 && unexpected_rec == 0 && wrong_accepted == 0);
}

/* ============================================================================
 * 6. Suite B: Concrete Full-Byte 36-Bit Fixed-Target Hit under Y^2[12]-Indexing
 *    Targets literally fixed to (d_1,d_2,d_3,d_4) = (1,2,4,8) and low4(Delta z_5) = 0
 * ============================================================================ */
static void run_suite_concrete_36bit_hit(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE B] CONCRETE 36-BIT FIXED-TARGET HIT UNDER EXACT Y^2[12]-INDEXING (+MC)\n");
    printf("==============================================================================\n");

    /* Standard NIST FIPS-197 Appendix B master key and concrete hit found in structure 41 */
    const uint8_t mk[16] = {
        0x2b, 0x7e, 0x15, 0x16, 0x28, 0xae, 0xd2, 0xa6,
        0xab, 0xf7, 0x15, 0x88, 0x09, 0xcf, 0x4f, 0x3c
    };
    const uint8_t base_p[16] = {
        0x29, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
    };
    const uint8_t w1_const[3] = {0xd2, 0xbf, 0xcb};
    const int a_hit = 36; /* 0x24; coset of F_2^3 is {32..39} */
    const uint8_t d_tgt[4] = {1, 2, 4, 8};

    uint8_t rks[8][16], rksh[8][16];
    aes128_key_expand(mk, rks);
    for (int r = 0; r < 8; r++) inv_mix_columns(rks[r], rksh[r]);
    const uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};

    /* Query black-box oracle on the full 256-text delta-set */
    uint8_t Q_pt[256][16], Q_ct[256][16];
    for (int w = 0; w < 256; w++) {
        uint8_t w1_c3[4] = {(uint8_t)w, w1_const[0], w1_const[1], w1_const[2]};
        uint8_t p_d3[4];
        invert_r1_col3(w1_c3, k0_d3, p_d3);
        memcpy(Q_pt[w], base_p, 16);
        Q_pt[w][12] = p_d3[0]; Q_pt[w][1] = p_d3[1];
        Q_pt[w][6]  = p_d3[2]; Q_pt[w][11] = p_d3[3];
        aes7_encrypt_mc(Q_pt[w], rks, Q_ct[w]);
    }

    /* Online indexes F = {T_x : x = Y^2[12]} using guessed (K_0[D_3], K_1[12]) */
    uint8_t F_pt[256][16], F_ct[256][16], F_w7h[256][16];
    online_index_full_deltaset(Q_pt, Q_ct, k0_d3, rks[1][12], F_pt, F_ct, F_w7h);

    /* Independent audit of all 256 references on the observable z_x = W^5[12] ^ W^5[13] */
    uint8_t X_tr[256][8][16], W_tr[256][8][16], z_obs[256];
    for (int x = 0; x < 256; x++) {
        aes7_trace_mc(F_pt[x], rks, X_tr[x], W_tr[x]);
        z_obs[x] = (uint8_t)(W_tr[x][5][12] ^ W_tr[x][5][13]);
    }

    int hits_in_set = 0, hits_in_coset = 0;
    for (int a = 0; a < 256; a++) {
        uint8_t dz1 = (uint8_t)(z_obs[a ^ 1] ^ z_obs[a]);
        uint8_t dz2 = (uint8_t)(z_obs[a ^ 2] ^ z_obs[a]);
        uint8_t dz3 = (uint8_t)(z_obs[a ^ 3] ^ z_obs[a]);
        uint8_t dz4 = (uint8_t)(z_obs[a ^ 4] ^ z_obs[a]);
        uint8_t dz5 = (uint8_t)(z_obs[a ^ 5] ^ z_obs[a]);
        if (dz1 == 1 && dz2 == 2 && dz3 == 4 && dz4 == 8 && (dz5 & 0x0F) == 0) {
            hits_in_set++;
            if ((a & ~7) == (a_hit & ~7)) hits_in_coset++;
            printf("  Verified concrete 36-bit hit at a=%d (0x%02x): "
                   "dz1..5=(0x%02x,0x%02x,0x%02x,0x%02x,0x%02x)\n",
                   a, a, dz1, dz2, dz3, dz4, dz5);
        }
    }
    assert(hits_in_set == 1 && hits_in_coset == 1);

    /* Build offline table H ONCE via Algorithm 1 verbatim with FIXED targets (1,2,4,8) & low4=0 */
    offline_slice_t sl;
    for (int j = 0; j < 4; j++) sl.x3_0[j] = X_tr[a_hit][3][12 + j];
    memcpy(sl.x4_0, X_tr[a_hit][4], 16);
    sl.n_x3_12 = 4;
    sl.n_x4_branch = 2; /* 512 entries per branch -> 262,144 probes per outer */

    h_table_t H;
    h_init(&H, 1024);
    double t0 = omp_get_wtime();
    algorithm1_offline_early_join(&sl, d_tgt, &H);
    double t_off = omp_get_wtime() - t0;
    printf("  Algorithm 1 offline table built in %.3f s: |H|=%u records\n", t_off, H.count);

    /* Run Algorithm 2 verbatim across ALL 8 references in the coset {32..39} against the same H */
    int coset_base = a_hit & ~7;
    int coset_recovered = 0, coset_wrong = 0;
    for (int a = coset_base; a < coset_base + 8; a++) {
        uint8_t P_pt[32][16], P_ct[32][16], P_w7h[32][16];
        for (int i = 0; i < 32; i++) {
            memcpy(P_pt[i],  F_pt[a ^ i],  16);
            memcpy(P_ct[i],  F_ct[a ^ i],  16);
            memcpy(P_w7h[i], F_w7h[a ^ i], 16);
        }
        online_slice_t os;
        memcpy(os.k0_d3, k0_d3, 4);
        os.k1_12 = rks[1][12];
        memcpy(os.kh7_base, rksh[7], 16);
        os.n_kh7_5 = 4;      /* 4 x 256 x 256 = 262,144 Online1 entries */
        os.n_kh7_9 = 4;      /* 4 x 256 x 256 = 262,144 Online2 probes */
        os.n_kh7_0_rec = 256;

        s_table_t S;
        S.cap = (uint32_t)(os.n_kh7_5 * 256 * 256);
        S.nodes = (s_node_t *)malloc((size_t)S.cap * sizeof(s_node_t));
        assert(S.nodes != NULL);

        algorithm2_online1(P_w7h, &os, &S);
        online_stats_t st;
        algorithm2_online2(&H, P_pt, P_ct, P_w7h, &S, d_tgt, &os, mk, &st);

        if (a == a_hit) {
            assert(st.key_recovered == 1 && memcmp(st.recovered_mk, mk, 16) == 0);
            printf("  Coset ref a=%d (HIT): S_matches=%llu -> ell_surv=%llu -> low4_rej=%llu, "
                   "low4_surv=%llu -> H_matches=%llu -> 128-bit K_0 EXACTLY RECOVERED!\n",
                   a, (unsigned long long)st.s_matches, (unsigned long long)st.ell_survivors,
                   (unsigned long long)st.low4_rejected, (unsigned long long)st.low4_survivors,
                   (unsigned long long)st.h_matches);
        } else {
            assert(st.key_recovered == 0);
        }
        coset_recovered += st.key_recovered;
        coset_wrong += st.wrong_key_accepted;
        free(S.nodes);
    }
    printf("  Coset {32..39} summary : %d/8 recovered (only a=%d), wrong_keys_accepted=%d\n",
           coset_recovered, a_hit, coset_wrong);
    assert(coset_recovered == 1 && coset_wrong == 0);

    /* Also test 16 guesses of K_1[12] online (true + 15 wrong guesses) on a = a_hit */
    int k1_rec = 0, k1_wrong = 0;
    for (int dk1 = 0; dk1 < 16; dk1++) {
        uint8_t k1_g = (uint8_t)(rks[1][12] ^ (uint8_t)dk1);
        uint8_t Fg_pt[256][16], Fg_ct[256][16], Fg_w7h[256][16];
        online_index_full_deltaset(Q_pt, Q_ct, k0_d3, k1_g, Fg_pt, Fg_ct, Fg_w7h);

        uint8_t P_pt[32][16], P_ct[32][16], P_w7h[32][16];
        for (int i = 0; i < 32; i++) {
            memcpy(P_pt[i],  Fg_pt[a_hit ^ i],  16);
            memcpy(P_ct[i],  Fg_ct[a_hit ^ i],  16);
            memcpy(P_w7h[i], Fg_w7h[a_hit ^ i], 16);
        }
        online_slice_t os;
        memcpy(os.k0_d3, k0_d3, 4);
        os.k1_12 = k1_g;
        memcpy(os.kh7_base, rksh[7], 16);
        os.n_kh7_5 = 2;
        os.n_kh7_9 = 2;
        os.n_kh7_0_rec = 256;

        s_table_t S;
        S.cap = (uint32_t)(os.n_kh7_5 * 256 * 256);
        S.nodes = (s_node_t *)malloc((size_t)S.cap * sizeof(s_node_t));
        assert(S.nodes != NULL);

        algorithm2_online1(P_w7h, &os, &S);
        online_stats_t st;
        algorithm2_online2(&H, P_pt, P_ct, P_w7h, &S, d_tgt, &os, mk, &st);

        if (dk1 == 0) assert(st.key_recovered == 1);
        else          assert(st.key_recovered == 0);
        k1_rec   += st.key_recovered;
        k1_wrong += st.wrong_key_accepted;
        free(S.nodes);
    }
    printf("  Online K_1[12] sweep   : 16 guesses (1 true + 15 wrong) -> recovered=%d, wrong_accepted=%d\n",
           k1_rec, k1_wrong);
    assert(k1_rec == 1 && k1_wrong == 0);

    h_free(&H);
}

int main(void) {
    init_aes_tables();
    run_suite_all_256_references();
    run_suite_concrete_36bit_hit();
    printf("\nALL VERBATIM ALGORITHM 1 & ALGORITHM 2 CHECKS PASSED!\n");
    return 0;
}
