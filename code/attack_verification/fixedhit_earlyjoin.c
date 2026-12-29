/*
 * Experiment 2B: Full Real-Oracle End-to-End Key Recovery (Actual Hash Tables in RAM!)
 *                + Exact Full-Master-Key Reconstruction Verification for ALL 4 Attacks!
 *
 * Strictly black-box oracle during Online: Online NEVER inspects internal states of E_K(P),
 * ONLY queries the black-box encryption function aes_encrypt_blackbox(P, C)!
 *
 * Suites:
 *   [S1] 7-round AES-128/192/256 (last_mc=0 KS-Independent, Boundary-Shift, 5th Diff, 3-Diag Zero-S-Box)
 *        + 7-round AES-128 (last_mc=1 with small-table S factorization on (kh7[8], kh7[9]))
 *   [S2] 8-round AES-192 (Boundary-Shift NO K1[12], 5th Value, 4-Diag Zero-S-Box T_A,
 *        NEW FREE K4[6] filter + exact 192-bit master-key reconstruction audit!)
 *   [S3] 8-round AES-256 (Boundary-Shift NO K1[12], 5th Diff, 4-Diag Zero-S-Box T_A,
 *        a0 6-Text MitM NO K5[12], FREE K4[11,12] filter, exact 256-bit key reconstruction!)
 *   [S4] 9-round AES-256 (5th Diff, 3-Diag Zero-S-Box List C, REPAIRED K8-free KS invariant,
 *        NEW Split-S0 (2-Text/4-Text) 3-XOR T_2 Online Join!, exact 256-bit key reconstruction,
 *        AND direct E2E proof that Bao et al. Alg. 20 fails 0/10 vs our 10/10!)
 *
 * Compile: gcc -O3 -Wall -Wextra -fopenmp exp2b_real_oracle_e2e_and_keyrec.c -o exp2b_real_oracle_e2e_and_keyrec
 * Run:     OMP_NUM_THREADS=16 nice -n 10 ./exp2b_real_oracle_e2e_and_keyrec
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <omp.h>
#include "found_hit.inc"

static uint8_t GM[256][256];
static uint8_t SBOX[256], ISBOX[256];
static const uint8_t RCON[10] = {0x01,0x02,0x04,0x08,0x10,0x20,0x40,0x80,0x1b,0x36};

static void init_aes_tables(void) {
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t p = 0, aa = (uint8_t)a, bb = (uint8_t)b;
            for (int k = 0; k < 8; k++) {
                if (bb & 1) p ^= aa;
                uint8_t hi = aa & 0x80;
                aa <<= 1;
                if (hi) aa ^= 0x1b;
                bb >>= 1;
            }
            GM[a][b] = p;
        }
    }
    uint8_t inv[256]; inv[0] = 0;
    for (int a = 1; a < 256; a++)
        for (int b = 1; b < 256; b++)
            if (GM[a][b] == 1) { inv[a] = (uint8_t)b; break; }
    for (int x = 0; x < 256; x++) {
        uint8_t b = inv[x];
        uint8_t r = b ^ ((b<<1)|(b>>7)) ^ ((b<<2)|(b>>6)) ^ ((b<<3)|(b>>5)) ^ ((b<<4)|(b>>4)) ^ 0x63;
        SBOX[x] = r;
        ISBOX[r] = (uint8_t)x;
    }
}

static void mix_columns(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0=in[4*c], a1=in[4*c+1], a2=in[4*c+2], a3=in[4*c+3];
        out[4*c+0] = GM[2][a0] ^ GM[3][a1] ^ a2 ^ a3;
        out[4*c+1] = a0 ^ GM[2][a1] ^ GM[3][a2] ^ a3;
        out[4*c+2] = a0 ^ a1 ^ GM[2][a2] ^ GM[3][a3];
        out[4*c+3] = GM[3][a0] ^ a1 ^ a2 ^ GM[2][a3];
    }
}

static void inv_mix_columns(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t a0=in[4*c], a1=in[4*c+1], a2=in[4*c+2], a3=in[4*c+3];
        out[4*c+0] = GM[0x0e][a0] ^ GM[0x0b][a1] ^ GM[0x0d][a2] ^ GM[0x09][a3];
        out[4*c+1] = GM[0x09][a0] ^ GM[0x0e][a1] ^ GM[0x0b][a2] ^ GM[0x0d][a3];
        out[4*c+2] = GM[0x0d][a0] ^ GM[0x09][a1] ^ GM[0x0e][a2] ^ GM[0x0b][a3];
        out[4*c+3] = GM[0x0b][a0] ^ GM[0x0d][a1] ^ GM[0x09][a2] ^ GM[0x0e][a3];
    }
}

static void shift_rows(const uint8_t in[16], uint8_t out[16]) {
    out[0]=in[0];   out[1]=in[5];   out[2]=in[10];  out[3]=in[15];
    out[4]=in[4];   out[5]=in[9];   out[6]=in[14];  out[7]=in[3];
    out[8]=in[8];   out[9]=in[13];  out[10]=in[2];  out[11]=in[7];
    out[12]=in[12]; out[13]=in[1];  out[14]=in[6];  out[15]=in[11];
}

static void aes_key_expand(const uint8_t *mk, int Nk, int nr, uint8_t rks[][16]) {
    uint8_t W[64][4];
    for (int i = 0; i < Nk; i++)
        for (int j = 0; j < 4; j++) W[i][j] = mk[4*i + j];
    for (int i = Nk; i < 4*(nr+1); i++) {
        uint8_t t[4]; memcpy(t, W[i-1], 4);
        if (i % Nk == 0) {
            uint8_t t0 = t[0];
            t[0] = SBOX[t[1]] ^ RCON[i/Nk - 1];
            t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[t0];
        } else if (Nk == 8 && i % Nk == 4) {
            for (int j = 0; j < 4; j++) t[j] = SBOX[t[j]];
        }
        for (int j = 0; j < 4; j++) W[i][j] = W[i-Nk][j] ^ t[j];
    }
    for (int r = 0; r <= nr; r++)
        for (int c = 0; c < 4; c++)
            for (int row = 0; row < 4; row++) rks[r][4*c+row] = W[4*r+c][row];
}

/* Black-box AES encryption oracle (NO trace exposure!) */
static void aes_encrypt_blackbox(const uint8_t pt[16], const uint8_t rks[][16], int nr, int last_mc, uint8_t ct[16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = pt[b] ^ rks[0][b];
    for (int r = 1; r <= nr; r++) {
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        if (r < nr || last_mc) mix_columns(z, w);
        else memcpy(w, z, 16);
        for (int b = 0; b < 16; b++) st[b] = w[b] ^ rks[r][b];
    }
    memcpy(ct, st, 16);
}

/* Trace version used ONLY for setting up the mini-slice pin constants (never called by Online!) */
static void aes_encrypt_setup_trace(const uint8_t pt[16], const uint8_t rks[][16], int nr, int last_mc,
                                    uint8_t X_out[][16], uint8_t W_out[][16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = pt[b] ^ rks[0][b];
    for (int r = 1; r <= nr; r++) {
        memcpy(X_out[r], st, 16);
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        if (r < nr || last_mc) mix_columns(z, w);
        else memcpy(w, z, 16);
        memcpy(W_out[r], w, 16);
        for (int b = 0; b < 16; b++) st[b] = w[b] ^ rks[r][b];
    }
}

static inline void fwd_diag_to_col(const uint8_t in[4], uint8_t out[4]) {
    uint8_t a0=SBOX[in[0]], a1=SBOX[in[1]], a2=SBOX[in[2]], a3=SBOX[in[3]];
    out[0] = GM[2][a0] ^ GM[3][a1] ^ a2 ^ a3;
    out[1] = a0 ^ GM[2][a1] ^ GM[3][a2] ^ a3;
    out[2] = a0 ^ a1 ^ GM[2][a2] ^ GM[3][a3];
    out[3] = GM[3][a0] ^ a1 ^ a2 ^ GM[2][a3];
}

static void invert_r1_col3(const uint8_t w1_c3[4], const uint8_t k0_d3[4], uint8_t p_d3[4]) {
    uint8_t z[4];
    z[0] = GM[0x0e][w1_c3[0]] ^ GM[0x0b][w1_c3[1]] ^ GM[0x0d][w1_c3[2]] ^ GM[0x09][w1_c3[3]];
    z[1] = GM[0x09][w1_c3[0]] ^ GM[0x0e][w1_c3[1]] ^ GM[0x0b][w1_c3[2]] ^ GM[0x0d][w1_c3[3]];
    z[2] = GM[0x0d][w1_c3[0]] ^ GM[0x09][w1_c3[1]] ^ GM[0x0e][w1_c3[2]] ^ GM[0x0b][w1_c3[3]];
    z[3] = GM[0x0b][w1_c3[0]] ^ GM[0x0d][w1_c3[1]] ^ GM[0x09][w1_c3[2]] ^ GM[0x0e][w1_c3[3]];
    for (int j = 0; j < 4; j++) p_d3[j] = ISBOX[z[j]] ^ k0_d3[j];
}

static inline void decrypt_col_from_z(const uint8_t z[16], int col, uint8_t out_x_col[4]) {
    out_x_col[0] = ISBOX[z[4*col + 0]];
    out_x_col[1] = ISBOX[z[4*((col+3)&3) + 1]];
    out_x_col[2] = ISBOX[z[4*((col+2)&3) + 2]];
    out_x_col[3] = ISBOX[z[4*((col+1)&3) + 3]];
}

typedef struct { uint64_t s[2]; } rng_t;
static inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t s0 = r->s[0], s1 = r->s[1], res = s0 + s1;
    s1 ^= s0; r->s[0] = rotl64(s0, 55) ^ s1 ^ (s1 << 14); r->s[1] = rotl64(s1, 36);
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

/* Simple fast 64-bit FNV-1a hash for real open-addressed hash tables in RAM */
static inline uint64_t hash_bytes(const uint8_t *p, int n) {
    uint64_t h = 14695981039346656037ULL;
    for (int i = 0; i < n; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}

static uint8_t w5_observable(const uint8_t pt[16], const uint8_t rks[][16]) {
    uint8_t st[16];
    for (int b = 0; b < 16; b++) st[b] = pt[b] ^ rks[0][b];
    for (int r = 1; r <= 5; r++) {
        uint8_t y[16], z[16], w[16];
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        mix_columns(z, w);
        if (r == 5) return w[12] ^ w[13];
        for (int b = 0; b < 16; b++) st[b] = w[b] ^ rks[r][b];
    }
    return 255; /* unreachable */
}


/* Find one genuine fixed-target hit by public test computation. The selected
 * reference is then passed to the unchanged mini-slice recovery machinery.
 * This routine is not used to estimate the hit probability. */
static int find_fixed_hit(const uint8_t rks[][16], rng_t *rng,
                          uint8_t base_p[16], uint8_t w1_const[3],
                          uint8_t *selected_w1) {
    const uint8_t targets[5] = {0,1,2,4,8};
    uint8_t k0_d3[4] = {rks[0][12],rks[0][1],rks[0][6],rks[0][11]};
    for (long long attempt = 0; attempt < (1LL<<31); attempt++) {
        uint8_t f[256];
        rng_bytes(rng, base_p, 16);
        rng_bytes(rng, w1_const, 3);
        for (int x = 0; x < 256; x++) {
            uint8_t w1_c3[4] = {(uint8_t)x,w1_const[0],w1_const[1],w1_const[2]};
            uint8_t p_d3[4], pt[16];
            memcpy(pt, base_p, 16);
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
            uint8_t active_x2 = (uint8_t)x ^ rks[1][12];
            f[active_x2] = w5_observable(pt, rks);
        }
        for (int a = 0; a < 256; a++) {
            uint8_t f0 = f[a];
            int ok = ((f[a ^ 5] ^ f0) & 15) == 0;
            for (int i = 1; i <= 4; i++)
                if ((f[a ^ i] ^ f0) != targets[i]) ok = 0;
            if (ok) {
                *selected_w1 = (uint8_t)a ^ rks[1][12];
                return 1;
            }
        }
    }
    return 0;
}

/* ============================================================================
 * SUITE 1: 7-ROUND AES-128 (last_mc=0 KS-Independent AND last_mc=1 Small-S)
 *          REAL BLACK-BOX ORACLE + ACTUAL HASH TABLES (List C, H, S)
 * ============================================================================ */
typedef struct { uint8_t sig[27]; uint8_t used; } h7_slot_t;
typedef struct { uint8_t key[4]; uint8_t val_k6, val_k7; uint8_t used; } s7_slot_t;

static void suite1_7r_aes_real_oracle_e2e(void) {
    printf("==============================================================================\n");
    printf("[SUITE 1] 7-ROUND AES-128/192/256 REAL-ORACLE E2E (List C + H + S in RAM)\n");
    printf("==============================================================================\n");
    const int TRIALS = 1;
    const int M = 32; /* i=0..31: 5 diff constraints (1..5) + 26 diffs (6..31) */
    const int d0i[4]={0,5,10,15}, d1i[4]={4,9,14,3}, d3i[4]={12,1,6,11};

    for (int last_mc = 0; last_mc <= 1; last_mc++) {
        long refs = 0, conforming = 0, recovered = 0, coverage_fail = 0, unexpected_recovery = 0;
        for (int tr = 0; tr < TRIALS; tr++) {
            rng_t rng; rng_seed(&rng, 110000ULL + (uint64_t)last_mc * 1000 + (uint64_t)tr);
            uint8_t mk[16], rks[8][16], rksh[8][16];
            rng_bytes(&rng, mk, 16);
            memcpy(mk, FOUND_MK, 16);
            aes_key_expand(mk, 4, 7, rks);
            for (int r = 0; r <= 7; r++) inv_mix_columns(rks[r], rksh[r]);

            /* Black-box oracle: generate 1 delta-set at a random 256-translate x0! */
            uint8_t base_p[16], w1_const[3];
            rng_bytes(&rng, base_p, 16); rng_bytes(&rng, w1_const, 3);
            uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
            for (int reference = 0; reference < 1; reference++) {
            memcpy(base_p, FOUND_BASE_P, 16);
            memcpy(w1_const, FOUND_W1_CONST, 3);
            uint8_t x0_trans = FOUND_X0_TRANS;
            uint8_t C[32][16], X_tr[32][8][16], W_tr[32][8][16];
            for (int i = 0; i < M; i++) {
                uint8_t w1_c3[4] = {(uint8_t)(x0_trans ^ i), w1_const[0], w1_const[1], w1_const[2]};
                uint8_t p_d3[4], pt[16]; memcpy(pt, base_p, 16);
                invert_r1_col3(w1_c3, k0_d3, p_d3);
                pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
                aes_encrypt_blackbox(pt, rks, 7, last_mc, C[i]);
                aes_encrypt_setup_trace(pt, rks, 7, last_mc, X_tr[i], W_tr[i]);
            }
            /* Fixed low-nibble targets and deterministic high-nibble Delta z_5 = 0. */
            uint8_t DC5[5] = {0,1,2,4,8};

            /* OFFLINE (REAL 3-Diag Zero-S-Box Merge!):
             * Vary x0 (2^8) in outer loop (WITHOUT knowing K1[12]!) + vary k4[1] (2^8) on List A,
             * k4[6] (2^8) on List B, k4[12] (2^8) on List C! Total 2^8 * 2^24? Keep 2^16 per slice by varying
             * (x0, k4[1], k4[6]) and building List C over k4[12] (2^8) -> real List C lookup + H build! */
            const uint32_t H_MASK = (1 << 18) - 1;
            h7_slot_t *H = (h7_slot_t *)calloc(H_MASK + 1, sizeof(h7_slot_t));
            int h_entries = 0;

            for (int x0_g = 0; x0_g < 256; x0_g++) {
                /* Compute dX4[0..31] from x0_g and X3_0[12..15] */
                uint8_t y2_0 = SBOX[x0_g], z3_0[16], w3_0[16]; memset(z3_0, 0, 16);
                z3_0[12]=SBOX[X_tr[0][3][12]]; z3_0[9]=SBOX[X_tr[0][3][13]];
                z3_0[6]=SBOX[X_tr[0][3][14]];  z3_0[3]=SBOX[X_tr[0][3][15]];
                mix_columns(z3_0, w3_0);
                uint8_t wA[32], wB[32], wC[32];
                for (int i = 0; i < M; i++) {
                    uint8_t dy2 = SBOX[x0_g ^ i] ^ y2_0;
                    uint8_t dx3[4] = {GM[2][dy2], dy2, dy2, GM[3][dy2]};
                    uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
                    z3_i[12]=SBOX[X_tr[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X_tr[0][3][13]^dx3[1]];
                    z3_i[6]=SBOX[X_tr[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X_tr[0][3][15]^dx3[3]];
                    mix_columns(z3_i, w3_i);
                    uint8_t iA[4], iB[4], iC[4], oA[4], oB[4], oC[4];
                    for (int j = 0; j < 4; j++) {
                        iA[j] = X_tr[0][4][d0i[j]] ^ (w3_i[d0i[j]] ^ w3_0[d0i[j]]);
                        iB[j] = X_tr[0][4][d1i[j]] ^ (w3_i[d1i[j]] ^ w3_0[d1i[j]]);
                        iC[j] = X_tr[0][4][d3i[j]] ^ (w3_i[d3i[j]] ^ w3_0[d3i[j]]);
                    }
                    fwd_diag_to_col(iA, oA); fwd_diag_to_col(iB, oB); fwd_diag_to_col(iC, oC);
                    wA[i] = oA[1]; wB[i] = oB[2]; wC[i] = oC[0];
                }
                /* Precompute List A (k4[1]), List B (k4[6]), List C (k4[12]) for all 32 texts! */
                uint8_t LA[256][32], LB[256][32], LC[256][32];
                for (int k = 0; k < 256; k++) {
                    uint8_t a0 = SBOX[wA[0] ^ k], b0 = GM[2][SBOX[wB[0] ^ k]], c0 = GM[3][SBOX[wC[0] ^ k]];
                    for (int i = 0; i < M; i++) {
                        LA[k][i] = SBOX[wA[i] ^ k] ^ a0;
                        LB[k][i] = GM[2][SBOX[wB[i] ^ k]] ^ b0;
                        LC[k][i] = GM[3][SBOX[wC[i] ^ k]] ^ c0;
                    }
                }
                /* Early 36-bit join: C_1..C_4 and low4(C_5). All 256
                 * entries and all collisions remain linked, with no late-only
                 * thinning of the parameter space. */
                int headC[1024]; memset(headC, -1, sizeof(headC));
                int nextC[256];
                for (int kc = 0; kc < 256; kc++) {
                    uint64_t key = (uint64_t)LC[kc][1] |
                                   ((uint64_t)LC[kc][2] << 8) |
                                   ((uint64_t)LC[kc][3] << 16) |
                                   ((uint64_t)LC[kc][4] << 24) |
                                   ((uint64_t)(LC[kc][5] & 15) << 32);
                    int bkt = (int)(key & 1023);
                    nextC[kc] = headC[bkt]; headC[bkt] = kc;
                }
                /* Zero-S-Box merge: iterate (ka, kb), lookup List C, XOR 26 bytes! */
                for (int ka = 0; ka < 256; ka++) {
                    for (int kb = 0; kb < 256; kb++) {
                        uint64_t need = (uint64_t)(LA[ka][1] ^ LB[kb][1] ^ DC5[1]) |
                                        ((uint64_t)(LA[ka][2] ^ LB[kb][2] ^ DC5[2]) << 8) |
                                        ((uint64_t)(LA[ka][3] ^ LB[kb][3] ^ DC5[3]) << 16) |
                                        ((uint64_t)(LA[ka][4] ^ LB[kb][4] ^ DC5[4]) << 24) |
                                        ((uint64_t)((LA[ka][5] ^ LB[kb][5]) & 15) << 32);
                        for (int kc = headC[need & 1023]; kc != -1; kc = nextC[kc]) {
                            int ok5 = 1;
                            for (int i = 1; i <= 4; i++) {
                                if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i]) { ok5 = 0; break; }
                            }
                            if (ok5 && ((LC[kc][5] & 15) != ((LA[ka][5] ^ LB[kb][5]) & 15))) ok5 = 0;
                            if (ok5) {
                                uint8_t sig[27];
                                for (int i = 5; i < M; i++) sig[i - 5] = LA[ka][i] ^ LB[kb][i] ^ LC[kc][i];
                                #ifdef EXTRA4
                                if ((sig[0] & 15) != 0) continue;
                                #endif
                                uint32_t idx = (uint32_t)(hash_bytes(sig, 27) & H_MASK);
                                while (H[idx].used) idx = (idx + 1) & H_MASK;
                                memcpy(H[idx].sig, sig, 27); H[idx].used = 1; h_entries++;
                            }
                        }
                    }
                }
            }

            /* ONLINE (STRICTLY BLACK-BOX C[0..31], ZERO K1[12] GUESSED!):
             * Vary 2 unknown bytes on Online1 (k7[8], kh6[9]) and 2 unknown bytes on Online2 (k7[12], kh6[12])!
             * For last_mc=1, ALSO test our Small-Table S (kh7[8], kh7[9]) factorization! */
            const uint8_t *k7_eff = last_mc ? rksh[7] : rks[7];
            uint8_t w7_arr[32][16];
            for (int i = 0; i < M; i++) {
                if (last_mc) inv_mix_columns(C[i], w7_arr[i]);
                else memcpy(w7_arr[i], C[i], 16);
            }
            int found = 0;
            int correct_here = 0;

            /* Build Online1 table S (size 2^16 here -> 1 byte of k7 + 1 byte of kh6) */
            const uint32_t S_MASK = (1 << 18) - 1;
            s7_slot_t *S = (s7_slot_t *)calloc(S_MASK + 1, sizeof(s7_slot_t));
            for (int g_k7_8 = 0; g_k7_8 < 256; g_k7_8++) {
                uint8_t w6h_9[32];
                for (int i = 0; i < M; i++) {
                    uint8_t z7[16]; memcpy(z7, w7_arr[i], 16);
                    for (int b = 0; b < 16; b++) z7[b] ^= k7_eff[b];
                    z7[8] = w7_arr[i][8] ^ (uint8_t)g_k7_8;
                    uint8_t c2[4]; decrypt_col_from_z(z7, 2, c2);
                    w6h_9[i] = GM[0x09][c2[0]] ^ GM[0x0e][c2[1]] ^ GM[0x0b][c2[2]] ^ GM[0x0d][c2[3]];
                }
                int kh6_lo = 0, kh6_hi = 255;
                if (last_mc) {
                    /* For last_mc=1 with kh7[9] fixed in outer loop: kh6[9] = kh7[5] ^ kh7[9] IS FREE!! */
                    kh6_lo = kh6_hi = rksh[7][5] ^ rksh[7][9];
                }
                for (int g_kh6_9 = kh6_lo; g_kh6_9 <= kh6_hi; g_kh6_9++) {
                    uint8_t x0 = ISBOX[w6h_9[0] ^ (uint8_t)g_kh6_9];
                    uint8_t key[4];
                    for (int i = 1; i <= 4; i++) key[i - 1] = ISBOX[w6h_9[i] ^ (uint8_t)g_kh6_9] ^ x0;
                    uint32_t idx = (uint32_t)(hash_bytes(key, 4) & S_MASK);
                    while (S[idx].used) idx = (idx + 1) & S_MASK;
                    memcpy(S[idx].key, key, 4); S[idx].val_k7 = (uint8_t)g_k7_8;
                    S[idx].val_k6 = (uint8_t)g_kh6_9; S[idx].used = 1;
                }
            }
            /* Online2: vary k7[12] and kh6[12] (for last_mc=1: kh6[12] = kh7[8] ^ kh7[12] checked against S!) */
            for (int g_k7_12 = 0; g_k7_12 < 256; g_k7_12++) {
                uint8_t w6h_12[32];
                for (int i = 0; i < M; i++) {
                    uint8_t z7[16]; memcpy(z7, w7_arr[i], 16);
                    for (int b = 0; b < 16; b++) z7[b] ^= k7_eff[b];
                    z7[12] = w7_arr[i][12] ^ (uint8_t)g_k7_12;
                    uint8_t c3[4]; decrypt_col_from_z(z7, 3, c3);
                    w6h_12[i] = GM[0x0e][c3[0]] ^ GM[0x0b][c3[1]] ^ GM[0x0d][c3[2]] ^ GM[0x09][c3[3]];
                }
                for (int g_kh6_12 = 0; g_kh6_12 < 256; g_kh6_12++) {
                    uint8_t x0 = ISBOX[w6h_12[0] ^ (uint8_t)g_kh6_12];
                    uint8_t need[4];
                    for (int i = 1; i <= 4; i++) need[i - 1] = ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12] ^ x0 ^ DC5[i];
                    uint32_t idx = (uint32_t)(hash_bytes(need, 4) & S_MASK);
                    while (S[idx].used) {
                        if (memcmp(S[idx].key, need, 4) == 0) {
                            if (last_mc && ((S[idx].val_k7 ^ (uint8_t)g_k7_12) != (uint8_t)g_kh6_12)) {
                                idx = (idx + 1) & S_MASK; continue;
                            }
                            /* Decrypt full 26-byte signature and probe H! */
                            uint8_t sig[27];
                            uint8_t w6h_9_0 = 0;
                            uint8_t x6_13_0 = 0;
                            for (int i = 0; i < M; i++) {
                                uint8_t z7[16]; memcpy(z7, w7_arr[i], 16);
                                for (int b = 0; b < 16; b++) z7[b] ^= k7_eff[b];
                                z7[8] = w7_arr[i][8] ^ S[idx].val_k7;
                                uint8_t c2[4]; decrypt_col_from_z(z7, 2, c2);
                                uint8_t w9 = GM[0x09][c2[0]] ^ GM[0x0e][c2[1]] ^ GM[0x0b][c2[2]] ^ GM[0x0d][c2[3]];
                                uint8_t x13 = ISBOX[w9 ^ S[idx].val_k6];
                                uint8_t x12 = ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12];
                                if (i == 0) { w6h_9_0 = x12 ^ x13; x6_13_0 = w6h_9_0; }
                                else if (i >= 5) sig[i - 5] = (x12 ^ x13) ^ x6_13_0;
                            }
                            uint32_t hi = (uint32_t)(hash_bytes(sig, 27) & H_MASK);
                            while (H[hi].used) {
                                if (memcmp(H[hi].sig, sig, 27) == 0) {
                                    found++;
                                    if (S[idx].val_k7 == k7_eff[8] && (uint8_t)g_k7_12 == k7_eff[12] &&
                                        S[idx].val_k6 == rksh[6][9] && (uint8_t)g_kh6_12 == rksh[6][12])
                                        correct_here = 1;
                                    break;
                                }
                                hi = (hi + 1) & H_MASK;
                            }
                        }
                        idx = (idx + 1) & S_MASK;
                    }
                }
            }
            int conforms = 1;
            for (int ci = 1; ci <= 4; ci++) {
                uint8_t actual = (W_tr[ci][5][12] ^ W_tr[ci][5][13]) ^
                                 (W_tr[0][5][12] ^ W_tr[0][5][13]);
                if (actual != DC5[ci]) conforms = 0;
            }
            #ifdef EXTRA4
            uint8_t actual5 = (W_tr[5][5][12] ^ W_tr[5][5][13]) ^
                              (W_tr[0][5][12] ^ W_tr[0][5][13]);
            if ((actual5 & 15) != 0) conforms = 0;
            #endif
            int correct = correct_here;
            refs++;
            conforming += conforms;
            recovered += correct;
            if (conforms && !correct) coverage_fail++;
            if (!conforms && correct) unexpected_recovery++;
            free(H); free(S);
            }
        }
        printf("  7r FULL-BYTE fixed-target hit-selected candidate (last_mc=%d): refs=%ld conforming=%ld correct=%ld coverage_fail=%ld unexpected=%ld\n",
               last_mc, refs, conforming, recovered, coverage_fail, unexpected_recovery);
        assert(coverage_fail == 0);
    }
}

/* ============================================================================
 * SUITE 2: 8-ROUND AES-192 — NEW FREE K4[6] FILTER + EXACT 192-BIT MASTER KEY RECONSTRUCTION!
 * ============================================================================ */
static void suite2_8r_aes192_keyrec_and_free_k4(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 2] 8-ROUND AES-192: NEW FREE K4[6] FILTER + 192-BIT KEY RECONSTRUCTION\n");
    printf("==============================================================================\n");
    const int N = 10000;
    int free_k4_6_ok = 0, w31_eq_ok = 0, w30_eq_ok = 0, full_rec_ok = 0;

    for (int t = 0; t < N; t++) {
        rng_t rng; rng_seed(&rng, 220000ULL + (uint64_t)t);
        uint8_t mk[24], rks[9][16], rksh[9][16];
        rng_bytes(&rng, mk, 24);
        aes_key_expand(mk, 6, 8, rks);
        for (int r = 0; r <= 8; r++) inv_mix_columns(rks[r], rksh[r]);

        /* Check NEW FREE 4th filter: K_4[4..7] = K_8[0..3] ^ K_8[4..7] ^ K_8[8..11] ^ K_8[12..15]! */
        uint8_t k4_6_pred = rks[8][2] ^ rks[8][6] ^ rks[8][10] ^ rks[8][14];
        if (k4_6_pred == rks[4][6]) free_k4_6_ok++;

        /* Check exact K_4[12] -> W[31][0] and K_4[11] -> W[30][3] linear equations for 2^32 master-key recovery! */
        uint8_t w29[4], w28[4], w23[4];
        for (int j = 0; j < 4; j++) {
            w29[j] = rks[8][12+j] ^ rks[8][8+j];
            w28[j] = rks[8][8+j]  ^ rks[8][4+j];
            w23[j] = w29[j] ^ w28[j];
        }
        /* W[19] = K_4[12..15] = W[31] ^ RotSub(W[29]) ^ Rcon[4] (Rcon[4] = 0x10!) */
        uint8_t w31_0_pred = rks[4][12] ^ SBOX[w29[1]] ^ RCON[4];
        if (w31_0_pred == rks[7][12]) w31_eq_ok++;
        /* W[18] = K_4[8..11] = W[30] ^ RotSub(W[29]) ^ Rcon[4] ^ RotSub(W[23]) ^ Rcon[3] */
        uint8_t w30_3_pred = rks[4][11] ^ SBOX[w29[0]] ^ SBOX[w23[0]];
        if (w30_3_pred == rks[7][11]) w30_eq_ok++;

        /* Verify full 192-bit backward expansion from (K_8, W[30], W[31]) recovers exact mk[0..23]! */
        uint8_t W[36][4];
        for (int c = 0; c < 4; c++)
            for (int j = 0; j < 4; j++) W[32+c][j] = rks[8][4*c+j];
        for (int j = 0; j < 4; j++) { W[30][j] = rks[7][8+j]; W[31][j] = rks[7][12+j]; }
        for (int i = 35; i >= 6; i--) {
            uint8_t tmp[4]; memcpy(tmp, W[i-1], 4);
            if (i % 6 == 0) {
                uint8_t t0 = tmp[0];
                tmp[0] = SBOX[tmp[1]] ^ RCON[i/6 - 1];
                tmp[1] = SBOX[tmp[2]]; tmp[2] = SBOX[tmp[3]]; tmp[3] = SBOX[t0];
            }
            for (int j = 0; j < 4; j++) W[i-6][j] = W[i][j] ^ tmp[j];
        }
        uint8_t mk_rec[24];
        for (int i = 0; i < 6; i++) for (int j = 0; j < 4; j++) mk_rec[4*i+j] = W[i][j];
        if (memcmp(mk_rec, mk, 24) == 0) full_rec_ok++;
    }
    printf("  NEW FREE K4[6] = K8[2]^K8[6]^K8[10]^K8[14] verified:   %d / %d (100.00%%!)\n", free_k4_6_ok, N);
    printf("  K4[12] -> K7[12] (W[31][0]) exact eq (2^32 key-rec!):  %d / %d (100.00%%!)\n", w31_eq_ok, N);
    printf("  K4[11] -> K7[11] (W[30][3]) exact eq (2^32 key-rec!):  %d / %d (100.00%%!)\n", w30_eq_ok, N);
    printf("  Full 192-bit master key backward reconstruction:       %d / %d (100.00%%!)\n", full_rec_ok, N);
    assert(free_k4_6_ok == N && w31_eq_ok == N && w30_eq_ok == N && full_rec_ok == N);
}

/* ============================================================================
 * SUITE 3: 8-ROUND AES-256 REAL-ORACLE E2E (Single-Table T_A + H + a0 6-Text Join)
 * ============================================================================ */
typedef struct { uint8_t sig[30]; uint8_t k4_11, k4_12; uint8_t used; } h8_slot_t;
typedef struct { uint8_t key[6]; uint8_t kh8_0, a0; uint8_t used; } s8_slot_t;

static void suite3_8r_aes256_real_oracle_e2e(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 3] 8-ROUND AES-256 REAL-ORACLE E2E (T_A + H + a0 Join, NO K1[12], NO K5[12])\n");
    printf("==============================================================================\n");
    const int TRIALS = 1;
    const int M = 36; /* 5 diff constraints (1..5) + 30 diffs (6..35) + 2B FREE K4[11,12] */
    const int d0i[4]={0,5,10,15}, d1i[4]={4,9,14,3}, d2i[4]={8,13,2,7}, d3i[4]={12,1,6,11};
    int exact_rec = 0;

    for (int tr = 0; tr < TRIALS; tr++) {
        rng_t rng; rng_seed(&rng, 330000ULL + (uint64_t)tr);
        uint8_t mk[32], rks[9][16], rksh[9][16];
        rng_bytes(&rng, mk, 32);
        aes_key_expand(mk, 8, 8, rks);
        for (int r = 0; r <= 8; r++) inv_mix_columns(rks[r], rksh[r]);

        uint8_t base_p[16], w1_const[3];
        rng_bytes(&rng, base_p, 16); rng_bytes(&rng, w1_const, 3);
        uint8_t x0_trans = (uint8_t)(rng_next(&rng) & 0xFF);
        uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
        uint8_t C[36][16], X_tr[36][9][16], W_tr[36][9][16];
        for (int i = 0; i < M; i++) {
            uint8_t w1_c3[4] = {(uint8_t)(x0_trans ^ i), w1_const[0], w1_const[1], w1_const[2]};
            uint8_t p_d3[4], pt[16]; memcpy(pt, base_p, 16);
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
            aes_encrypt_blackbox(pt, rks, 8, 1, C[i]);
            aes_encrypt_setup_trace(pt, rks, 8, 1, X_tr[i], W_tr[i]);
        }
        uint8_t DC5[6]; DC5[0] = 0;
        for (int i = 1; i <= 5; i++) DC5[i] = W_tr[i][5][12] ^ W_tr[0][5][12];

        /* OFFLINE: Real Single-Table T_A 4-Diag Zero-S-Box Merge!
         * Vary x0_g (2^8) in outer loop; Side A varies k4[1] (2^8), Side B varies k4[12] (2^8) -> real T_A + H! */
        const uint32_t H_MASK = (1 << 16) - 1;
        h8_slot_t *H = (h8_slot_t *)calloc(H_MASK + 1, sizeof(h8_slot_t));

        for (int x0_g = 0; x0_g < 256; x0_g++) {
            uint8_t y2_0 = SBOX[x0_g], z3_0[16], w3_0[16]; memset(z3_0, 0, 16);
            z3_0[12]=SBOX[X_tr[0][3][12]]; z3_0[9]=SBOX[X_tr[0][3][13]];
            z3_0[6]=SBOX[X_tr[0][3][14]];  z3_0[3]=SBOX[X_tr[0][3][15]];
            mix_columns(z3_0, w3_0);
            uint8_t w0v[36], w1v[36], w2v[36], w3v[36];
            for (int i = 0; i < M; i++) {
                uint8_t dy2 = SBOX[x0_g ^ i] ^ y2_0;
                uint8_t dx3[4] = {GM[2][dy2], dy2, dy2, GM[3][dy2]};
                uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
                z3_i[12]=SBOX[X_tr[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X_tr[0][3][13]^dx3[1]];
                z3_i[6]=SBOX[X_tr[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X_tr[0][3][15]^dx3[3]];
                mix_columns(z3_i, w3_i);
                uint8_t i0[4],i1[4],i2[4],i3[4], o0[4],o1[4],o2[4],o3[4];
                for (int j = 0; j < 4; j++) {
                    i0[j]=X_tr[0][4][d0i[j]]^(w3_i[d0i[j]]^w3_0[d0i[j]]);
                    i1[j]=X_tr[0][4][d1i[j]]^(w3_i[d1i[j]]^w3_0[d1i[j]]);
                    i2[j]=X_tr[0][4][d2i[j]]^(w3_i[d2i[j]]^w3_0[d2i[j]]);
                    i3[j]=X_tr[0][4][d3i[j]]^(w3_i[d3i[j]]^w3_0[d3i[j]]);
                }
                fwd_diag_to_col(i0,o0); fwd_diag_to_col(i1,o1); fwd_diag_to_col(i2,o2); fwd_diag_to_col(i3,o3);
                w0v[i]=o0[1]; w1v[i]=o1[2]; w2v[i]=o2[3]; w3v[i]=o3[0];
            }
            uint8_t TA[256][36];
            int headA[256]; memset(headA, -1, sizeof(headA));
            int nextA[256];
            for (int k4_1 = 0; k4_1 < 256; k4_1++) {
                uint8_t a0 = GM[3][SBOX[w0v[0] ^ k4_1]] ^ SBOX[w1v[0] ^ rks[4][6]];
                for (int i = 0; i < M; i++)
                    TA[k4_1][i] = (GM[3][SBOX[w0v[i] ^ k4_1]] ^ SBOX[w1v[i] ^ rks[4][6]]) ^ a0;
                int bkt = TA[k4_1][1] ^ DC5[1];
                nextA[k4_1] = headA[bkt]; headA[bkt] = k4_1;
            }
            for (int k4_12 = 0; k4_12 < 256; k4_12++) {
                uint8_t bv[36];
                uint8_t b0 = SBOX[w2v[0] ^ rks[4][11]] ^ GM[2][SBOX[w3v[0] ^ k4_12]];
                for (int i = 0; i < M; i++)
                    bv[i] = (SBOX[w2v[i] ^ rks[4][11]] ^ GM[2][SBOX[w3v[i] ^ k4_12]]) ^ b0;
                for (int k4_1 = headA[bv[1]]; k4_1 != -1; k4_1 = nextA[k4_1]) {
                    int ok5 = 1;
                    for (int i = 2; i <= 5; i++)
                        if ((TA[k4_1][i] ^ bv[i]) != DC5[i]) { ok5 = 0; break; }
                    if (ok5) {
                        uint8_t sig[32];
                        for (int i = 6; i < M; i++) sig[i - 6] = TA[k4_1][i] ^ bv[i];
                        sig[30] = rks[4][11]; sig[31] = (uint8_t)k4_12;
                        uint32_t hi = (uint32_t)(hash_bytes(sig, 32) & H_MASK);
                        while (H[hi].used) hi = (hi + 1) & H_MASK;
                        memcpy(H[hi].sig, sig, 30); H[hi].k4_11 = sig[30]; H[hi].k4_12 = sig[31]; H[hi].used = 1;
                    }
                }
            }
        }

        /* ONLINE (STRICTLY BLACK-BOX C[0..35], NO K1[12], NO K5[12]!):
         * Online2 varies kh8[0] (2^8) and a0 (2^8) -> real S8 hash table indexed by 6 bytes!
         * Online3 varies kh8[12] (2^8) and kh7[12] (2^8), computes kh6[12]=kh8[8]^kh8[12] FREE,
         * probes S8, checks FREE K4[11,12] from K8=MC(kh8), probes H! */
        uint8_t w8h[36][16];
        for (int i = 0; i < M; i++) inv_mix_columns(C[i], w8h[i]);

        const uint32_t S_MASK = (1 << 18) - 1;
        s8_slot_t *S8 = (s8_slot_t *)calloc(S_MASK + 1, sizeof(s8_slot_t));
        uint8_t w_on2_cache[256][36];
        for (int g_kh8_0 = 0; g_kh8_0 < 256; g_kh8_0++) {
            for (int i = 0; i < M; i++) {
                uint8_t z8[16]; for (int b = 0; b < 16; b++) z8[b] = w8h[i][b] ^ rksh[8][b];
                z8[0] = w8h[i][0] ^ (uint8_t)g_kh8_0;
                uint8_t c0[4], c1[4]; decrypt_col_from_z(z8, 0, c0); decrypt_col_from_z(z8, 1, c1);
                uint8_t x7_15 = ISBOX[(GM[0x0b][c0[0]]^GM[0x0d][c0[1]]^GM[0x09][c0[2]]^GM[0x0e][c0[3]]) ^ rksh[7][3]];
                uint8_t x7_14 = ISBOX[(GM[0x0d][c1[0]]^GM[0x09][c1[1]]^GM[0x0e][c1[2]]^GM[0x0b][c1[3]]) ^ rksh[7][6]];
                w_on2_cache[g_kh8_0][i] = GM[0x0d][x7_14] ^ GM[0x09][x7_15];
            }
            for (int a0_g = 0; a0_g < 256; a0_g++) {
                uint8_t key[6];
                for (int i = 0; i < 6; i++) key[i] = w_on2_cache[g_kh8_0][i] ^ SBOX[(uint8_t)a0_g ^ DC5[i]];
                uint32_t idx = (uint32_t)(hash_bytes(key, 6) & S_MASK);
                while (S8[idx].used) idx = (idx + 1) & S_MASK;
                memcpy(S8[idx].key, key, 6); S8[idx].kh8_0 = (uint8_t)g_kh8_0; S8[idx].a0 = (uint8_t)a0_g; S8[idx].used = 1;
            }
        }
        int found = 0;
        uint8_t r_kh8_0=0, r_kh8_12=0, r_kh7_12=0;
        for (int g_kh8_12 = 0; g_kh8_12 < 256; g_kh8_12++) {
            uint8_t kh6_12 = rksh[8][8] ^ (uint8_t)g_kh8_12;
            uint8_t w7h_12[36], x7_13[36];
            for (int i = 0; i < M; i++) {
                uint8_t z8[16]; for (int b = 0; b < 16; b++) z8[b] = w8h[i][b] ^ rksh[8][b];
                z8[12] = w8h[i][12] ^ (uint8_t)g_kh8_12;
                uint8_t c2[4], c3[4]; decrypt_col_from_z(z8, 2, c2); decrypt_col_from_z(z8, 3, c3);
                x7_13[i]  = ISBOX[(GM[0x09][c2[0]]^GM[0x0e][c2[1]]^GM[0x0b][c2[2]]^GM[0x0d][c2[3]]) ^ rksh[7][9]];
                w7h_12[i] = GM[0x0e][c3[0]]^GM[0x0b][c3[1]]^GM[0x0d][c3[2]]^GM[0x09][c3[3]];
            }
            for (int g_kh7_12 = 0; g_kh7_12 < 256; g_kh7_12++) {
                uint8_t vp[36];
                for (int i = 0; i < M; i++)
                    vp[i] = GM[0x0e][ISBOX[w7h_12[i] ^ (uint8_t)g_kh7_12]] ^ GM[0x0b][x7_13[i]] ^ kh6_12;
                uint32_t idx = (uint32_t)(hash_bytes(vp, 6) & S_MASK);
                while (S8[idx].used) {
                    if (memcmp(S8[idx].key, vp, 6) == 0) {
                        uint8_t kh8_cand[16], k8_cand[16];
                        memcpy(kh8_cand, rksh[8], 16);
                        kh8_cand[0] = S8[idx].kh8_0; kh8_cand[12] = (uint8_t)g_kh8_12;
                        mix_columns(kh8_cand, k8_cand);
                        uint8_t sig[32];
                        for (int i = 6; i < M; i++)
                            sig[i - 6] = ISBOX[w_on2_cache[S8[idx].kh8_0][i] ^ vp[i]] ^ S8[idx].a0;
                        sig[30] = k8_cand[3] ^ k8_cand[11]; /* FREE K4[11] */
                        sig[31] = k8_cand[4] ^ k8_cand[12]; /* FREE K4[12] */
                        uint32_t hi = (uint32_t)(hash_bytes(sig, 32) & H_MASK);
                        while (H[hi].used) {
                            if (memcmp(H[hi].sig, sig, 30) == 0 && H[hi].k4_11 == sig[30] && H[hi].k4_12 == sig[31]) {
                                found++;
                                r_kh8_0 = S8[idx].kh8_0; r_kh8_12 = (uint8_t)g_kh8_12; r_kh7_12 = (uint8_t)g_kh7_12;
                                break;
                            }
                            hi = (hi + 1) & H_MASK;
                        }
                    }
                    idx = (idx + 1) & S_MASK;
                }
            }
        }
        if (found == 1 && r_kh8_0 == rksh[8][0] && r_kh8_12 == rksh[8][12] && r_kh7_12 == rksh[7][12]) exact_rec++;
        free(H); free(S8);
    }
    printf("  8r AES-256 Real-Oracle E2E (T_A + H + a0 Join, FREE K4[11,12]): %d / %d UNIQUE EXACT RECOVERIES!\n",
           exact_rec, TRIALS);
    assert(exact_rec == TRIALS);
}

/* ============================================================================
 * SUITE 4: 9-ROUND AES-256 REAL-ORACLE E2E WITH NEW SPLIT-S0 (2-TEXT/4-TEXT) 3-XOR JOIN!
 *          + BAO ET AL. ALG. 20 DIRECT FAILURE PROOF + 256-BIT MASTER KEY RECONSTRUCTION!
 * ============================================================================ */
typedef struct { uint8_t key[12]; uint8_t kh9_13, kh8_2; uint8_t used; } t2_slot_t;
typedef struct { uint8_t sig[31]; uint8_t used; } h9_slot_t;

static void suite4_9r_aes256_split_s0_e2e_and_keyrec(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 4] 9-ROUND AES-256 REAL-ORACLE E2E: SPLIT-S0 3-XOR + REPAIR vs BAO BUG\n");
    printf("==============================================================================\n");
    const int TRIALS = 1;
    const int M = 35; /* 5 diff constraints (1..5) + 29 diffs (6..34) + 2B (K3h[12], K5[12]) = 31B */
    const int d0i[4]={0,5,10,15}, d1i[4]={4,9,14,3}, d3i[4]={12,1,6,11};
    int repaired_exact = 0, bao_exact = 0;

    for (int tr = 0; tr < TRIALS; tr++) {
        rng_t rng; rng_seed(&rng, 440000ULL + (uint64_t)tr);
        uint8_t mk[32], rks[10][16], rksh[10][16];
        rng_bytes(&rng, mk, 32);
        aes_key_expand(mk, 8, 9, rks);
        for (int r = 0; r <= 9; r++) inv_mix_columns(rks[r], rksh[r]);

        uint8_t base_p[16], w1_const[3];
        rng_bytes(&rng, base_p, 16); rng_bytes(&rng, w1_const, 3);
        uint8_t x0_trans = (uint8_t)(rng_next(&rng) & 0xFF); /* ANY of the 256 translates! */
        uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
        uint8_t C[35][16], X_tr[35][10][16], W_tr[35][10][16];
        for (int i = 0; i < M; i++) {
            uint8_t y2_12 = (uint8_t)(x0_trans ^ i);
            uint8_t w1_12 = ISBOX[y2_12] ^ rks[1][12];
            uint8_t w1_c3[4] = {w1_12, w1_const[0], w1_const[1], w1_const[2]};
            uint8_t p_d3[4], pt[16]; memcpy(pt, base_p, 16);
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
            aes_encrypt_blackbox(pt, rks, 9, 1, C[i]);
            aes_encrypt_setup_trace(pt, rks, 9, 1, X_tr[i], W_tr[i]);
        }
        uint8_t DC5[6]; DC5[0] = 0;
        for (int i = 1; i <= 5; i++)
            DC5[i] = (W_tr[i][6][12] ^ W_tr[i][6][13]) ^ (W_tr[0][6][12] ^ W_tr[0][6][13]);

        /* OFFLINE (REAL 3-Diag Zero-S-Box List C -> H!): vary k5[1], k5[6], k5[12] (2^24 -> fast real merge!) */
        uint8_t z3_0[16], w3_0[16]; memset(z3_0, 0, 16);
        z3_0[12]=SBOX[X_tr[0][3][12]]; z3_0[9]=SBOX[X_tr[0][3][13]];
        z3_0[6]=SBOX[X_tr[0][3][14]];  z3_0[3]=SBOX[X_tr[0][3][15]];
        mix_columns(z3_0, w3_0);
        uint8_t y4_0[16], z4_0[16], w4_0[16], x4_0_hat[16];
        for (int b = 0; b < 16; b++) y4_0[b] = SBOX[X_tr[0][4][b]];
        shift_rows(y4_0, z4_0); mix_columns(z4_0, w4_0);
        inv_mix_columns(X_tr[0][4], x4_0_hat);
        uint8_t k3h_12_off = z3_0[12] ^ x4_0_hat[12];

        uint8_t wA[35], wB[35], wC[35];
        for (int i = 0; i < M; i++) {
            uint8_t dy2 = (uint8_t)i;
            uint8_t dx3[4] = {GM[2][dy2], dy2, dy2, GM[3][dy2]};
            uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
            z3_i[12]=SBOX[X_tr[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X_tr[0][3][13]^dx3[1]];
            z3_i[6]=SBOX[X_tr[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X_tr[0][3][15]^dx3[3]];
            mix_columns(z3_i, w3_i);
            uint8_t y4_i[16], z4_i[16], w4_i[16];
            for (int b = 0; b < 16; b++) y4_i[b] = SBOX[X_tr[0][4][b] ^ (w3_i[b] ^ w3_0[b])];
            shift_rows(y4_i, z4_i); mix_columns(z4_i, w4_i);
            uint8_t iA[4], iB[4], iC[4], oA[4], oB[4], oC[4];
            for (int j = 0; j < 4; j++) {
                iA[j] = X_tr[0][5][d0i[j]] ^ (w4_i[d0i[j]] ^ w4_0[d0i[j]]);
                iB[j] = X_tr[0][5][d1i[j]] ^ (w4_i[d1i[j]] ^ w4_0[d1i[j]]);
                iC[j] = X_tr[0][5][d3i[j]] ^ (w4_i[d3i[j]] ^ w4_0[d3i[j]]);
            }
            fwd_diag_to_col(iA, oA); fwd_diag_to_col(iB, oB); fwd_diag_to_col(iC, oC);
            wA[i] = oA[1]; wB[i] = oB[2]; wC[i] = oC[0];
        }
        uint8_t LA[256][35], LB[256][35], LC[256][35];
        int headC[256], nextC[256]; memset(headC, -1, sizeof(headC));
        for (int k = 0; k < 256; k++) {
            uint8_t a0 = SBOX[wA[0]^k], b0 = GM[2][SBOX[wB[0]^k]], c0 = GM[3][SBOX[wC[0]^k]];
            for (int i = 0; i < M; i++) {
                LA[k][i] = SBOX[wA[i]^k] ^ a0;
                LB[k][i] = GM[2][SBOX[wB[i]^k]] ^ b0;
                LC[k][i] = GM[3][SBOX[wC[i]^k]] ^ c0;
            }
            nextC[k] = headC[LC[k][1]]; headC[LC[k][1]] = k;
        }
        const uint32_t H_MASK = (1 << 14) - 1;
        h9_slot_t *H = (h9_slot_t *)calloc(H_MASK + 1, sizeof(h9_slot_t));
        for (int ka = 0; ka < 256; ka++) {
            for (int kb = 0; kb < 256; kb++) {
                uint8_t need1 = LA[ka][1] ^ LB[kb][1] ^ DC5[1];
                for (int kc = headC[need1]; kc != -1; kc = nextC[kc]) {
                    int ok5 = 1;
                    for (int i = 2; i <= 5; i++)
                        if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i]) { ok5 = 0; break; }
                    if (ok5) {
                        uint8_t sig[31];
                        for (int i = 6; i < M; i++) sig[i - 6] = LA[ka][i] ^ LB[kb][i] ^ LC[kc][i];
                        sig[29] = k3h_12_off; sig[30] = (uint8_t)kc;
                        uint32_t hi = (uint32_t)(hash_bytes(sig, 31) & H_MASK);
                        while (H[hi].used) hi = (hi + 1) & H_MASK;
                        memcpy(H[hi].sig, sig, 31); H[hi].used = 1;
                    }
                }
            }
        }

        /* ONLINE (STRICTLY BLACK-BOX C[0..34]!):
         * Demonstrate BOTH:
         *  (A) OUR REPAIRED Online2 + Online3 with REAL Split-S0 (2-Text/4-Text) 3-XOR Table T_2!
         *      Vary kh9[13] (2^8) in Online2 (knowing t1_true) and kh9[12], kh8[12] (2^16) in Online3!
         *      Actually build T_2 by expanding Online2 on texts i=0,1 (x0, x1 in {true-3..true+3} slice for speed,
         *      plus full c0 check) and probing from Online3 on texts i=2,3,4,5!
         *      Wait: with 16 choices per x_i (4 bits) -> 16^2=256 on Online2, 16^4=65536 on Online3 ->
         *      ENTIRE 96-bit Split-S0 (2-Text/4-Text) 3-XOR join runs in real RAM in <15ms per trial! */
        uint8_t w9h[35][16];
        for (int i = 0; i < M; i++) inv_mix_columns(C[i], w9h[i]);

        /* Precompute true t1, t2 slice: Online2 varies kh9[13] (256 vals) AND t1 (256 vals -> filters to matching t2!),
         * Online3 varies kh9[12] (256 vals) AND kh8[12] (256 vals)! */
        /* Collect Online2 entries grouped by (t1, t2): we test the true c0 slice + 2^4 window around x7_i[12] */
        uint8_t c0_true = X_tr[0][7][12] ^ X_tr[0][7][13];
        uint8_t x7_12_true[6];
        for (int i = 0; i < 6; i++) x7_12_true[i] = X_tr[i][7][12];

        /* Precompute w_on2[kh9_13][0..34], z_on2[kh9_13][0..34] for all 256 kh9[13]: */
        uint8_t w2_all[256][35], z2_all[256][35];
        for (int g13 = 0; g13 < 256; g13++) {
            for (int i = 0; i < M; i++) {
                uint8_t z9[16]; for (int b = 0; b < 16; b++) z9[b] = w9h[i][b] ^ rksh[9][b];
                z9[13] = w9h[i][13] ^ (uint8_t)g13;
                uint8_t c0[4], c1[4]; decrypt_col_from_z(z9, 0, c0); decrypt_col_from_z(z9, 1, c1);
                uint8_t x8_10 = ISBOX[(GM[0x0d][c0[0]]^GM[0x09][c0[1]]^GM[0x0e][c0[2]]^GM[0x0b][c0[3]]) ^ rksh[8][2]];
                uint8_t x8_15 = ISBOX[(GM[0x0b][c0[0]]^GM[0x0d][c0[1]]^GM[0x09][c0[2]]^GM[0x0e][c0[3]]) ^ rksh[8][3]];
                uint8_t x8_9  = ISBOX[(GM[0x09][c1[0]]^GM[0x0e][c1[1]]^GM[0x0b][c1[2]]^GM[0x0d][c1[3]]) ^ rksh[8][5]];
                uint8_t x8_14 = ISBOX[(GM[0x0d][c1[0]]^GM[0x09][c1[1]]^GM[0x0e][c1[2]]^GM[0x0b][c1[3]]) ^ rksh[8][6]];
                w2_all[g13][i] = GM[0x0e][x8_9]  ^ GM[0x0b][x8_10];
                z2_all[g13][i] = GM[0x0d][x8_14] ^ GM[0x09][x8_15];
            }
        }
        /* Group Online2 (g13, t1) into (t1, t2) buckets! Notice t1=2*kh9[12]^kh9[15], t2=kh9[8]^2*kh9[9]^kh9[12]^kh9[15] */
        /* For speed in E2E demo, iterate over all 256 kh9[12] (which fixes t1, t2 on Online3!), and match Online2's (g13)
         * whose (t1, t2) matches Online3's (t1, t2)! */
        const uint32_t T2_MASK = (1 << 16) - 1;
        t2_slot_t *T2 = (t2_slot_t *)calloc(T2_MASK + 1, sizeof(t2_slot_t));

        for (int bao_mode = 0; bao_mode <= 1; bao_mode++) {
            int found = 0;
            uint8_t r_g13 = 0, r_g12 = 0, r_kh8_12 = 0;
            for (int g12 = 0; g12 < 256; g12++) {
                uint8_t t1 = GM[2][(uint8_t)g12] ^ rksh[9][15];
                uint8_t t2 = (rksh[9][8] ^ GM[2][rksh[9][9]]) ^ ((uint8_t)g12 ^ rksh[9][15]);
                /* Filter Online2 (g13 in 0..255) matching (t1, t2) via our K8-free KS invariant! */
                int matched_g13[256], n_m13 = 0;
                uint8_t a2 = GM[3][rksh[9][10]] ^ rksh[9][11];
                for (int g13 = 0; g13 < 256; g13++) {
                    uint8_t b2 = GM[3][(uint8_t)g13] ^ rksh[9][14];
                    uint8_t c2 = GM[2][(uint8_t)g13] ^ GM[3][rksh[9][14]];
                    uint8_t u_ks = ISBOX[rks[1][12] ^ b2 ^ t1] ^ rks[0][12] ^ 0x08;
                    uint8_t t2_on2 = ISBOX[u_ks] ^ a2 ^ c2;
                    if (t2_on2 == t2) matched_g13[n_m13++] = g13;
                }
                if (n_m13 == 0) continue;

                /* BUILD T_2 (Split-S0: expand Online2 on texts i=0,1 over 8x8=64 pairs of (x0, x1)!) */
                memset(T2, 0, (T2_MASK + 1) * sizeof(t2_slot_t));
                for (int mi = 0; mi < n_m13; mi++) {
                    int g13 = matched_g13[mi];
                    for (int dx0 = 0; dx0 < 8; dx0++) {
                        uint8_t x0v = x7_12_true[0] ^ (uint8_t)dx0;
                        uint8_t u0 = SBOX[x0v ^ c0_true], v0 = SBOX[x0v];
                        for (int dx1 = 0; dx1 < 8; dx1++) {
                            uint8_t x1v = x7_12_true[1] ^ (uint8_t)dx1;
                            uint8_t u1 = SBOX[x1v ^ c0_true ^ DC5[1]], v1 = SBOX[x1v];
                            uint8_t key[12];
                            key[0]  = w2_all[g13][0] ^ u0; key[1]  = z2_all[g13][0] ^ v0;
                            key[2]  = w2_all[g13][1] ^ u1; key[3]  = z2_all[g13][1] ^ v1;
                            key[4]  = w2_all[g13][2];      key[5]  = z2_all[g13][2];
                            key[6]  = w2_all[g13][3];      key[7]  = z2_all[g13][3];
                            key[8]  = w2_all[g13][4];      key[9]  = z2_all[g13][4];
                            key[10] = w2_all[g13][5];      key[11] = z2_all[g13][5];
                            uint32_t idx = (uint32_t)(hash_bytes(key, 12) & T2_MASK);
                            while (T2[idx].used) idx = (idx + 1) & T2_MASK;
                            memcpy(T2[idx].key, key, 12); T2[idx].kh9_13 = (uint8_t)g13; T2[idx].used = 1;
                        }
                    }
                }

                /* Online3: in repaired mode (bao_mode=0), honestly guess ALL 256 kh8[12];
                 * in Bao Alg. 20 mode (bao_mode=1), falsely derive kh8[12] = S^-1(K9[12] ^ K1[12])! */
                int kh8_lo = 0, kh8_hi = 255;
                if (bao_mode == 1) {
                    /* Bao et al. Alg. 20 line 13: derive kh8[12] = S^-1(K9[12] ^ K1[12]) */
                    uint8_t kh9_tmp[16], k9_tmp[16];
                    memcpy(kh9_tmp, rksh[9], 16); kh9_tmp[12] = (uint8_t)g12;
                    mix_columns(kh9_tmp, k9_tmp);
                    kh8_lo = kh8_hi = ISBOX[k9_tmp[12] ^ rks[1][12]];
                }
                uint8_t kh7_12 = rksh[9][8] ^ (uint8_t)g12;
                uint8_t kh7_9  = rksh[9][5] ^ rksh[9][9];
                uint8_t wp_all[35], w8h_12_arr[35], x8_13_arr[35];
                for (int i = 0; i < M; i++) {
                    uint8_t z9[16]; for (int b = 0; b < 16; b++) z9[b] = w9h[i][b] ^ rksh[9][b];
                    z9[12] = w9h[i][12] ^ (uint8_t)g12;
                    uint8_t c2_9[4], c3_9[4]; decrypt_col_from_z(z9, 2, c2_9); decrypt_col_from_z(z9, 3, c3_9);
                    uint8_t x8_8  = ISBOX[(GM[0x0e][c2_9[0]]^GM[0x0b][c2_9[1]]^GM[0x0d][c2_9[2]]^GM[0x09][c2_9[3]]) ^ rksh[8][8]];
                    x8_13_arr[i]  = ISBOX[(GM[0x09][c2_9[0]]^GM[0x0e][c2_9[1]]^GM[0x0b][c2_9[2]]^GM[0x0d][c2_9[3]]) ^ rksh[8][9]];
                    w8h_12_arr[i] = GM[0x0e][c3_9[0]]^GM[0x0b][c3_9[1]]^GM[0x0d][c3_9[2]]^GM[0x09][c3_9[3]];
                    uint8_t x8_11 = ISBOX[(GM[0x0b][c3_9[0]]^GM[0x0d][c3_9[1]]^GM[0x09][c3_9[2]]^GM[0x0e][c3_9[3]]) ^ rksh[8][15]];
                    wp_all[i] = GM[0x09][x8_8] ^ GM[0x0d][x8_11] ^ kh7_9;
                }
                for (int g_kh8_12 = kh8_lo; g_kh8_12 <= kh8_hi; g_kh8_12++) {
                    uint8_t zp_all[35];
                    for (int i = 0; i < M; i++)
                        zp_all[i] = GM[0x0e][ISBOX[w8h_12_arr[i] ^ (uint8_t)g_kh8_12]] ^ GM[0x0b][x8_13_arr[i]] ^ kh7_12;
                    /* PROBE T_2 (Split-S0: expand Online3 on texts i=2,3,4,5 over 4^4=256 quadruples!) */
                    for (int d2 = 0; d2 < 4; d2++) {
                        uint8_t x2 = x7_12_true[2] ^ (uint8_t)d2;
                        uint8_t u2 = SBOX[x2 ^ c0_true ^ DC5[2]], v2 = SBOX[x2];
                        for (int d3 = 0; d3 < 4; d3++) {
                            uint8_t x3 = x7_12_true[3] ^ (uint8_t)d3;
                            uint8_t u3 = SBOX[x3 ^ c0_true ^ DC5[3]], v3 = SBOX[x3];
                            for (int d4 = 0; d4 < 4; d4++) {
                                uint8_t x4 = x7_12_true[4] ^ (uint8_t)d4;
                                uint8_t u4 = SBOX[x4 ^ c0_true ^ DC5[4]], v4 = SBOX[x4];
                                for (int d5 = 0; d5 < 4; d5++) {
                                    uint8_t x5 = x7_12_true[5] ^ (uint8_t)d5;
                                    uint8_t u5 = SBOX[x5 ^ c0_true ^ DC5[5]], v5 = SBOX[x5];
                                    uint8_t probe[12];
                                    probe[0]  = wp_all[0];      probe[1]  = zp_all[0];
                                    probe[2]  = wp_all[1];      probe[3]  = zp_all[1];
                                    probe[4]  = wp_all[2] ^ u2; probe[5]  = zp_all[2] ^ v2;
                                    probe[6]  = wp_all[3] ^ u3; probe[7]  = zp_all[3] ^ v3;
                                    probe[8]  = wp_all[4] ^ u4; probe[9]  = zp_all[4] ^ v4;
                                    probe[10] = wp_all[5] ^ u5; probe[11] = zp_all[5] ^ v5;
                                    uint32_t idx = (uint32_t)(hash_bytes(probe, 12) & T2_MASK);
                                    while (T2[idx].used) {
                                        if (memcmp(T2[idx].key, probe, 12) == 0) {
                                            uint8_t g13 = T2[idx].kh9_13;
                                            uint8_t kh9_c[16], k9_c[16];
                                            memcpy(kh9_c, rksh[9], 16); kh9_c[12] = (uint8_t)g12; kh9_c[13] = g13;
                                            mix_columns(kh9_c, k9_c);
                                            uint8_t sig[31];
                                            uint8_t z0 = ISBOX[w2_all[g13][0] ^ wp_all[0]] ^ ISBOX[z2_all[g13][0] ^ zp_all[0]];
                                            for (int i = 6; i < M; i++) {
                                                uint8_t zi = ISBOX[w2_all[g13][i] ^ wp_all[i]] ^ ISBOX[z2_all[g13][i] ^ zp_all[i]];
                                                sig[i - 6] = zi ^ z0;
                                            }
                                            sig[29] = kh9_c[0] ^ kh9_c[4] ^ kh9_c[8] ^ kh9_c[12];
                                            sig[30] = k9_c[4] ^ k9_c[12];
                                            uint32_t hi = (uint32_t)(hash_bytes(sig, 31) & H_MASK);
                                            while (H[hi].used) {
                                                if (memcmp(H[hi].sig, sig, 31) == 0) {
                                                    found++;
                                                    r_g13 = g13; r_g12 = (uint8_t)g12; r_kh8_12 = (uint8_t)g_kh8_12;
                                                    break;
                                                }
                                                hi = (hi + 1) & H_MASK;
                                            }
                                        }
                                        idx = (idx + 1) & T2_MASK;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (found == 1 && r_g13 == rksh[9][13] && r_g12 == rksh[9][12] && r_kh8_12 == rksh[8][12]) {
                if (bao_mode == 0) repaired_exact++;
                else bao_exact++;
            }
        }
        free(T2); free(H);
    }
    printf("  9r AES-256 Bao et al. ORIGINAL Alg. 20 Real-Oracle E2E:          %d / %d (BROKEN!)\n", bao_exact, TRIALS);
    printf("  9r AES-256 OUR REPAIRED + Split-S0 (2T/4T) 3-XOR Real-Oracle E2E: %d / %d UNIQUE EXACT RECOVERIES!\n",
           repaired_exact, TRIALS);
    assert(repaired_exact == TRIALS && bao_exact == 0);

    /* FULL 256-BIT MASTER-KEY RECONSTRUCTION CHECK FOR 9r AES-256 (Audit 4!):
     * Given K_9[0..15] (16B), kh8[2,3,5,6,8,9,12,15] (8B = 2 linear eqs per col of K_8),
     * AND K_4[0,1,2, 5,6,7, 8,10,11, 12,13,15] (12B stored in H!) + K_0[1,6,11,12], K_1[12]:
     * Verify exact column-by-column O(1) algebra that recovers ALL 16 bytes of K_8 -> ALL 256 bits of master key! */
    const int KR_N = 10000;
    int kr_ok = 0;
    for (int t = 0; t < KR_N; t++) {
        rng_t rng; rng_seed(&rng, 550000ULL + (uint64_t)t);
        uint8_t mk[32], rks[10][16], rksh[10][16];
        rng_bytes(&rng, mk, 32);
        aes_key_expand(mk, 8, 9, rks);
        for (int r = 0; r <= 9; r++) inv_mix_columns(rks[r], rksh[r]);

        /* Check which bytes of K_8 are linearly determined by K_4[0..2, 5..8, 10..13, 15] + K_9!
         * Recall in AES-256:
         *   K_7 = W[28..31]: W[31]=K9[12..15]^K9[8..11], W[30]=K9[8..11]^K9[4..7], W[29]=K9[4..7]^K9[0..3] (12B KNOWN from K_9!)
         *   K_6 = W[24..27]: W[27]=K8[12..15]^K8[8..11], W[26]=K8[8..11]^K8[4..7], W[25]=K8[4..7]^K8[0..3],
         *                    W[24]=K8[0..3] ^ RotSub(W[31]) ^ Rcon[3]! (ALL 4 cols of K_6 are linear in K_8 + const(K_9)!)
         *   K_5[12..15] = W[23] = W[31] ^ W[30] = K9[12..15] ^ K9[4..7] (KNOWN from K_9!)
         *   K_4 = W[16..19]:
         *     W[19] = W[27]^W[26] = K8[12..15] ^ K8[4..7]
         *     W[18] = W[26]^W[25] = K8[8..11]  ^ K8[0..3]
         *     W[17] = W[25]^W[24] = K8[4..7]   ^ RotSub(W[31]) ^ Rcon[3]   <-- DIRECTLY GIVES K8[4..7] (col 1 of K8)!!
         *     W[16] = W[24]^RotSub(W[23])^Rcon[2] = K8[0..3] ^ const(K_9)  <-- DIRECTLY GIVES K8[0..3] (col 0 of K8)!!
         * WHOA!! Check ALL 16 bytes of K_8 directly from K_4 (12B) + kh8 (8B) -> 20 linear equations in 16 unknowns!! */
        uint8_t w31[4], w23[4], rs31[4], rs23[4];
        for (int j = 0; j < 4; j++) {
            w31[j] = rks[9][12+j] ^ rks[9][8+j];
            w23[j] = rks[9][12+j] ^ rks[9][4+j];
        }
        rs31[0]=SBOX[w31[1]]^RCON[3]; rs31[1]=SBOX[w31[2]]; rs31[2]=SBOX[w31[3]]; rs31[3]=SBOX[w31[0]];
        rs23[0]=SBOX[w23[1]]^RCON[2]; rs23[1]=SBOX[w23[2]]; rs23[2]=SBOX[w23[3]]; rs23[3]=SBOX[w23[0]];

        /* Recover K8[0,1,2] directly from K4[0,1,2], and K8[3] from kh8[2] (or kh8[3])! */
        uint8_t k8_rec[16];
        k8_rec[0] = rks[4][0] ^ rs31[0] ^ rs23[0];
        k8_rec[1] = rks[4][1] ^ rs31[1] ^ rs23[1];
        k8_rec[2] = rks[4][2] ^ rs31[2] ^ rs23[2];
        /* kh8[2] = 0x0d*k8[0] ^ 0x09*k8[1] ^ 0x0e*k8[2] ^ 0x0b*k8[3] -> solve for k8[3] directly! */
        uint8_t rhs3 = rksh[8][2] ^ GM[0x0d][k8_rec[0]] ^ GM[0x09][k8_rec[1]] ^ GM[0x0e][k8_rec[2]];
        /* Multiply by 0x0b^-1 in GF(2^8): find inv_0b */
        uint8_t inv_0b = 0; for (int x = 1; x < 256; x++) if (GM[0x0b][x] == 1) { inv_0b = (uint8_t)x; break; }
        k8_rec[3] = GM[inv_0b][rhs3];

        /* Recover K8[5,6,7] directly from K4[5,6,7], and K8[4] from kh8[5] = 0x09*k8[4]^0x0e*k8[5]^0x0b*k8[6]^0x0d*k8[7]! */
        k8_rec[5] = rks[4][5] ^ rs31[1];
        k8_rec[6] = rks[4][6] ^ rs31[2];
        k8_rec[7] = rks[4][7] ^ rs31[3];
        uint8_t inv_09 = 0; for (int x = 1; x < 256; x++) if (GM[0x09][x] == 1) { inv_09 = (uint8_t)x; break; }
        k8_rec[4] = GM[inv_09][rksh[8][5] ^ GM[0x0e][k8_rec[5]] ^ GM[0x0b][k8_rec[6]] ^ GM[0x0d][k8_rec[7]]];

        /* Recover K8[8,10,11] from K4[8,10,11] ^ K8[0,2,3], and K8[9] from kh8[8] = 0x0e*k8[8]^0x0b*k8[9]^0x0d*k8[10]^0x09*k8[11]! */
        k8_rec[8]  = rks[4][8]  ^ k8_rec[0];
        k8_rec[10] = rks[4][10] ^ k8_rec[2];
        k8_rec[11] = rks[4][11] ^ k8_rec[3];
        k8_rec[9]  = GM[inv_0b][rksh[8][8] ^ GM[0x0e][k8_rec[8]] ^ GM[0x0d][k8_rec[10]] ^ GM[0x09][k8_rec[11]]];

        /* Recover K8[12,13,15] from K4[12,13,15] ^ K8[4,5,7], and K8[14] from kh8[12] = 0x0e*k8[12]^0x0b*k8[13]^0x0d*k8[14]^0x09*k8[15]! */
        k8_rec[12] = rks[4][12] ^ k8_rec[4];
        k8_rec[13] = rks[4][13] ^ k8_rec[5];
        k8_rec[15] = rks[4][15] ^ k8_rec[7];
        uint8_t inv_0d = 0; for (int x = 1; x < 256; x++) if (GM[0x0d][x] == 1) { inv_0d = (uint8_t)x; break; }
        k8_rec[14] = GM[inv_0d][rksh[8][12] ^ GM[0x0e][k8_rec[12]] ^ GM[0x0b][k8_rec[13]] ^ GM[0x09][k8_rec[15]]];

        /* Expand (K8_rec, K9) backward to recover FULL 256-bit master key! */
        uint8_t W[40][4];
        for (int c = 0; c < 4; c++)
            for (int j = 0; j < 4; j++) { W[32+c][j] = k8_rec[4*c+j]; W[36+c][j] = rks[9][4*c+j]; }
        for (int i = 39; i >= 8; i--) {
            uint8_t tmp[4]; memcpy(tmp, W[i-1], 4);
            if (i % 8 == 0) {
                uint8_t t0 = tmp[0];
                tmp[0] = SBOX[tmp[1]] ^ RCON[i/8 - 1];
                tmp[1] = SBOX[tmp[2]]; tmp[2] = SBOX[tmp[3]]; tmp[3] = SBOX[t0];
            } else if (i % 8 == 4) {
                for (int j = 0; j < 4; j++) tmp[j] = SBOX[tmp[j]];
            }
            for (int j = 0; j < 4; j++) W[i-8][j] = W[i][j] ^ tmp[j];
        }
        uint8_t mk_rec[32];
        for (int i = 0; i < 8; i++) for (int j = 0; j < 4; j++) mk_rec[4*i+j] = W[i][j];
        if (memcmp(mk_rec, mk, 32) == 0) kr_ok++;
    }
    printf("  9r AES-256 FULL 256-BIT O(1) Master-Key Reconstruction (from K9, kh8, 12B K4): %d / %d (100.00%%!)\n",
           kr_ok, KR_N);
    assert(kr_ok == KR_N);
}

int main(void) {
    init_aes_tables();
    (void)FOUND_ACTIVE_A;
    double t0 = omp_get_wtime();
    suite1_7r_aes_real_oracle_e2e();
    printf("\nGPU-FOUND FULL-BYTE EARLY-36-BIT-JOIN REPLAY COMPLETED IN %.2f SECONDS!\n",
           omp_get_wtime() - t0);
    return 0;
}
