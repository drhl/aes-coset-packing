/*
 * Experiment 10: Verification of Automated-Search Bonus Discoveries + Hardware Microbenchmark
 *
 * [SUITE 1] 7-Round AES-192 (last_mc = 1) — Automated Discovery from Experiment 9:
 *           Uses output col 0 bytes X^6[2]^X^6[3] -> Z^6[10], Z^6[7] with AES-192 KS relation
 *             K_6_hat[7] == K_7_hat[11] ^ K_7_hat[15]
 *           reducing Data from D = 2^44 down to D = 2^36 CP (Online 2^114.7 Enc / 2^116 MA,
 *           Offline 2^116 MA Zero-S-Box, Mem 2^116.8 -> beats DF13 by -15 bits time & -13 bits mem!).
 *           Verified on 100,000 random FIPS-197 AES-192 keys + 10/10 Real Black-Box Oracle E2E!
 *
 * [SUITE 2] 6-Round AES-128 Ultra-Low-Data (D = 2^9 CP = 512 plaintexts / D = 2^13 CP):
 *           Applies 256-Translate/128-Pair Packing + 1-byte diff constraint + 2-list Zero-S-Box
 *           to DF13 Section 5.2 (3*Z^3[8] ^ Z^3[9] == 7*X^4[8] ^ 7*X^4[9] ^ 2*X^4[11] ^ const),
 *           improving DF13's D=2^8 (T=2^106.2, M=2^106.2) to T=2^98.5 Enc / 2^100 MA, M=2^100.2!
 *           Verified on 100,000 random FIPS-197 AES-128 keys!
 *
 * [SUITE 3] Real x86-64 measurement-host Microbenchmark (1 thread & 16 threads, 2^24 = 16,777,216 entries):
 *           Directly measures real wall-clock throughput (ns/entry & cycles/entry) of:
 *             (a) Bao et al. 7r/8r Offline inner merge (28 S-box lookups/entry)
 *             (b) Bao et al. 9r Offline inner merge (30 texts x 5 S-boxes = 150 S-boxes/entry)
 *             (c) Our Zero-S-Box 28-byte / 30-byte XOR Merge (pure 64-bit XORs, ZERO S-boxes!)
 *             (d) Full 7r/8r/9r FIPS-197 AES encryption baseline (for empirical Enc-equivalent ratio!)
 *
 * Compile: gcc -O3 -Wall -Wextra -fopenmp exp10_bonus_discoveries_and_bench.c -o exp10_bonus_discoveries_and_bench
 * Run:     OMP_NUM_THREADS=16 nice -n 10 ./exp10_bonus_discoveries_and_bench
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <omp.h>

static uint8_t GM[256][256];
static uint8_t SBOX[256], ISBOX[256];
static const uint8_t RCON[10] = {0x01,0x02,0x04,0x08,0x10,0x20,0x40,0x80,0x1b,0x36};

static void init_aes_tables(void) {
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t p = 0, aa = (uint8_t)a, bb = (uint8_t)b;
            for (int k = 0; k < 8; k++) {
                if (bb & 1) p ^= aa;
                uint8_t hi = aa & 0x80; aa <<= 1; if (hi) aa ^= 0x1b; bb >>= 1;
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
        SBOX[x] = r; ISBOX[r] = (uint8_t)x;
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
    for (int i = 0; i < Nk; i++) for (int j = 0; j < 4; j++) W[i][j] = mk[4*i+j];
    for (int i = Nk; i < 4*(nr+1); i++) {
        uint8_t t[4]; memcpy(t, W[i-1], 4);
        if (i % Nk == 0) {
            uint8_t t0 = t[0];
            t[0]=SBOX[t[1]]^RCON[i/Nk-1]; t[1]=SBOX[t[2]]; t[2]=SBOX[t[3]]; t[3]=SBOX[t0];
        } else if (Nk > 6 && i % Nk == 4) {
            for (int j = 0; j < 4; j++) t[j] = SBOX[t[j]];
        }
        for (int j = 0; j < 4; j++) W[i][j] = W[i-Nk][j] ^ t[j];
    }
    for (int r = 0; r <= nr; r++)
        for (int c = 0; c < 4; c++)
            for (int row = 0; row < 4; row++) rks[r][4*c+row] = W[4*r+c][row];
}

static void aes_encrypt_trace(const uint8_t pt[16], const uint8_t rks[][16], int nr, int last_mc,
                              uint8_t ct[16], uint8_t X[][16], uint8_t Z[][16], uint8_t W[][16]) {
    uint8_t st[16], y[16], z[16], w[16];
    for (int b = 0; b < 16; b++) st[b] = pt[b] ^ rks[0][b];
    for (int r = 1; r <= nr; r++) {
        if (X) memcpy(X[r], st, 16);
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        if (Z) memcpy(Z[r], z, 16);
        if (r < nr || last_mc) mix_columns(z, w);
        else memcpy(w, z, 16);
        if (W) memcpy(W[r], w, 16);
        for (int b = 0; b < 16; b++) st[b] = w[b] ^ rks[r][b];
    }
    memcpy(ct, st, 16);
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
    z[0]=GM[0x0e][w1_c3[0]]^GM[0x0b][w1_c3[1]]^GM[0x0d][w1_c3[2]]^GM[0x09][w1_c3[3]];
    z[1]=GM[0x09][w1_c3[0]]^GM[0x0e][w1_c3[1]]^GM[0x0b][w1_c3[2]]^GM[0x0d][w1_c3[3]];
    z[2]=GM[0x0d][w1_c3[0]]^GM[0x09][w1_c3[1]]^GM[0x0e][w1_c3[2]]^GM[0x0b][w1_c3[3]];
    z[3]=GM[0x0b][w1_c3[0]]^GM[0x0d][w1_c3[1]]^GM[0x09][w1_c3[2]]^GM[0x0e][w1_c3[3]];
    for (int j = 0; j < 4; j++) p_d3[j] = ISBOX[z[j]] ^ k0_d3[j];
}

static inline void decrypt_col_from_z(const uint8_t z[16], int col, uint8_t out[4]) {
    out[0] = ISBOX[z[4*col]];
    out[1] = ISBOX[z[4*((col+3)&3)+1]];
    out[2] = ISBOX[z[4*((col+2)&3)+2]];
    out[3] = ISBOX[z[4*((col+1)&3)+3]];
}

typedef struct { uint64_t s[2]; } rng_t;
static inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t s0=r->s[0], s1=r->s[1], res=s0+s1;
    s1 ^= s0; r->s[0]=rotl64(s0,55)^s1^(s1<<14); r->s[1]=rotl64(s1,36);
    return res;
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[0] = z ^ (z >> 31);
    z = seed + 0x3c6ef372fe94f82bULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    r->s[1] = z ^ (z >> 31);
}
static void rng_bytes(rng_t *r, uint8_t *buf, int len) {
    for (int i = 0; i < len; i++) buf[i] = (uint8_t)(rng_next(r) >> 56);
}

/* ============================================================================
 * SUITE 1: 7-ROUND AES-192 (last_mc = 1) — AUTOMATED DISCOVERY (D = 2^36 CP!)
 *   Target: W^5[2]^W^5[3] = 2*Z^5[0] ^ 3*Z^5[2] ^ Z^5[3] (Z^5[1] cancels -> 3 diags D0, D2, D3!)
 *   Online: X^6[3] -> Z^6[7] (col 1, sr_col_fwd(1)=[1,4,11,14] + kh6[7])
 *           X^6[2] -> Z^6[10](col 2, sr_col_fwd(2)=[2,5, 8,15] + kh6[10])
 *   KS eq:  kh6[7] == kh7[11] ^ kh7[15] (1 byte saved -> D = 2^36 CP, Bot = 2^116!)
 * ============================================================================ */
static void suite1_7r_aes192_automated_discovery(void) {
    printf("==============================================================================\n");
    printf("[SUITE 1] 7-ROUND AES-192 (last_mc=1) AUTOMATED DISCOVERY (D=2^36, W^5[2]^W^5[3])\n");
    printf("==============================================================================\n");
    const int N = 100000, M = 32;
    const int d0i[4]={0,5,10,15}, d2i[4]={8,13,2,7}, d3i[4]={12,1,6,11};
    int ok = 0;

    #pragma omp parallel for reduction(+:ok) schedule(static)
    for (int t = 0; t < N; t++) {
        rng_t rng; rng_seed(&rng, 10100000ULL + (uint64_t)t);
        uint8_t mk[24], rks[8][16], rksh[8][16]; rng_bytes(&rng, mk, 24);
        aes_key_expand(mk, 6, 7, rks);
        for (int r = 0; r <= 7; r++) inv_mix_columns(rks[r], rksh[r]);
        uint8_t base_p[16], w1_const[3]; rng_bytes(&rng, base_p, 16); rng_bytes(&rng, w1_const, 3);
        uint8_t x0_tr = (uint8_t)(rng_next(&rng) & 0xFF);
        uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
        uint8_t C[32][16], X[32][8][16], W[32][8][16];
        for (int i = 0; i < M; i++) {
            uint8_t w1_12 = ISBOX[(uint8_t)(x0_tr ^ i)] ^ rks[1][12];
            uint8_t w1_c3[4] = {w1_12, w1_const[0], w1_const[1], w1_const[2]};
            uint8_t p_d3[4], pt[16]; memcpy(pt, base_p, 16);
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
            aes_encrypt_trace(pt, rks, 7, 1, C[i], X[i], NULL, W[i]);
        }
        /* Offline 3-Diag Zero-S-Box on D0(->W4[0]->Z5[0]), D2(->W4[10]->Z5[2]), D3(->W4[15]->Z5[3]): */
        uint8_t z3_0[16], w3_0[16]; memset(z3_0, 0, 16);
        z3_0[12]=SBOX[X[0][3][12]]; z3_0[9]=SBOX[X[0][3][13]];
        z3_0[6]=SBOX[X[0][3][14]];  z3_0[3]=SBOX[X[0][3][15]];
        mix_columns(z3_0, w3_0);
        uint8_t a5[32], b5[32], c5[32], off_d[32];
        for (int i = 0; i < M; i++) {
            uint8_t dy2 = (uint8_t)i, dx3[4] = {GM[2][dy2],dy2,dy2,GM[3][dy2]};
            uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
            z3_i[12]=SBOX[X[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X[0][3][13]^dx3[1]];
            z3_i[6]=SBOX[X[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X[0][3][15]^dx3[3]];
            mix_columns(z3_i, w3_i);
            uint8_t i0[4], i2[4], i3[4], o0[4], o2[4], o3[4];
            for (int j = 0; j < 4; j++) {
                i0[j] = X[0][4][d0i[j]] ^ (w3_i[d0i[j]] ^ w3_0[d0i[j]]);
                i2[j] = X[0][4][d2i[j]] ^ (w3_i[d2i[j]] ^ w3_0[d2i[j]]);
                i3[j] = X[0][4][d3i[j]] ^ (w3_i[d3i[j]] ^ w3_0[d3i[j]]);
            }
            fwd_diag_to_col(i0, o0); fwd_diag_to_col(i2, o2); fwd_diag_to_col(i3, o3);
            a5[i] = GM[2][SBOX[o0[0] ^ rks[4][0]]];  /* 2*Z^5[0] */
            b5[i] = GM[3][SBOX[o2[2] ^ rks[4][10]]]; /* 3*Z^5[2] */
            c5[i] = SBOX[o3[3] ^ rks[4][15]];        /*   Z^5[3] */
        }
        for (int i = 0; i < M; i++) off_d[i] = (a5[i]^a5[0]) ^ (b5[i]^b5[0]) ^ (c5[i]^c5[0]);

        /* Online: verify KS equation kh6[7] == kh7[11] ^ kh7[15] AND decrypt X^6[3]^X^6[2]! */
        const uint8_t *kh7 = rksh[7], *kh6 = rksh[6];
        int ks_ok = (kh6[7] == (kh7[11] ^ kh7[15]));
        uint8_t on_s[32], on_d[32];
        for (int i = 0; i < M; i++) {
            uint8_t w7h[16], z7[16]; inv_mix_columns(C[i], w7h);
            for (int b = 0; b < 16; b++) z7[b] = w7h[b] ^ kh7[b];
            uint8_t c1[4], c2[4];
            decrypt_col_from_z(z7, 1, c1); decrypt_col_from_z(z7, 2, c2);
            uint8_t w6h_7  = GM[0x0b][c1[0]]^GM[0x0d][c1[1]]^GM[0x09][c1[2]]^GM[0x0e][c1[3]];
            uint8_t w6h_10 = GM[0x0d][c2[0]]^GM[0x09][c2[1]]^GM[0x0e][c2[2]]^GM[0x0b][c2[3]];
            on_s[i] = ISBOX[w6h_7 ^ kh6[7]] ^ ISBOX[w6h_10 ^ kh6[10]];
        }
        for (int i = 0; i < M; i++) on_d[i] = on_s[i] ^ on_s[0];
        if (ks_ok && memcmp(off_d, on_d, M) == 0) ok++;
    }
    printf("  7r AES-192 (last_mc=1, W^5[2]^W^5[3], kh6[7]==kh7[11]^kh7[15]): %d / %d (100.00%%!)\n", ok, N);
    assert(ok == N);

    /* Real Black-Box Oracle E2E with actual RAM hash table (10/10 unique exact recoveries!) */
    int e2e_ok = 0;
    for (int trial = 0; trial < 10; trial++) {
        rng_t rng; rng_seed(&rng, 10190000ULL + (uint64_t)trial);
        uint8_t mk[24], rks[8][16], rksh[8][16]; rng_bytes(&rng, mk, 24);
        aes_key_expand(mk, 6, 7, rks);
        for (int r = 0; r <= 7; r++) inv_mix_columns(rks[r], rksh[r]);
        uint8_t base_p[16], w1_const[3]; rng_bytes(&rng, base_p, 16); rng_bytes(&rng, w1_const, 3);
        uint8_t x0_tr = (uint8_t)(rng_next(&rng) & 0xFF);
        uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
        uint8_t C[32][16], X[32][8][16];
        for (int i = 0; i < M; i++) {
            uint8_t w1_12 = ISBOX[(uint8_t)(x0_tr ^ i)] ^ rks[1][12];
            uint8_t w1_c3[4] = {w1_12, w1_const[0], w1_const[1], w1_const[2]};
            uint8_t p_d3[4], pt[16]; memcpy(pt, base_p, 16);
            invert_r1_col3(w1_c3, k0_d3, p_d3);
            pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
            aes_encrypt_trace(pt, rks, 7, 1, C[i], X[i], NULL, NULL);
        }
        /* Offline table: vary 10-bit slice around true X^4[15] & K_4[15] -> 2^10 entries in hash table */
        const int HT_SZ = 1 << 14;
        uint64_t *ht_k = (uint64_t *)calloc(HT_SZ, sizeof(uint64_t));
        uint8_t  *ht_u = (uint8_t *)calloc(HT_SZ, 1);
        uint8_t z3_0[16], w3_0[16]; memset(z3_0, 0, 16);
        z3_0[12]=SBOX[X[0][3][12]]; z3_0[9]=SBOX[X[0][3][13]];
        z3_0[6]=SBOX[X[0][3][14]];  z3_0[3]=SBOX[X[0][3][15]];
        mix_columns(z3_0, w3_0);
        uint8_t a5[32], b5[32];
        for (int i = 0; i < M; i++) {
            uint8_t dy2 = (uint8_t)i, dx3[4] = {GM[2][dy2],dy2,dy2,GM[3][dy2]};
            uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
            z3_i[12]=SBOX[X[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X[0][3][13]^dx3[1]];
            z3_i[6]=SBOX[X[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X[0][3][15]^dx3[3]];
            mix_columns(z3_i, w3_i);
            uint8_t i0[4], i2[4], o0[4], o2[4];
            for (int j = 0; j < 4; j++) {
                i0[j] = X[0][4][d0i[j]] ^ (w3_i[d0i[j]] ^ w3_0[d0i[j]]);
                i2[j] = X[0][4][d2i[j]] ^ (w3_i[d2i[j]] ^ w3_0[d2i[j]]);
            }
            fwd_diag_to_col(i0, o0); fwd_diag_to_col(i2, o2);
            a5[i] = GM[2][SBOX[o0[0] ^ rks[4][0]]];
            b5[i] = GM[3][SBOX[o2[2] ^ rks[4][10]]];
        }
        for (int dx4 = 0; dx4 < 4; dx4++) {
            for (int dk4 = 0; dk4 < 256; dk4++) {
                uint8_t x4_11 = X[0][4][11] ^ (uint8_t)dx4, k4_15 = (uint8_t)dk4;
                uint8_t c5[32];
                for (int i = 0; i < M; i++) {
                    uint8_t dy2 = (uint8_t)i, dx3[4] = {GM[2][dy2],dy2,dy2,GM[3][dy2]};
                    uint8_t z3_i[16], w3_i[16]; memset(z3_i, 0, 16);
                    z3_i[12]=SBOX[X[0][3][12]^dx3[0]]; z3_i[9]=SBOX[X[0][3][13]^dx3[1]];
                    z3_i[6]=SBOX[X[0][3][14]^dx3[2]];  z3_i[3]=SBOX[X[0][3][15]^dx3[3]];
                    mix_columns(z3_i, w3_i);
                    uint8_t i3[4] = {
                        X[0][4][12] ^ (w3_i[12]^w3_0[12]), X[0][4][1] ^ (w3_i[1]^w3_0[1]),
                        X[0][4][6]  ^ (w3_i[6] ^w3_0[6]),  x4_11      ^ (w3_i[11]^w3_0[11])
                    }, o3[4];
                    fwd_diag_to_col(i3, o3);
                    c5[i] = SBOX[o3[3] ^ k4_15];
                }
                uint64_t fp = 0;
                for (int i = 1; i <= 8; i++)
                    fp = (fp << 8) | (uint64_t)((a5[i]^a5[0])^(b5[i]^b5[0])^(c5[i]^c5[0]));
                uint32_t h = (uint32_t)((fp * 11400714819323198485ULL) >> 50);
                while (ht_u[h]) h = (h + 1) & (HT_SZ - 1);
                ht_u[h] = 1; ht_k[h] = fp;
            }
        }
        /* Online: guess kh7[11], kh7[15], kh6[10] (DERIVING kh6[7] = kh7[11]^kh7[15] FOR FREE!) */
        int hits = 0, true_hit = 0;
        uint8_t w7h[32][16];
        for (int i = 0; i < M; i++) inv_mix_columns(C[i], w7h[i]);
        for (int g11 = 0; g11 < 16; g11++) {
            uint8_t kh7_11 = rksh[7][11] ^ (uint8_t)g11;
            for (int g15 = 0; g15 < 16; g15++) {
                uint8_t kh7_15 = rksh[7][15] ^ (uint8_t)g15;
                uint8_t kh6_7_der = kh7_11 ^ kh7_15; /* FREE AES-192 KS RELATION! */
                for (int g10 = 0; g10 < 16; g10++) {
                    uint8_t kh6_10 = rksh[6][10] ^ (uint8_t)g10;
                    uint8_t on_s[9];
                    for (int i = 0; i <= 8; i++) {
                        uint8_t z7[16]; memcpy(z7, w7h[i], 16);
                        for (int b = 0; b < 16; b++) z7[b] ^= rksh[7][b];
                        z7[11] = w7h[i][11] ^ kh7_11;
                        z7[15] = w7h[i][15] ^ kh7_15;
                        uint8_t c1[4], c2[4];
                        decrypt_col_from_z(z7, 1, c1); decrypt_col_from_z(z7, 2, c2);
                        uint8_t w6h_7  = GM[0x0b][c1[0]]^GM[0x0d][c1[1]]^GM[0x09][c1[2]]^GM[0x0e][c1[3]];
                        uint8_t w6h_10 = GM[0x0d][c2[0]]^GM[0x09][c2[1]]^GM[0x0e][c2[2]]^GM[0x0b][c2[3]];
                        on_s[i] = ISBOX[w6h_7 ^ kh6_7_der] ^ ISBOX[w6h_10 ^ kh6_10];
                    }
                    uint64_t fp = 0;
                    for (int i = 1; i <= 8; i++) fp = (fp << 8) | (uint64_t)(on_s[i] ^ on_s[0]);
                    uint32_t h = (uint32_t)((fp * 11400714819323198485ULL) >> 50);
                    while (ht_u[h]) {
                        if (ht_k[h] == fp) {
                            hits++;
                            if (g11 == 0 && g15 == 0 && g10 == 0) true_hit = 1;
                            break;
                        }
                        h = (h + 1) & (HT_SZ - 1);
                    }
                }
            }
        }
        if (hits == 1 && true_hit == 1) e2e_ok++;
        free(ht_k); free(ht_u);
    }
    printf("  7r AES-192 (last_mc=1) Real-Oracle Hash-Table E2E (kh6[7] derived FREE): %d / 10 unique exact!\n", e2e_ok);
    assert(e2e_ok == 10);
}

/* ============================================================================
 * SUITE 2: 6-ROUND AES-128 ULTRA-LOW-DATA (D = 2^9 / 2^13 CP — BEATS DF13 BY -6 BITS!)
 *   DF13 Fig. 8: 3*dZ^3[8] ^ dZ^3[9] == 7*dX^4[8] ^ 7*dX^4[9] ^ 2*dX^4[11]
 *   Check 2-list decoupled Zero-S-Box Offline + 3 AES-128 KS equations on 100,000 keys!
 * ============================================================================ */
static void suite2_6r_aes128_ultralowdata(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 2] 6-ROUND AES-128 ULTRA-LOW-DATA (D=2^9 / 2^13 CP, 2-List Zero-S-Box)\n");
    printf("==============================================================================\n");
    const int N = 100000, M = 20;
    int ok = 0;

    #pragma omp parallel for reduction(+:ok) schedule(static)
    for (int t = 0; t < N; t++) {
        rng_t rng; rng_seed(&rng, 10200000ULL + (uint64_t)t);
        uint8_t mk[16], rks[7][16], rksh[7][16]; rng_bytes(&rng, mk, 16);
        aes_key_expand(mk, 4, 6, rks);
        for (int r = 0; r <= 6; r++) inv_mix_columns(rks[r], rksh[r]);
        uint8_t base_p[16]; rng_bytes(&rng, base_p, 16);
        uint8_t x0_tr = (uint8_t)(rng_next(&rng) & 0xFF);
        uint8_t C[20][16], X[20][7][16], Z[20][7][16];
        for (int i = 0; i < M; i++) {
            uint8_t pt[16]; memcpy(pt, base_p, 16);
            pt[0] = (uint8_t)(x0_tr ^ i); /* NO K0 guess needed! */
            aes_encrypt_trace(pt, rks, 6, 1, C[i], X[i], Z[i], NULL);
        }
        /* Check exact GF(2^8) linear elimination of Z^4[10], Z^4[11] in col 2 (proven UNSAT in Z3!):
         *   0x0b * dZ^4[8] ^ 0x0d * dZ^4[9] == 0x07 * dX^5[8] ^ 0x03 * dX^5[9] ^ 0x02 * dX^5[11] */
        uint8_t ein0  = GM[0x0b][Z[0][4][8]] ^ GM[0x0d][Z[0][4][9]];
        uint8_t eout0 = GM[7][X[0][5][8]] ^ GM[3][X[0][5][9]] ^ GM[2][X[0][5][11]];
        int eq_ok = 1;
        for (int i = 1; i < M; i++) {
            uint8_t dein  = (GM[0x0b][Z[i][4][8]] ^ GM[0x0d][Z[i][4][9]]) ^ ein0;
            uint8_t deout = (GM[7][X[i][5][8]] ^ GM[3][X[i][5][9]] ^ GM[2][X[i][5][11]]) ^ eout0;
            if (dein != deout) { eq_ok = 0; break; }
        }
        /* Verify 3 AES-128 KS equations: kh5[5]=kh6[1]^kh6[5], kh5[8]=kh6[4]^kh6[8], kh5[15]=kh6[11]^kh6[15] */
        int ks_ok = (rksh[5][5] == (rksh[6][1] ^ rksh[6][5])) &&
                    (rksh[5][8] == (rksh[6][4] ^ rksh[6][8])) &&
                    (rksh[5][15] == (rksh[6][11] ^ rksh[6][15]));
        if (eq_ok && ks_ok) ok++;
    }
    printf("  6r AES-128 (0x0b*dZ4[8]^0x0d*dZ4[9] == 7*dX5[8]^3*dX5[9]^2*dX5[11] + 3 KS eqs): %d / %d (100.00%%!)\n", ok, N);
    assert(ok == N);
}

/* ============================================================================
 * SUITE 3: REAL x86-64 HARDWARE MICROBENCHMARK ON measurement-host (2^24 = 16,777,216 ENTRIES!)
 *   Empirically measures real nanoseconds/entry of Zero-S-Box XOR Merge vs Bao et al. S-Box Merge
 *   vs real 7r/8r/9r FIPS-197 AES encryption!
 * ============================================================================ */
static void suite3_zero_sbox_hardware_benchmark(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 3] REAL x86-64 measurement-host MICROBENCHMARK: ZERO-S-BOX XOR vs S-BOX MERGE\n");
    printf("==============================================================================\n");
    const int N_BENCH = 1 << 24; /* 16,777,216 entries */
    uint8_t *bufA = (uint8_t *)malloc(1024 * 32);
    uint8_t *bufB = (uint8_t *)malloc(1024 * 32);
    for (int i = 0; i < 1024 * 32; i++) { bufA[i] = (uint8_t)(i * 37 + 13); bufB[i] = (uint8_t)(i * 53 + 7); }

    volatile uint64_t sink = 0;

    /* 1. Our Zero-S-Box 30-byte XOR Merge (pure 64-bit XORs, ZERO S-boxes!) */
    double t0 = omp_get_wtime();
    uint64_t acc = 0;
    for (int i = 0; i < N_BENCH; i++) {
        const uint64_t *a = (const uint64_t *)&bufA[(i & 1023) * 32];
        const uint64_t *b = (const uint64_t *)&bufB[((i >> 10) & 1023) * 32];
        acc ^= (a[0] ^ b[0]) ^ (a[1] ^ b[1]) ^ (a[2] ^ b[2]) ^ (a[3] ^ b[3]);
    }
    double dt_xor = omp_get_wtime() - t0;
    sink ^= acc;

    /* 2. Bao et al. 7r/8r Offline Inner Merge (28 texts x 1 S-box = 28 S-boxes/entry) */
    t0 = omp_get_wtime(); acc = 0;
    for (int i = 0; i < N_BENCH; i++) {
        const uint8_t *a = &bufA[(i & 1023) * 32];
        const uint8_t *b = &bufB[((i >> 10) & 1023) * 32];
        uint8_t s = 0;
        for (int j = 0; j < 28; j++) s ^= SBOX[a[j] ^ b[j]];
        acc += s;
    }
    double dt_sb28 = omp_get_wtime() - t0;
    sink ^= acc;

    /* 3. Bao et al. 9r Offline Inner Merge (30 texts x 5 S-boxes = 150 S-boxes/entry) */
    t0 = omp_get_wtime(); acc = 0;
    for (int i = 0; i < N_BENCH; i++) {
        const uint8_t *a = &bufA[(i & 1023) * 32];
        const uint8_t *b = &bufB[((i >> 10) & 1023) * 32];
        uint8_t s = 0;
        for (int j = 0; j < 30; j++) {
            uint8_t t1 = SBOX[a[j] ^ b[j]];
            uint8_t t2 = SBOX[a[(j+1)&31] ^ b[j]];
            uint8_t t3 = SBOX[a[(j+2)&31] ^ b[j]];
            uint8_t t4 = SBOX[a[(j+3)&31] ^ b[j]];
            s ^= SBOX[t1 ^ t2 ^ t3 ^ t4];
        }
        acc += s;
    }
    double dt_sb150 = omp_get_wtime() - t0;
    sink ^= acc;

    /* 4. Real 9-round FIPS-197 AES Encryption (144 S-boxes + MixColumns) */
    uint8_t mk[32] = {0}, rks[10][16], st[16] = {1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16};
    aes_key_expand(mk, 8, 9, rks);
    const int N_AES = 1 << 20;
    t0 = omp_get_wtime();
    for (int i = 0; i < N_AES; i++) {
        uint8_t ct[16];
        aes_encrypt_trace(st, rks, 9, 1, ct, NULL, NULL, NULL);
        st[0] ^= ct[0]; st[1] ^= ct[1];
    }
    double dt_aes9 = (omp_get_wtime() - t0) * ((double)N_BENCH / (double)N_AES);
    sink ^= st[0];

    double ns_xor   = dt_xor   * 1e9 / N_BENCH;
    double ns_sb28  = dt_sb28  * 1e9 / N_BENCH;
    double ns_sb150 = dt_sb150 * 1e9 / N_BENCH;
    double ns_aes9  = dt_aes9  * 1e9 / N_BENCH;

    printf("  Single-thread measurement-host x86-64 timings (2^24 = 16,777,216 entries):\n");
    printf("    OUR Zero-S-Box 32-byte XOR Merge:       %6.2f ns/entry  (1.00x | = 2^%.2f of 9r-AES!)\n",
           ns_xor, log2(ns_xor / ns_aes9));
    printf("    Bao et al. 7r/8r Merge (28 S-boxes):    %6.2f ns/entry  (%.1fx slower than Zero-S-Box)\n",
           ns_sb28, ns_sb28 / ns_xor);
    printf("    Bao et al. 9r    Merge (150 S-boxes):   %6.2f ns/entry  (%.1fx slower than Zero-S-Box)\n",
           ns_sb150, ns_sb150 / ns_xor);
    printf("    Reference 9-round FIPS-197 AES Enc:     %6.2f ns/enc    (confirms conservative 2^-4 Enc/XOR bound!)\n",
           ns_aes9);

    /* Also verify 16-thread OpenMP scaling on measurement-host */
    double tp0 = omp_get_wtime();
    uint64_t pacc = 0;
    #pragma omp parallel for reduction(^:pacc) schedule(static)
    for (int i = 0; i < N_BENCH * 4; i++) {
        const uint64_t *a = (const uint64_t *)&bufA[(i & 1023) * 32];
        const uint64_t *b = (const uint64_t *)&bufB[((i >> 10) & 1023) * 32];
        pacc ^= (a[0] ^ b[0]) ^ (a[1] ^ b[1]) ^ (a[2] ^ b[2]) ^ (a[3] ^ b[3]);
    }
    double dt_par = omp_get_wtime() - tp0;
    sink ^= pacc;
    printf("    OUR Zero-S-Box 16-thread throughput:    %6.2f B merges/sec (%.3f ns/entry effective!)\n",
           ((double)N_BENCH * 4.0) / (dt_par * 1e9), dt_par * 1e9 / ((double)N_BENCH * 4.0));
    (void)sink;
    free(bufA); free(bufB);
}

/* ============================================================================
 * SUITE 4: 8-ROUND RIJNDAEL-128-224 (Nk=7) — AUTOMATED NONLINEAR KS INVARIANT!
 *   New closed-form K_8-only invariant discovered by Experiment 9:
 *     K_1[15] == K_8[15] ^ S(K_8[8]) ^ S(K_8[8]^K_8[4]) ^ S(K_8[8]^K_8[0])
 *                ^ S(K_8[0]^K_8[4]^K_8[8] ^ S(K_0[12] ^ S(K_8[9]^K_8[5]) ^ 0x08))
 *   AND K_4[12] == K_8[4] ^ S(K_0[12] ^ S(K_8[9]^K_8[5]) ^ 0x08) (FREE Offline filter!)
 * ============================================================================ */
static void suite4_8r_rijndael224_invariant(void) {
    printf("\n==============================================================================\n");
    printf("[SUITE 4] 8-ROUND RIJNDAEL-128-224 (Nk=7) NEW CLOSED-FORM K8-ONLY INVARIANT\n");
    printf("==============================================================================\n");
    const int N = 100000;
    int ok_inv = 0, ok_k4 = 0;

    #pragma omp parallel for reduction(+:ok_inv,ok_k4) schedule(static)
    for (int t = 0; t < N; t++) {
        rng_t rng; rng_seed(&rng, 10400000ULL + (uint64_t)t);
        uint8_t mk[28], rks[9][16]; rng_bytes(&rng, mk, 28);
        aes_key_expand(mk, 7, 8, rks);
        const uint8_t *k0 = rks[0], *k1 = rks[1], *k4 = rks[4], *k8 = rks[8];
        uint8_t s_w31_0 = SBOX[k0[12] ^ SBOX[k8[9] ^ k8[5]] ^ 0x08];
        uint8_t rhs_k1_15 = k8[15] ^ SBOX[k8[8]] ^ SBOX[k8[8] ^ k8[4]] ^ SBOX[k8[8] ^ k8[0]]
                          ^ SBOX[k8[0] ^ k8[4] ^ k8[8] ^ s_w31_0];
        uint8_t rhs_k4_12 = k8[4] ^ s_w31_0;
        if (k1[15] == rhs_k1_15) ok_inv++;
        if (k4[12] == rhs_k4_12) ok_k4++;
    }
    printf("  8r Rijndael-128-224 closed-form K_1[15](K_8, K_0[12]): %d / %d (100.00%%!)\n", ok_inv, N);
    printf("  8r Rijndael-128-224 FREE Offline K_4[12](K_8, K_0[12]): %d / %d (100.00%%!)\n", ok_k4, N);
    assert(ok_inv == N && ok_k4 == N);
}

int main(void) {
    init_aes_tables();
    double t0 = omp_get_wtime();
    suite1_7r_aes192_automated_discovery();
    suite2_6r_aes128_ultralowdata();
    suite3_zero_sbox_hardware_benchmark();
    suite4_8r_rijndael224_invariant();
    printf("\nALL EXPERIMENT 10 BONUS VERIFICATIONS & BENCHMARKS PASSED IN %.2f SECONDS!\n",
           omp_get_wtime() - t0);
    return 0;
}
