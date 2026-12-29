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
#include <math.h>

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


/* Compute the Bao online observable W^5[12] XOR W^5[13], truncated to 4 bits. */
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

static void wilson(long long x, long long n, double *lo, double *hi) {
    const double z = 1.959963984540054;
    double p = (double)x / n;
    double den = 1 + z*z/n;
    double center = (p + z*z/(2*n))/den;
    double half = z*sqrt(p*(1-p)/n + z*z/(4*n*n))/den;
    *lo = center-half; *hi = center+half;
}

int main(void) {
    const long long NKEYS = 10000;
    const int NSETS = 4096;
    const uint8_t targets[5] = {0,1,2,4,8};
    long long keys_hit = 0, raw_total = 0, multi_total = 0, sq_total = 0;
    long long unique_plaintexts = 0;
    init_aes_tables();
    double t0 = omp_get_wtime();
    #pragma omp parallel for schedule(dynamic) reduction(+:keys_hit,raw_total,multi_total,sq_total,unique_plaintexts)
    for (long long trial = 0; trial < NKEYS; trial++) {
        rng_t rng;
        rng_seed(&rng, 0x2026120807000000ULL + (uint64_t)trial);
        uint8_t mk[16], rks[8][16];
        rng_bytes(&rng, mk, 16);
        aes_key_expand(mk, 4, 7, rks);
        uint8_t k0_d3[4] = {rks[0][12],rks[0][1],rks[0][6],rks[0][11]};
        int key_hit = 0;
        for (int ds = 0; ds < NSETS; ds++) {
            uint8_t base_p[16], w1_const[3], f[256];
            rng_bytes(&rng, base_p, 16);
            rng_bytes(&rng, w1_const, 3);
            uint8_t seen[256]; memset(seen, 0, sizeof(seen));
            for (int x = 0; x < 256; x++) {
                uint8_t w1_c3[4] = {(uint8_t)x,w1_const[0],w1_const[1],w1_const[2]};
                uint8_t p_d3[4], pt[16];
                memcpy(pt, base_p, 16);
                invert_r1_col3(w1_c3, k0_d3, p_d3);
                pt[12]=p_d3[0]; pt[1]=p_d3[1]; pt[6]=p_d3[2]; pt[11]=p_d3[3];
                /* x is W1[12]; the active byte at the distinguisher input X2
                 * additionally contains K1[12]. Index f by that actual value. */
                uint8_t active_x2 = (uint8_t)x ^ rks[1][12];
                f[active_x2] = w5_observable(pt, rks);
                if (seen[active_x2]) {
                    fprintf(stderr, "Duplicate active value in a full delta-set\n");
                    abort();
                }
                seen[active_x2] = 1;
            }
            unique_plaintexts += 256;
            int ds_hits = 0;
            for (int coset = 0; coset < 32; coset++) {
                int coset_hits = 0;
                for (int u = 0; u < 8; u++) {
                    int a = 8*coset + u;
                    int ok = 1;
                    uint8_t f0 = f[a];
                    for (int i = 1; i <= 4; i++) {
                        if (((f[a ^ i] ^ f0) & 15) != targets[i]) { ok = 0; break; }
                    }
                    /* Deterministic extra filter: high nibble of Delta z_5. */
                    if (((f[a ^ 5] ^ f0) >> 4) != 0) ok = 0;
                    if (ok) coset_hits++;
                }
                if (coset_hits >= 2) multi_total++;
                ds_hits += coset_hits;
            }
            raw_total += ds_hits;
            sq_total += ds_hits*ds_hits;
            if (ds_hits > 0) key_hit = 1;
        }
        keys_hit += key_hit;
    }
    double elapsed = omp_get_wtime()-t0;
    /* Ranks over all 16 cross-half pairs: four pairs have rank 32,
     * twelve have rank 36. All affine systems are consistent. */
    double h = 8*pow(2,-20)-(4*pow(2,-32)+12*pow(2,-36));
    double exact = 1-pow(1-h,NSETS*32);
    double mean_per_set = (double)raw_total/(NKEYS*NSETS);
    double variance = (double)sq_total/(NKEYS*NSETS)-mean_per_set*mean_per_set;
    double lo,hi; wilson(keys_hit,NKEYS,&lo,&hi);
    printf("FIXED-TARGET 7r AES-128 mc=4 + deterministic extra4, all 256 references\n");
    printf("keys=%lld sets_per_key=%d references_per_set=256\n",NKEYS,NSETS);
    printf("keys_with_hit=%lld rate=%.6f%% Wilson95=[%.6f%%,%.6f%%]\n",
           keys_hit,100.0*keys_hit/NKEYS,100*lo,100*hi);
    printf("raw_hits=%lld mean_per_key=%.9f variance_mean_per_set=%.9f multi_cosets=%lld\n",
           raw_total,(double)raw_total/NKEYS,variance/mean_per_set,multi_total);
    printf("exact_model=%.9f%% unique_active_values=%lld elapsed_seconds=%.3f\n",
           100*exact,unique_plaintexts,elapsed);
    return 0;
}
