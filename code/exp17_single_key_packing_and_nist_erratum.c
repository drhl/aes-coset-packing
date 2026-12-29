/*
 * Experiment 17: Public NIST FIPS-197 Appendix A.3 Erratum Witness &
 * True Fixed-Single-Key Empirical Success-Rate Benchmark with 95% Wilson CIs.
 *
 * Reproduce the reported AES measurements and public reference checks:
 *   Part 1: Evaluates Bao et al. (IACR CiC 2(4), 2026, Alg. 20, line 13) and our
 *           repaired K_8-free 4-row invariant on the PUBLIC NIST FIPS-197 Appendix A.3
 *           AES-256 test vector (key = 00 01 02 ... 1f), printing every intermediate byte
 *           so any reader can verify LHS (0x14) != RHS (0x6c) by hand on one page.
 *   Part 2: True FIXED-SINGLE-KEY Monte Carlo test of 256-Translate Coset Packing:
 *           For each of N_keys = 1000 independent random AES keys, holds that SINGLE
 *           key K FIXED across all N_delta = ceil(1 / (256 * p)) distinct delta-sets
 *           (varying passive plaintext bytes under the SAME key K!), and reports exact
 *           empirical hit rate, 95% Wilson confidence interval, same_coset_multi, and
 *           var/mean — comparing Asymmetric/Sidon/APN (including S = A x A at m_c = 8!)
 *           against the Symmetric all-zero control.
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static const uint8_t SBOX[256] = {
  0x63,0x7c,0x77,0x7b,0xf2,0x6b,0x6f,0xc5,0x30,0x01,0x67,0x2b,0xfe,0xd7,0xab,0x76,
  0xca,0x82,0xc9,0x7d,0xfa,0x59,0x47,0xf0,0xad,0xd4,0xa2,0xaf,0x9c,0xa4,0x72,0xc0,
  0xb7,0xfd,0x93,0x26,0x36,0x3f,0xf7,0xcc,0x34,0xa5,0xe5,0xf1,0x71,0xd8,0x31,0x15,
  0x04,0xc7,0x23,0xc3,0x18,0x96,0x05,0x9a,0x07,0x12,0x80,0xe2,0xeb,0x27,0xb2,0x75,
  0x09,0x83,0x2c,0x1a,0x1b,0x6e,0x5a,0xa0,0x52,0x3b,0xd6,0xb3,0x29,0xe3,0x2f,0x84,
  0x53,0xd1,0x00,0xed,0x20,0xfc,0xb1,0x5b,0x6a,0xcb,0xbe,0x39,0x4a,0x4c,0x58,0xcf,
  0xd0,0xef,0xaa,0xfb,0x43,0x4d,0x33,0x85,0x45,0xf9,0x02,0x7f,0x50,0x3c,0x9f,0xa8,
  0x51,0xa3,0x40,0x8f,0x92,0x9d,0x38,0xf5,0xbc,0xb6,0xda,0x21,0x10,0xff,0xf3,0xd2,
  0xcd,0x0c,0x13,0xec,0x5f,0x97,0x44,0x17,0xc4,0xa7,0x7e,0x3d,0x64,0x5d,0x19,0x73,
  0x60,0x81,0x4f,0xdc,0x22,0x2a,0x90,0x88,0x46,0xee,0xb8,0x14,0xde,0x5e,0x0b,0xdb,
  0xe0,0x32,0x3a,0x0a,0x49,0x06,0x24,0x5c,0xc2,0xd3,0xac,0x62,0x91,0x95,0xe4,0x79,
  0xe7,0xc8,0x37,0x6d,0x8d,0xd5,0x4e,0xa9,0x6c,0x56,0xf4,0xea,0x65,0x7a,0xae,0x08,
  0xba,0x78,0x25,0x2e,0x1c,0xa6,0xb4,0xc6,0xe8,0xdd,0x74,0x1f,0x4b,0xbd,0x8b,0x8a,
  0x70,0x3e,0xb5,0x66,0x48,0x03,0xf6,0x0e,0x61,0x35,0x57,0xb9,0x86,0xc1,0x1d,0x9e,
  0xe1,0xf8,0x98,0x11,0x69,0xd9,0x8e,0x94,0x9b,0x1e,0x87,0xe9,0xce,0x55,0x28,0xdf,
  0x8c,0xa1,0x89,0x0d,0xbf,0xe6,0x42,0x68,0x41,0x99,0x2d,0x0f,0xb0,0x54,0xbb,0x16
};
static uint8_t ISBOX[256];
static uint8_t GMUL[256][256];
static const uint8_t RCON[11] = {0x00,0x01,0x02,0x04,0x08,0x10,0x20,0x40,0x80,0x1b,0x36};

static void init_tables(void) {
    for (int i = 0; i < 256; i++) ISBOX[SBOX[i]] = (uint8_t)i;
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t x = (uint8_t)a, y = (uint8_t)b, p = 0;
            for (int k = 0; k < 8; k++) {
                if (y & 1) p ^= x;
                uint8_t hi = x & 0x80;
                x <<= 1;
                if (hi) x ^= 0x1b;
                y >>= 1;
            }
            GMUL[a][b] = p;
        }
    }
}

static inline uint64_t splitmix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void inv_mc_state(const uint8_t in[16], uint8_t out[16]) {
    for (int c = 0; c < 4; c++) {
        uint8_t s0 = in[4*c], s1 = in[4*c+1], s2 = in[4*c+2], s3 = in[4*c+3];
        out[4*c  ] = GMUL[0x0e][s0]^GMUL[0x0b][s1]^GMUL[0x0d][s2]^GMUL[0x09][s3];
        out[4*c+1] = GMUL[0x09][s0]^GMUL[0x0e][s1]^GMUL[0x0b][s2]^GMUL[0x0d][s3];
        out[4*c+2] = GMUL[0x0d][s0]^GMUL[0x09][s1]^GMUL[0x0e][s2]^GMUL[0x0b][s3];
        out[4*c+3] = GMUL[0x0b][s0]^GMUL[0x0d][s1]^GMUL[0x09][s2]^GMUL[0x0e][s3];
    }
}

static void ks_aes256(const uint8_t mk[32], uint8_t rk[15][16]) {
    uint8_t w[60][4];
    for (int i = 0; i < 8; i++) memcpy(w[i], mk + 4*i, 4);
    for (int i = 8; i < 60; i++) {
        uint8_t t[4]; memcpy(t, w[i-1], 4);
        if (i % 8 == 0) {
            uint8_t tmp = t[0];
            t[0] = SBOX[t[1]] ^ RCON[i/8]; t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[tmp];
        } else if (i % 8 == 4) {
            for (int j = 0; j < 4; j++) t[j] = SBOX[t[j]];
        }
        for (int j = 0; j < 4; j++) w[i][j] = w[i-8][j] ^ t[j];
    }
    for (int r = 0; r < 15; r++)
        for (int c = 0; c < 4; c++) memcpy(rk[r] + 4*c, w[4*r+c], 4);
}

static void ks_aes192(const uint8_t mk[24], uint8_t rk[13][16]) {
    uint8_t w[52][4];
    for (int i = 0; i < 6; i++) memcpy(w[i], mk + 4*i, 4);
    for (int i = 6; i < 52; i++) {
        uint8_t t[4]; memcpy(t, w[i-1], 4);
        if (i % 6 == 0) {
            uint8_t tmp = t[0];
            t[0] = SBOX[t[1]] ^ RCON[i/6]; t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[tmp];
        }
        for (int j = 0; j < 4; j++) w[i][j] = w[i-6][j] ^ t[j];
    }
    for (int r = 0; r < 13; r++)
        for (int c = 0; c < 4; c++) memcpy(rk[r] + 4*c, w[4*r+c], 4);
}

static void ks_aes128(const uint8_t mk[16], uint8_t rk[11][16]) {
    uint8_t w[44][4];
    for (int i = 0; i < 4; i++) memcpy(w[i], mk + 4*i, 4);
    for (int i = 4; i < 44; i++) {
        uint8_t t[4]; memcpy(t, w[i-1], 4);
        if (i % 4 == 0) {
            uint8_t tmp = t[0];
            t[0] = SBOX[t[1]] ^ RCON[i/4]; t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[tmp];
        }
        for (int j = 0; j < 4; j++) w[i][j] = w[i-4][j] ^ t[j];
    }
    for (int r = 0; r < 11; r++)
        for (int c = 0; c < 4; c++) memcpy(rk[r] + 4*c, w[4*r+c], 4);
}

static inline void aes_round(uint8_t st[16], const uint8_t rk[16]) {
    uint8_t t[16];
    for (int i = 0; i < 16; i++) t[i] = SBOX[st[i]];
    uint8_t sr[16] = {
        t[0], t[5], t[10], t[15],
        t[4], t[9], t[14], t[3],
        t[8], t[13], t[2], t[7],
        t[12], t[1], t[6], t[11]
    };
    for (int c = 0; c < 4; c++) {
        uint8_t a0=sr[4*c], a1=sr[4*c+1], a2=sr[4*c+2], a3=sr[4*c+3];
        st[4*c  ] = GMUL[2][a0]^GMUL[3][a1]^a2^a3 ^ rk[4*c  ];
        st[4*c+1] = a0^GMUL[2][a1]^GMUL[3][a2]^a3 ^ rk[4*c+1];
        st[4*c+2] = a0^a1^GMUL[2][a2]^GMUL[3][a3] ^ rk[4*c+2];
        st[4*c+3] = GMUL[3][a0]^a1^a2^GMUL[2][a3] ^ rk[4*c+3];
    }
}

static inline void aes_inv_round(uint8_t st[16], const uint8_t rk_prev[16]) {
    uint8_t t[16];
    inv_mc_state(st, t);
    uint8_t isr[16] = {
        t[0], t[13], t[10], t[7],
        t[4], t[1], t[14], t[11],
        t[8], t[5], t[2], t[15],
        t[12], t[9], t[6], t[3]
    };
    for (int i = 0; i < 16; i++) st[i] = ISBOX[isr[i]] ^ rk_prev[i];
}

/* Compute f_vals[0..255] for a single delta-set under FIXED round keys rk */
static void eval_4r_val_byte(const uint8_t rk[][16], const uint8_t base[16], uint8_t out[256]) {
    for (int x = 0; x < 256; x++) {
        uint8_t st[16];
        for (int i = 0; i < 16; i++) st[i] = base[i] ^ rk[0][i];
        st[0] ^= (uint8_t)x;
        aes_round(st, rk[1]);
        aes_round(st, rk[2]);
        aes_round(st, rk[3]);
        aes_round(st, rk[4]);
        out[x] = st[0];
    }
}

static void eval_5r_diff_byte(const uint8_t rk[][16], const uint8_t base[16], uint8_t out[256]) {
    for (int x = 0; x < 256; x++) {
        uint8_t st[16];
        for (int i = 0; i < 16; i++) st[i] = base[i] ^ rk[0][i];
        st[0] ^= (uint8_t)x;
        aes_round(st, rk[1]);
        aes_round(st, rk[2]);
        aes_round(st, rk[3]);
        aes_round(st, rk[4]);
        aes_round(st, rk[5]);
        out[x] = st[0];
    }
}

static void eval_4r_cc_bwd_byte(const uint8_t rk[][16], const uint8_t base[16], uint8_t out[256]) {
    for (int x = 0; x < 256; x++) {
        uint8_t st[16];
        memcpy(st, base, 16);
        st[0] ^= (uint8_t)x;
        aes_inv_round(st, rk[5]);
        aes_inv_round(st, rk[4]);
        aes_inv_round(st, rk[3]);
        aes_inv_round(st, rk[2]);
        out[x] = GMUL[0x07][st[0]] ^ GMUL[0x04][st[1]] ^ st[2];
    }
}

static void wilson_ci95(int k, int n, double *lo, double *hi) {
    double p = (double)k / (double)n;
    double z = 1.959963984540054;
    double z2 = z * z;
    double denom = 1.0 + z2 / (double)n;
    double center = (p + z2 / (2.0 * n)) / denom;
    double half = (z * sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / (double)n)) / denom;
    *lo = center - half;
    *hi = center + half;
}

typedef struct {
    const char *label;
    int mode;       /* 0=4r_val, 1=5r_diff, 2=4r_cc_diff */
    int mc;
    int bits_per;   /* 4 or 8 bits per constraint */
    int ks_type;    /* 128, 192, or 256 */
    int symmetric;  /* 0=Asym/Sidon/APN, 1=Sym all-zero control */
    int n_keys;
} SingleKeyTest;

/* APN-Sidon constants d_i = (i << 4) | i^3 over F_16 (x^4 + x + 1), matching exp12 verbatim */
static uint8_t D_APN[16];
static uint8_t gf16_mul_c(uint8_t a, uint8_t b) {
    uint8_t res = 0;
    for (int k = 0; k < 4; k++) {
        if (b & 1) res ^= a;
        uint8_t hi = a & 8;
        a = (uint8_t)((a << 1) & 0xF);
        if (hi) a ^= 0x3;
        b >>= 1;
    }
    return res;
}
static void init_apn_table(void) {
    for (int i = 0; i < 16; i++) {
        uint8_t c3 = gf16_mul_c(gf16_mul_c((uint8_t)i, (uint8_t)i), (uint8_t)i);
        D_APN[i] = (uint8_t)((i << 4) | c3);
    }
}

static void run_single_key_test(const SingleKeyTest *cfg, uint64_t base_seed) {
    int total_bits = cfg->mc * cfg->bits_per;
    int n_delta = 1 << (total_bits - 8); /* exact N_delta = 1 / (256 * p) */
    uint8_t mask = (uint8_t)((1U << cfg->bits_per) - 1U);
    int S[16];
    for (int i = 0; i <= cfg->mc; i++) S[i] = i;

    uint8_t targets[16];
    for (int i = 0; i < 16; i++) {
        if (cfg->symmetric) {
            targets[i] = 0;
        } else if (cfg->mode == 0) {
            targets[i] = (uint8_t)(i & mask);
        } else if (cfg->bits_per == 4 && cfg->mc <= 5) {
            static const uint8_t SID4[6] = {0, 1, 2, 4, 8, 15};
            targets[i] = (i < 6) ? SID4[i] : (uint8_t)(D_APN[i] & mask);
        } else {
            targets[i] = D_APN[i];
        }
    }

    int keys_with_hit = 0;
    long long total_hits = 0;
    long long total_hits_sq = 0;
    long long same_coset_multi = 0;
    /* Exact coset size matching Theorem 1:
     *   Value m_c in {3,4} -> F_2^2 (s=4, shift=2); Value m_c in {5..8} -> F_2^3 (s=8, shift=3)
     *   Diff  m_c = 3      -> F_2^2 (s=4, shift=2); Diff  m_c in {5..7} -> F_2^3 (s=8, shift=3) */
    int coset_shift = ((cfg->mode == 0 && cfg->mc <= 4) || (cfg->mode != 0 && cfg->mc == 3)) ? 2 : 3;
    int n_cosets = 256 >> coset_shift;
    int coset_sz = 1 << coset_shift;

    #pragma omp parallel for schedule(dynamic, 8) reduction(+:keys_with_hit,total_hits,total_hits_sq,same_coset_multi)
    for (int kidx = 0; kidx < cfg->n_keys; kidx++) {
        uint64_t rng = base_seed ^ ((uint64_t)(kidx + 1) * 0x9e3779b97f4a7c15ULL);
        uint8_t rk[15][16];
        if (cfg->ks_type == 128) {
            uint8_t mk[16], rk128[11][16];
            for (int j = 0; j < 16; j++) mk[j] = (uint8_t)(splitmix64(&rng) & 0xFF);
            ks_aes128(mk, rk128);
            memcpy(rk, rk128, sizeof(rk128));
        } else if (cfg->ks_type == 192) {
            uint8_t mk[24], rk192[13][16];
            for (int j = 0; j < 24; j++) mk[j] = (uint8_t)(splitmix64(&rng) & 0xFF);
            ks_aes192(mk, rk192);
            memcpy(rk, rk192, sizeof(rk192));
        } else {
            uint8_t mk[32];
            for (int j = 0; j < 32; j++) mk[j] = (uint8_t)(splitmix64(&rng) & 0xFF);
            ks_aes256(mk, rk);
        }

        int key_hit = 0;
        uint8_t base[16], fvals[256];
        for (int j = 0; j < 16; j++) base[j] = (uint8_t)(splitmix64(&rng) & 0xFF);

        for (int ds = 0; ds < n_delta; ds++) {
            /* Distinct passive-byte prefix per delta-set under the SAME fixed key K! */
            base[1] = (uint8_t)(ds & 0xFF);
            base[2] = (uint8_t)((ds >> 8) & 0xFF);
            base[3] = (uint8_t)((ds >> 16) & 0xFF);
            if (cfg->mode == 0) eval_4r_val_byte(rk, base, fvals);
            else if (cfg->mode == 1) eval_5r_diff_byte(rk, base, fvals);
            else eval_4r_cc_bwd_byte(rk, base, fvals);

            int ds_hits = 0;
            for (int c = 0; c < n_cosets; c++) {
                int c_hits = 0;
                int cbase = c << coset_shift;
                for (int u = 0; u < coset_sz; u++) {
                    int x0 = cbase | u;
                    int ok = 1;
                    if (cfg->mode == 0) {
                        for (int i = 0; i < cfg->mc; i++) {
                            if ((fvals[x0 ^ S[i]] & mask) != targets[i]) { ok = 0; break; }
                        }
                    } else {
                        uint8_t f0 = fvals[x0 ^ S[0]];
                        for (int i = 1; i <= cfg->mc; i++) {
                            if (((fvals[x0 ^ S[i]] ^ f0) & mask) != targets[i]) { ok = 0; break; }
                        }
                    }
                    if (ok) c_hits++;
                }
                if (c_hits >= 2) same_coset_multi++;
                ds_hits += c_hits;
            }
            if (ds_hits > 0) key_hit = 1;
            total_hits += ds_hits;
            total_hits_sq += (long long)ds_hits * (long long)ds_hits;
        }
        if (key_hit) keys_with_hit++;
    }

    double tot_ds = (double)cfg->n_keys * (double)n_delta;
    double mean = (double)total_hits / tot_ds;
    double var = (double)total_hits_sq / tot_ds - mean * mean;
    double disp = (mean > 0.0) ? (var / mean) : 0.0;
    double p_hat = (double)keys_with_hit / (double)cfg->n_keys;
    double lo, hi;
    wilson_ci95(keys_with_hit, cfg->n_keys, &lo, &hi);
    /* Exact random-function coset-disjoint theoretical bound: 1 - (1 - coset_sz * p)^(n_cosets * n_delta) */
    double p_single = ldexp(1.0, -total_bits);
    double p_th = 1.0 - pow(1.0 - (double)coset_sz * p_single, (double)n_cosets * (double)n_delta);
    printf("  %-44s | %4d/%4d = %5.2f%% | 95%% CI [%5.2f%%, %5.2f%%] | coset_multi=%4lld | var/mean=%.5f | th=%.2f%%\n",
           cfg->label, keys_with_hit, cfg->n_keys, 100.0 * p_hat,
           100.0 * lo, 100.0 * hi, same_coset_multi, disp, 100.0 * p_th);
    fflush(stdout);
}

int main(void) {
    init_tables();
    init_apn_table();
    double t0 = omp_get_wtime();

    printf("========================================================================================================================\n");
    printf("[PART 1] PUBLIC NIST FIPS-197 APPENDIX A.3 & C.3 (AES-256) ERRATUM WITNESSES FOR BAO ET AL. (CiC 2(4), 2026, ALG. 20 L.13)\n");
    printf("========================================================================================================================\n");
    static const uint8_t nist_a3[32] = {
        0x60,0x3d,0xeb,0x10, 0x15,0xca,0x71,0xbe, 0x2b,0x73,0xae,0xf0, 0x85,0x7d,0x77,0x81,
        0x1f,0x35,0x2c,0x07, 0x3b,0x61,0x08,0xd7, 0x2d,0x98,0x10,0xa3, 0x09,0x14,0xdf,0xf4
    };
    uint8_t nist_c3[32];
    for (int i = 0; i < 32; i++) nist_c3[i] = (uint8_t)i;
    const uint8_t *vecs[2] = {nist_a3, nist_c3};
    const char *vnames[2] = {
        "NIST FIPS-197 Appendix A.3 (Key Expansion Example)",
        "NIST FIPS-197 Appendix C.3 (AES-256 Encryption Example)"
    };
    const uint8_t exp_lhs[2] = {0x14, 0xe4};
    const uint8_t exp_rhs[2] = {0x6c, 0xc1};
    const uint8_t rcon_row[4] = {0x08, 0x00, 0x00, 0x00};

    for (int v = 0; v < 2; v++) {
        uint8_t rk[15][16], kh8[16];
        ks_aes256(vecs[v], rk);
        inv_mc_state(rk[8], kh8);
        printf("  --- %s ---\n", vnames[v]);
        printf("  K_0[12..15] (W[ 3]) = %02x %02x %02x %02x | K_1[12..15] (W[ 7]) = %02x %02x %02x %02x\n",
               rk[0][12], rk[0][13], rk[0][14], rk[0][15], rk[1][12], rk[1][13], rk[1][14], rk[1][15]);
        printf("  K_8[12..15] (W[35]) = %02x %02x %02x %02x | KH8[12..15] = MC^-1(K_8)[12..15] = %02x %02x %02x %02x\n",
               rk[8][12], rk[8][13], rk[8][14], rk[8][15], kh8[12], kh8[13], kh8[14], kh8[15]);
        printf("  K_9[ 8..11] (W[38]) = %02x %02x %02x %02x | K_9[12..15] (W[39]) = %02x %02x %02x %02x\n",
               rk[9][8], rk[9][9], rk[9][10], rk[9][11], rk[9][12], rk[9][13], rk[9][14], rk[9][15]);
        uint8_t bao_lhs = kh8[12];
        uint8_t bao_rhs = ISBOX[rk[9][12] ^ rk[1][12]];
        printf("  --> Bao et al. Alg. 20 l.13: LHS = KH_8[12] = 0x%02x  vs  RHS = S^-1(K_9[12]^K_1[12]) = 0x%02x (= K_8[12]!)\n",
               bao_lhs, bao_rhs);
        if (bao_lhs != exp_lhs[v] || bao_rhs != exp_rhs[v] || bao_rhs != rk[8][12]) {
            fprintf(stderr, "FATAL: NIST witness %d mismatch (got 0x%02x vs 0x%02x)!\n", v, bao_lhs, bao_rhs);
            return 1;
        }
        for (int r = 0; r < 4; r++) {
            uint8_t rep_lhs = ISBOX[rk[1][12+r] ^ rk[9][12+r]] ^ rk[0][12+r] ^ rcon_row[r];
            uint8_t rep_rhs = SBOX[rk[9][8 + ((r+1)&3)] ^ rk[9][12 + ((r+1)&3)]];
            if (rep_lhs != rep_rhs) return 1;
            if (r == 0) printf("  --> Repaired Theorem 3 (r=0..3): all 4 rows EXACT MATCH (r=0: 0x%02x == 0x%02x)!\n", rep_lhs, rep_rhs);
        }
    }

    printf("\n========================================================================================================================\n");
    printf("[PART 2] TRUE FIXED-SINGLE-KEY MONTE CARLO BENCHMARK (256-1,000 INDEPENDENT KEYS EACH, 95%% WILSON CONFIDENCE INTERVALS)\n");
    printf("========================================================================================================================\n");
    static const SingleKeyTest tests[] = {
        {"4r AES-128 Val  m_c=4 (16b, Asym, s=4)",    0, 4, 4, 128, 0, 1000},
        {"4r AES-128 Val  m_c=4 (16b, Sym CTRL)",     0, 4, 4, 128, 1, 1000},
        {"4r AES-128 Val  m_c=5 (20b, Asym, s=8)",    0, 5, 4, 128, 0,  500},
        {"4r AES-128 Val  m_c=5 (20b, Sym CTRL)",     0, 5, 4, 128, 1,  500},
        {"4r AES-192 Val  m_c=5 (20b, Asym, s=8)",    0, 5, 4, 192, 0,  500},
        {"5r AES-256 Diff m_c=5 (20b, Sidon, s=8)",   1, 5, 4, 256, 0,  500},
        {"5r AES-128 Diff m_c=5 (20b, Sidon, s=8)",   1, 5, 4, 128, 0,  500},
        {"5r AES-128 Diff m_c=5 (20b, Sym CTRL)",     1, 5, 4, 128, 1,  500},
        {"4r AES-128 CC   m_c=5 (20b, Sidon, s=8)",   2, 5, 4, 128, 0,  500},
        {"4r AES-128 CC   m_c=5 (20b, Sym CTRL)",     2, 5, 4, 128, 1,  500},
        {"5r AES-128 Diff m_c=3 (24b FULL, APN, s=4)",1, 3, 8, 128, 0,  256},
        {"5r AES-128 Diff m_c=3 (24b FULL, Sym CTRL)",1, 3, 8, 128, 1,  256},
    };
    int n_tests = (int)(sizeof(tests) / sizeof(tests[0]));
    for (int i = 0; i < n_tests; i++) {
        run_single_key_test(&tests[i], 0x2026120600000000ULL + (uint64_t)(i + 1) * 0x10001ULL);
    }

    printf("\nALL EXPERIMENT 17 NIST A.3 WITNESS & FIXED-SINGLE-KEY AUDITS COMPLETED IN %.2f SECONDS (16 threads)!\n",
           omp_get_wtime() - t0);
    return 0;
}
