/* Paired four-round known-key AES-128 local value measurements. */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "exp17_forward.h"

enum { TRIALS = 32768, BASELINE = 0, OPTIMUM = 1 };
static const unsigned patterns[2] = { (1u<<1) | (1u<<3) | (1u<<5),
                                      (1u<<0) | (1u<<1) | (1u<<2) };
static unsigned char lookup[2][256];

struct trial {
    uint8_t key[16], base[16];
    unsigned raw[2];
};
static struct trial trials[TRIALS];

/* Fill one table per design using both completions of the free bit. */
static void make_lookup(void) {
    for (unsigned design = 0; design < 2; ++design) {
        for (unsigned free_bit = 0; free_bit < 2; ++free_bit) {
            unsigned complete = patterns[design] | (free_bit << 7);
            for (unsigned shift = 0; shift < 8; ++shift) {
                unsigned translated = 0;
                for (unsigned i = 0; i < 8; ++i) {
                    translated |= ((complete >> i) & 1u) << (i ^ shift);
                }
                ++lookup[design][translated];
            }
        }
    }
}

static int self_test(void) {
    /* FIPS 197 (2001) Appendix C.1: round[5].start follows round 4 AddRoundKey. */
    const uint8_t after_four[16] = {0x24,0x72,0x40,0x23,0x69,0x66,0xb3,0xfa,
                                    0x6e,0xd2,0x75,0x32,0x88,0x42,0x5b,0x6c};
    uint8_t key[16], plain[16], state[16], rk[11][16], obs[256];
    for (int i = 0; i < 16; ++i) {
        key[i] = (uint8_t)i;
        plain[i] = (uint8_t)(17*i);
        state[i] = plain[i] ^ key[i];
    }
    ks_aes128(key, rk);
    for (int r = 1; r <= 4; ++r) aes_round(state, rk[r]);
    eval_4r_val_byte(rk, plain, obs);
    if (memcmp(state, after_four, 16) || obs[0] != after_four[0]) return 0;

    unsigned covered[2] = {0,0}, sum[2] = {0,0};
    for (unsigned word = 0; word < 256; ++word) {
        unsigned direct[2] = {0,0};
        for (unsigned shift = 0; shift < 8; ++shift) {
            int matches_a = 1, matches_b = 1;
            for (unsigned i = 0; i < 7; ++i) {
                int bit = (int)((word >> (shift ^ i)) & 1u);
                if (bit != (i == 1 || i == 3 || i == 5)) matches_a = 0;
                if (bit != (i <= 2)) matches_b = 0;
            }
            direct[BASELINE] += (unsigned)matches_a;
            direct[OPTIMUM] += (unsigned)matches_b;
        }
        for (unsigned design = 0; design < 2; ++design) {
            if (direct[design] != lookup[design][word]) return 0;
            covered[design] += direct[design] > 0;
            sum[design] += direct[design];
        }
    }
    return covered[BASELINE] == 10 && covered[OPTIMUM] == 16
           && sum[BASELINE] == 16 && sum[OPTIMUM] == 16;
}

static int parse_hex(const char *hex, uint8_t *out, size_t length) {
    if (strlen(hex) != 2 * length) return 0;
    for (size_t i = 0; i < length; ++i) {
        unsigned byte = 0;
        for (unsigned j = 0; j < 2; ++j) {
            char c = hex[2*i+j];
            unsigned digit;
            if ('0' <= c && c <= '9') digit = (unsigned)(c-'0');
            else if ('a' <= c && c <= 'f') digit = (unsigned)(c-'a') + 10;
            else return 0;
            byte = 16*byte + digit;
        }
        out[i] = (uint8_t)byte;
    }
    return 1;
}

static int read_inputs(void) {
    char line[128], prefix[16];
    if (!fgets(line, sizeof line, stdin)) return 0;
    line[strcspn(line, "\r\n")] = '\0';
    if (strcmp(line, "trial_id,key_hex,passive_hex")) return 0;
    for (int i = 0; i < TRIALS; ++i) {
        if (!fgets(line, sizeof line, stdin)) return 0;
        line[strcspn(line, "\r\n")] = '\0';
        int len = snprintf(prefix, sizeof prefix, "%d,", i+1);
        if (strncmp(line, prefix, (size_t)len)) return 0;
        char *key = line+len;
        char *comma = strchr(key, ',');
        if (!comma) return 0;
        *comma = '\0';
        if (!parse_hex(key, trials[i].key, 16) ||
            !parse_hex(comma+1, trials[i].base+1, 15)) return 0;
    }
    return fgetc(stdin) == EOF && !ferror(stdin);
}

static void observe(struct trial *trial) {
    uint8_t rk[11][16], out[256];
    ks_aes128(trial->key, rk);
    eval_4r_val_byte(rk, trial->base, out);
    for (int offset = 0; offset < 256; offset += 8) {
        unsigned word = 0;
        for (unsigned j = 0; j < 8; ++j)
            word |= ((unsigned)out[offset+j] & 1u) << j;
        for (unsigned design = 0; design < 2; ++design)
            trial->raw[design] += lookup[design][word];
    }
}

int main(int argc, char **argv) {
    init_tables();
    make_lookup();
    if (!self_test()) {
        fputs("Public self-test failed\n", stderr);
        return 1;
    }
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        puts("PASS FIPS 197 C.1 round[5].start and first-byte observable");
        puts("PASS direct vs lookup counts for all 256 words; covered 10/16; total raw counts 16/16");
        return 0;
    }
    if (argc != 1 || !read_inputs()) {
        fputs("Expected 32768 ordered trial_id,key_hex,passive_hex rows on stdin\n", stderr);
        return 1;
    }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < TRIALS; ++i) observe(&trials[i]);
    puts("trial_id,raw_baseline,raw_optimum");
    for (int i = 0; i < TRIALS; ++i)
        printf("%d,%u,%u\n", i+1, trials[i].raw[BASELINE], trials[i].raw[OPTIMUM]);
    return fflush(stdout) || ferror(stdout);
}
