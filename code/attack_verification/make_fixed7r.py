from pathlib import Path
work = Path(__file__).resolve().parent
source = (work / "baseline_suite1.c").read_text()
prefix = source[:source.index("/* ============================================================================\n * SUITE 1:")]
prefix = prefix.replace("#include <omp.h>", "#include <omp.h>\n#include <math.h>")
program = r'''
/* Compute the Bao online observable W^5[12] XOR W^5[13], truncated to 4 bits. */
static uint8_t w5_observable(const uint8_t pt[16], const uint8_t rks[][16]) {
    uint8_t st[16];
    for (int b = 0; b < 16; b++) st[b] = pt[b] ^ rks[0][b];
    for (int r = 1; r <= 5; r++) {
        uint8_t y[16], z[16], w[16];
        for (int b = 0; b < 16; b++) y[b] = SBOX[st[b]];
        shift_rows(y, z);
        mix_columns(z, w);
        if (r == 5) return (w[12] ^ w[13]) & 15;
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
    const int NSETS = 256;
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
                        if ((f[a ^ i] ^ f0) != targets[i]) { ok = 0; break; }
                    }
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
    double q = 16.0;
    double h = 8*pow(q,-4)-16*pow(q,-7);
    double exact = 1-pow(1-h,NSETS*32);
    double mean_per_set = (double)raw_total/(NKEYS*NSETS);
    double variance = (double)sq_total/(NKEYS*NSETS)-mean_per_set*mean_per_set;
    double lo,hi; wilson(keys_hit,NKEYS,&lo,&hi);
    printf("FIXED-TARGET 7r AES-128 mc=4, four-bit output, all 256 references\n");
    printf("keys=%lld sets_per_key=%d references_per_set=256\n",NKEYS,NSETS);
    printf("keys_with_hit=%lld rate=%.6f%% Wilson95=[%.6f%%,%.6f%%]\n",
           keys_hit,100.0*keys_hit/NKEYS,100*lo,100*hi);
    printf("raw_hits=%lld mean_per_key=%.9f variance_mean_per_set=%.9f multi_cosets=%lld\n",
           raw_total,(double)raw_total/NKEYS,variance/mean_per_set,multi_total);
    printf("exact_model=%.9f%% unique_active_values=%lld elapsed_seconds=%.3f\n",
           100*exact,unique_plaintexts,elapsed);
    return 0;
}
'''
output = work / "fixed7r_mc4.c"
output.write_text(prefix + program)
print(output)
