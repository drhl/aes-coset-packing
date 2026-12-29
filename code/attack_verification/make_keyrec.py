from pathlib import Path
work = Path(__file__).resolve().parent
source = (work / "baseline_suite1.c").read_text()
prefix = source[:source.index("/* ============================================================================\n * SUITE 1:")]
program = r'''
/* Invert AES-128 key expansion from the full final round key K_7. */
static void aes128_master_from_k7(const uint8_t k7[16], uint8_t mk[16]) {
    uint8_t W[32][4];
    for (int i = 28; i < 32; i++)
        for (int j = 0; j < 4; j++) W[i][j] = k7[4*(i-28)+j];
    for (int i = 31; i >= 4; i--) {
        uint8_t t[4]; memcpy(t, W[i-1], 4);
        if (i % 4 == 0) {
            uint8_t t0 = t[0];
            t[0] = SBOX[t[1]] ^ RCON[i/4 - 1];
            t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[t0];
        }
        for (int j = 0; j < 4; j++) W[i-4][j] = W[i][j] ^ t[j];
    }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) mk[4*i+j] = W[i][j];
}

int main(void) {
    const int N = 100000;
    int reconstructed = 0, wrong_accepted = 0;
    init_aes_tables();
    #pragma omp parallel for reduction(+:reconstructed,wrong_accepted) schedule(static)
    for (int t = 0; t < N; t++) {
        rng_t rng; rng_seed(&rng, 0x2026120807120000ULL + (uint64_t)t);
        uint8_t mk[16], rks[8][16], kh7[16], k7[16], pt[16], ct[16];
        rng_bytes(&rng, mk, 16); rng_bytes(&rng, pt, 16);
        aes_key_expand(mk, 4, 7, rks);
        inv_mix_columns(rks[7], kh7);
        aes_encrypt_blackbox(pt, rks, 7, 1, ct);

        mix_columns(kh7, k7);
        uint8_t recovered_mk[16], recovered_rks[8][16], check_ct[16];
        aes128_master_from_k7(k7, recovered_mk);
        if (memcmp(recovered_mk, mk, 16) == 0) reconstructed++;
        aes_key_expand(recovered_mk, 4, 7, recovered_rks);
        aes_encrypt_blackbox(pt, recovered_rks, 7, 1, check_ct);
        if (memcmp(check_ct, ct, 16) != 0) {
            fprintf(stderr, "Correct final-key candidate failed verification\n");
            abort();
        }

        /* Negative control: alter a byte outside the eight positions recovered
         * by the Bao online stage, reconstruct another master key and test it. */
        uint8_t wrong_kh7[16]; memcpy(wrong_kh7, kh7, 16);
        wrong_kh7[0] ^= 1;
        mix_columns(wrong_kh7, k7);
        aes128_master_from_k7(k7, recovered_mk);
        aes_key_expand(recovered_mk, 4, 7, recovered_rks);
        aes_encrypt_blackbox(pt, recovered_rks, 7, 1, check_ct);
        if (memcmp(check_ct, ct, 16) == 0) wrong_accepted++;
    }
    printf("AES-128 final-key inversion and oracle verification: %d/%d correct\n", reconstructed,N);
    printf("Negative controls accepted: %d/%d\n",wrong_accepted,N);
    printf("Bao final stage: eight unknown Khat_7 bytes = 2^64 candidates per full-width H match\n");
    return (reconstructed == N && wrong_accepted == 0) ? 0 : 1;
}
'''
output = work / "keyrec_verify.c"
output.write_text(prefix + program)
print(output)
