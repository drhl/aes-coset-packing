from pathlib import Path

work = Path(__file__).resolve().parent
text = (work / "baseline_suite1.c").read_text()
start = text.index("static void suite1_7r_aes_real_oracle_e2e(void) {")
end = text.index("/* ============================================================================\n * SUITE 2:", start)
suite = text[start:end]

# Work only on the 7-round function.
suite = suite.replace("const int TRIALS = 10;", "const int TRIALS = 4;")
suite = suite.replace("int exact_rec = 0;", "long refs = 0, conforming = 0, recovered = 0, coverage_fail = 0, unexpected_recovery = 0;")

old = """            uint8_t x0_trans = (uint8_t)(rng_next(&rng) & 0xFF);
            uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
            uint8_t C[32][16], X_tr[32][8][16], W_tr[32][8][16];
            for (int i = 0; i < M; i++) {"""
new = """            uint8_t k0_d3[4] = {rks[0][12], rks[0][1], rks[0][6], rks[0][11]};
            for (int reference = 0; reference < 256; reference++) {
            uint8_t x0_trans = (uint8_t)reference;
            uint8_t C[32][16], X_tr[32][8][16], W_tr[32][8][16];
            for (int i = 0; i < M; i++) {"""
assert suite.count(old) == 1
suite = suite.replace(old, new)

old = """            uint8_t DC5[6]; DC5[0] = 0;
            for (int i = 1; i <= 5; i++)
                DC5[i] = (W_tr[i][5][12] ^ W_tr[i][5][13]) ^ (W_tr[0][5][12] ^ W_tr[0][5][13]);"""
new = """            /* Structural planted-reference test: each reference gets its actual
             * four differential targets. This tests coverage/reindexing, not the
             * fixed-target attack probability (measured separately). */
            uint8_t DC5[5]; DC5[0] = 0;
            for (int i = 1; i <= 4; i++)
                DC5[i] = (W_tr[i][5][12] ^ W_tr[i][5][13]) ^ (W_tr[0][5][12] ^ W_tr[0][5][13]);"""
assert suite.count(old) == 1
suite = suite.replace(old, new)

suite = suite.replace("uint8_t sig[26];", "uint8_t sig[27];")
suite = suite.replace("hash_bytes(sig, 26)", "hash_bytes(sig, 27)")
suite = suite.replace("memcpy(H[idx].sig, sig, 26)", "memcpy(H[idx].sig, sig, 27)")
suite = suite.replace("memcmp(H[hi].sig, sig, 26)", "memcmp(H[hi].sig, sig, 27)")
suite = suite.replace("for (int i = 2; i <= 5; i++)", "for (int i = 2; i <= 4; i++)")
suite = suite.replace("for (int i = 6; i < M; i++) sig[i - 6] = LA[ka][i] ^ LB[kb][i] ^ LC[kc][i];",
                      "for (int i = 5; i < M; i++) sig[i - 5] = LA[ka][i] ^ LB[kb][i] ^ LC[kc][i];\n                                #ifdef EXTRA4\n                                if ((sig[0] & 15) != 0) continue;\n                                #endif")
suite = suite.replace("uint8_t key[5];", "uint8_t key[4];")
suite = suite.replace("for (int i = 1; i <= 5; i++) key[i - 1]", "for (int i = 1; i <= 4; i++) key[i - 1]")
suite = suite.replace("hash_bytes(key, 5)", "hash_bytes(key, 4)")
suite = suite.replace("memcpy(S[idx].key, key, 5)", "memcpy(S[idx].key, key, 4)")
suite = suite.replace("uint8_t need[5];", "uint8_t need[4];")
suite = suite.replace("for (int i = 1; i <= 5; i++) need[i - 1]", "for (int i = 1; i <= 4; i++) need[i - 1]")
suite = suite.replace("hash_bytes(need, 5)", "hash_bytes(need, 4)")
suite = suite.replace("memcmp(S[idx].key, need, 5)", "memcmp(S[idx].key, need, 4)")
suite = suite.replace("else if (i >= 6) sig[i - 6] = (x12 ^ x13) ^ x6_13_0;",
                      "else if (i >= 5) sig[i - 5] = (x12 ^ x13) ^ x6_13_0;")
suite = suite.replace("uint32_t hi = (uint32_t)(hash_bytes(sig, 26) & H_MASK);",
                      "#ifdef EXTRA4\n                            if ((sig[0] & 15) != 0) { idx = (idx + 1) & S_MASK; continue; }\n                            #endif\n                            uint32_t hi = (uint32_t)(hash_bytes(sig, 27) & H_MASK);")

# Add exact success accounting at the point of each real H match, so a later
# colliding wrong candidate cannot overwrite an earlier correct recovery.
suite = suite.replace("            int found = 0;", "            int found = 0;\n            int correct_here = 0;")
old = """                                    found++;
                                    rec_k7_8 = S[idx].val_k7; rec_k7_12 = (uint8_t)g_k7_12;"""
new = """                                    found++;
                                    if (S[idx].val_k7 == k7_eff[8] && (uint8_t)g_k7_12 == k7_eff[12] &&
                                        S[idx].val_k6 == rksh[6][9] && (uint8_t)g_kh6_12 == rksh[6][12])
                                        correct_here = 1;
                                    rec_k7_8 = S[idx].val_k7; rec_k7_12 = (uint8_t)g_k7_12;"""
assert suite.count(old) == 1
suite = suite.replace(old, new)
suite = suite.replace("            uint8_t rec_k7_8 = 0, rec_k7_12 = 0, rec_kh6_9 = 0, rec_kh6_12 = 0;\n", "")
suite = suite.replace("                                    rec_k7_8 = S[idx].val_k7; rec_k7_12 = (uint8_t)g_k7_12;\n", "")
suite = suite.replace("                                    rec_kh6_9 = S[idx].val_k6; rec_kh6_12 = (uint8_t)g_kh6_12;\n", "")

old = """            if (found == 1 && rec_k7_8 == k7_eff[8] && rec_k7_12 == k7_eff[12] &&
                rec_kh6_9 == rksh[6][9] && rec_kh6_12 == rksh[6][12]) exact_rec++;
            free(H); free(S);
        }
        printf("  7r AES-128 (last_mc=%d, NO K1[12], 3-Diag Zero-S-Box, real hash tables): %d / %d UNIQUE EXACT RECOVERIES!\\n",
               last_mc, exact_rec, TRIALS);
        assert(exact_rec == TRIALS);"""
new = """            int conforms = 1;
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
        printf("  7r planted-reference candidate (last_mc=%d): refs=%ld conforming=%ld correct=%ld coverage_fail=%ld unexpected=%ld\\n",
               last_mc, refs, conforming, recovered, coverage_fail, unexpected_recovery);
        assert(coverage_fail == 0);"""
assert suite.count(old) == 1
suite = suite.replace(old, new)

text = text[:start] + suite + text[end:]
text = text.replace("typedef struct { uint8_t sig[26]; uint8_t used; } h7_slot_t;",
                    "typedef struct { uint8_t sig[27]; uint8_t used; } h7_slot_t;")
text = text.replace("typedef struct { uint8_t key[5]; uint8_t val_k6, val_k7; uint8_t used; } s7_slot_t;",
                    "typedef struct { uint8_t key[4]; uint8_t val_k6, val_k7; uint8_t used; } s7_slot_t;")
text = text.replace("BASELINE SUITE 1 COMPLETED", "CANDIDATE VERIFICATION COMPLETED")
(work / "candidate_verify.c").write_text(text)
print(work / "candidate_verify.c")
