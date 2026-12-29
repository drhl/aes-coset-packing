from pathlib import Path
work = Path(__file__).resolve().parent
text = (work / "candidate_verify.c").read_text()
helper_source = (work / "fixed7r_extra4.c").read_text()
obs_start = helper_source.index("static uint8_t w5_observable")
obs_end = helper_source.index("static void wilson", obs_start)
observable = helper_source[obs_start:obs_end]

helpers = observable + r'''
/* Find one genuine fixed-target hit by public test computation. The selected
 * reference is then passed to the unchanged mini-slice recovery machinery.
 * This routine is not used to estimate the hit probability. */
static int find_fixed_hit(const uint8_t rks[][16], rng_t *rng,
                          uint8_t base_p[16], uint8_t w1_const[3],
                          uint8_t *selected_w1) {
    const uint8_t targets[5] = {0,1,2,4,8};
    uint8_t k0_d3[4] = {rks[0][12],rks[0][1],rks[0][6],rks[0][11]};
    for (int attempt = 0; attempt < 1000000; attempt++) {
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
            int ok = ((f[a ^ 5] ^ f0) >> 4) == 0;
            for (int i = 1; i <= 4; i++)
                if (((f[a ^ i] ^ f0) & 15) != targets[i]) ok = 0;
            if (ok) {
                *selected_w1 = (uint8_t)a ^ rks[1][12];
                return 1;
            }
        }
    }
    return 0;
}

'''
insert = text.index("/* ============================================================================\n * SUITE 1:")
text = text[:insert] + helpers + text[insert:]

start = text.index("static void suite1_7r_aes_real_oracle_e2e(void) {")
end = text.index("/* ============================================================================\n * SUITE 2:", start)
suite = text[start:end]
suite = suite.replace("const int TRIALS = 4;", "const int TRIALS = 10;")
old = """            for (int reference = 0; reference < 256; reference++) {
            uint8_t x0_trans = (uint8_t)reference;"""
new = """            for (int reference = 0; reference < 1; reference++) {
            uint8_t x0_trans;
            if (!find_fixed_hit(rks, &rng, base_p, w1_const, &x0_trans)) {
                fprintf(stderr, "No fixed-target hit found within test limit\\n");
                abort();
            }"""
assert suite.count(old) == 1
suite = suite.replace(old, new)

planted_start = suite.index("            /* Structural planted-reference test:")
planted_end = suite.index("            /* OFFLINE", planted_start)
fixed = """            /* Fixed low-nibble targets and deterministic high-nibble Delta z_5 = 0. */
            uint8_t DC5[5] = {0,1,2,4,8};

"""
suite = suite[:planted_start] + fixed + suite[planted_end:]
suite = suite.replace("int bkt = LC[kc][1];", "int bkt = LC[kc][1] & 15;")
suite = suite.replace("uint8_t need1 = LA[ka][1] ^ LB[kb][1] ^ DC5[1];",
                      "uint8_t need1 = ((LA[ka][1] ^ LB[kb][1]) & 15) ^ DC5[1];")
suite = suite.replace("if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i])",
                      "if (((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) & 15) != DC5[i])")
suite = suite.replace("key[i - 1] = ISBOX[w6h_9[i] ^ (uint8_t)g_kh6_9] ^ x0;",
                      "key[i - 1] = (ISBOX[w6h_9[i] ^ (uint8_t)g_kh6_9] ^ x0) & 15;")
suite = suite.replace("need[i - 1] = ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12] ^ x0 ^ DC5[i];",
                      "need[i - 1] = ((ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12] ^ x0) & 15) ^ DC5[i];")
suite = suite.replace("(sig[0] & 15) != 0", "(sig[0] >> 4) != 0")
suite = suite.replace("if (actual != DC5[ci]) conforms = 0;", "if ((actual & 15) != DC5[ci]) conforms = 0;")
suite = suite.replace("if ((actual5 & 15) != 0) conforms = 0;", "if ((actual5 >> 4) != 0) conforms = 0;")
suite = suite.replace("7r planted-reference candidate", "7r fixed-target hit-selected candidate")
text = text[:start] + suite + text[end:]
text = text.replace("CANDIDATE VERIFICATION COMPLETED", "FIXED-TARGET HIT-SELECTED VERIFICATION COMPLETED")
(work / "fixedhit_verify.c").write_text(text)
print(work / "fixedhit_verify.c")
