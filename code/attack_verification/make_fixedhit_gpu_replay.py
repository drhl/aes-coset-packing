from pathlib import Path
work = Path(__file__).resolve().parent
text = (work / "fixedhit_full.c").read_text()
marker = "#include <omp.h>"
text = text.replace(marker, marker + '\n#include "found_hit.inc"', 1)
text = text.replace("            rng_bytes(&rng, mk, 16);\n            aes_key_expand(mk, 4, 7, rks);",
                    "            rng_bytes(&rng, mk, 16);\n            memcpy(mk, FOUND_MK, 16);\n            aes_key_expand(mk, 4, 7, rks);")
old = """            uint8_t x0_trans;
            if (!find_fixed_hit(rks, &rng, base_p, w1_const, &x0_trans)) {
                fprintf(stderr, "No fixed-target hit found within test limit\\n");
                abort();
            }"""
new = """            memcpy(base_p, FOUND_BASE_P, 16);
            memcpy(w1_const, FOUND_W1_CONST, 3);
            uint8_t x0_trans = FOUND_X0_TRANS;"""
assert text.count(old) == 1
text = text.replace(old, new)
text = text.replace("    init_aes_tables();", "    init_aes_tables();\n    (void)FOUND_ACTIVE_A;", 1)
text = text.replace("FULL-BYTE FIXED-TARGET HIT-SELECTED VERIFICATION COMPLETED",
                    "GPU-FOUND FULL-BYTE FIXED-TARGET CPU REPLAY COMPLETED")
(work / "fixedhit_gpu_replay.c").write_text(text)
print(work / "fixedhit_gpu_replay.c")
