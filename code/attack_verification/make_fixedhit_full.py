from pathlib import Path
work = Path(__file__).resolve().parent
text = (work / "fixedhit_verify.c").read_text()
text = text.replace("const int TRIALS = 10;", "const int TRIALS = 1;")
text = text.replace("for (int attempt = 0; attempt < 1000000; attempt++)",
                    "for (long long attempt = 0; attempt < (1LL<<31); attempt++)")
text = text.replace("int ok = ((f[a ^ 5] ^ f0) >> 4) == 0;",
                    "int ok = ((f[a ^ 5] ^ f0) & 15) == 0;")
text = text.replace("if (((f[a ^ i] ^ f0) & 15) != targets[i]) ok = 0;",
                    "if ((f[a ^ i] ^ f0) != targets[i]) ok = 0;")
text = text.replace("if (((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) & 15) != DC5[i])",
                    "if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i])")
text = text.replace("int bkt = LC[kc][1] & 15;", "int bkt = LC[kc][1];")
text = text.replace("uint8_t need1 = ((LA[ka][1] ^ LB[kb][1]) & 15) ^ DC5[1];",
                    "uint8_t need1 = LA[ka][1] ^ LB[kb][1] ^ DC5[1];")
text = text.replace("key[i - 1] = (ISBOX[w6h_9[i] ^ (uint8_t)g_kh6_9] ^ x0) & 15;",
                    "key[i - 1] = ISBOX[w6h_9[i] ^ (uint8_t)g_kh6_9] ^ x0;")
text = text.replace("need[i - 1] = ((ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12] ^ x0) & 15) ^ DC5[i];",
                    "need[i - 1] = ISBOX[w6h_12[i] ^ (uint8_t)g_kh6_12] ^ x0 ^ DC5[i];")
text = text.replace("(sig[0] >> 4) != 0", "(sig[0] & 15) != 0")
text = text.replace("if ((actual & 15) != DC5[ci]) conforms = 0;",
                    "if (actual != DC5[ci]) conforms = 0;")
text = text.replace("if ((actual5 >> 4) != 0) conforms = 0;",
                    "if ((actual5 & 15) != 0) conforms = 0;")
text = text.replace("fixed-target hit-selected candidate", "FULL-BYTE fixed-target hit-selected candidate")
text = text.replace("FIXED-TARGET HIT-SELECTED VERIFICATION COMPLETED",
                    "FULL-BYTE FIXED-TARGET HIT-SELECTED VERIFICATION COMPLETED")
(work / "fixedhit_full.c").write_text(text)
print(work / "fixedhit_full.c")
