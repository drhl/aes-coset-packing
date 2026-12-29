from pathlib import Path
work = Path(__file__).resolve().parent
text = (work / "fixed7r_mc4.c").read_text()
text = text.replace("const int NSETS = 256;", "const int NSETS = 4096;")
text = text.replace("return (w[12] ^ w[13]) & 15;", "return w[12] ^ w[13];")
text = text.replace("if ((f[a ^ i] ^ f0) != targets[i]) { ok = 0; break; }",
                    "if (((f[a ^ i] ^ f0) & 15) != targets[i]) { ok = 0; break; }")
text = text.replace("                    if (ok) coset_hits++;",
                    "                    /* Deterministic extra filter: high nibble of Delta z_5. */\n                    if (((f[a ^ 5] ^ f0) >> 4) != 0) ok = 0;\n                    if (ok) coset_hits++;")
text = text.replace("    double q = 16.0;\n    double h = 8*pow(q,-4)-16*pow(q,-7);",
                    "    /* Ranks over all 16 cross-half pairs: four pairs have rank 32,\n     * twelve have rank 36. All affine systems are consistent. */\n    double h = 8*pow(2,-20)-(4*pow(2,-32)+12*pow(2,-36));")
text = text.replace("FIXED-TARGET 7r AES-128 mc=4, four-bit output, all 256 references",
                    "FIXED-TARGET 7r AES-128 mc=4 + deterministic extra4, all 256 references")
(work / "fixed7r_extra4.c").write_text(text)
print(work / "fixed7r_extra4.c")
