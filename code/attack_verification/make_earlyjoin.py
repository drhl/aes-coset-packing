from pathlib import Path
work = Path(__file__).resolve().parent
text = (work / "fixedhit_gpu_replay.c").read_text()
old = """                /* Index List C by its 5-byte diff (LC[k][1..5]): real hash lookup! */
                int headC[256]; memset(headC, -1, sizeof(headC));
                int nextC[256];
                for (int kc = 0; kc < 256; kc++) {
                    int bkt = LC[kc][1];
                    nextC[kc] = headC[bkt]; headC[bkt] = kc;
                }"""
new = """                /* Early 36-bit join: C_1..C_4 and low4(C_5). All 256
                 * entries and all collisions remain linked, with no late-only
                 * thinning of the parameter space. */
                int headC[1024]; memset(headC, -1, sizeof(headC));
                int nextC[256];
                for (int kc = 0; kc < 256; kc++) {
                    uint64_t key = (uint64_t)LC[kc][1] |
                                   ((uint64_t)LC[kc][2] << 8) |
                                   ((uint64_t)LC[kc][3] << 16) |
                                   ((uint64_t)LC[kc][4] << 24) |
                                   ((uint64_t)(LC[kc][5] & 15) << 32);
                    int bkt = (int)(key & 1023);
                    nextC[kc] = headC[bkt]; headC[bkt] = kc;
                }"""
assert text.count(old) == 1
text = text.replace(old, new)
old = """                        uint8_t need1 = LA[ka][1] ^ LB[kb][1] ^ DC5[1];
                        for (int kc = headC[need1]; kc != -1; kc = nextC[kc]) {
                            int ok5 = 1;
                            for (int i = 2; i <= 4; i++) {
                                if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i]) { ok5 = 0; break; }
                            }
                            if (ok5) {"""
new = """                        uint64_t need = (uint64_t)(LA[ka][1] ^ LB[kb][1] ^ DC5[1]) |
                                        ((uint64_t)(LA[ka][2] ^ LB[kb][2] ^ DC5[2]) << 8) |
                                        ((uint64_t)(LA[ka][3] ^ LB[kb][3] ^ DC5[3]) << 16) |
                                        ((uint64_t)(LA[ka][4] ^ LB[kb][4] ^ DC5[4]) << 24) |
                                        ((uint64_t)((LA[ka][5] ^ LB[kb][5]) & 15) << 32);
                        for (int kc = headC[need & 1023]; kc != -1; kc = nextC[kc]) {
                            int ok5 = 1;
                            for (int i = 1; i <= 4; i++) {
                                if ((LA[ka][i] ^ LB[kb][i] ^ LC[kc][i]) != DC5[i]) { ok5 = 0; break; }
                            }
                            if (ok5 && ((LC[kc][5] & 15) != ((LA[ka][5] ^ LB[kb][5]) & 15))) ok5 = 0;
                            if (ok5) {"""
assert text.count(old) == 1
text = text.replace(old, new)
text = text.replace("GPU-FOUND FULL-BYTE FIXED-TARGET CPU REPLAY COMPLETED",
                    "GPU-FOUND FULL-BYTE EARLY-36-BIT-JOIN REPLAY COMPLETED")
(work / "fixedhit_earlyjoin.c").write_text(text)
print(work / "fixedhit_earlyjoin.c")
