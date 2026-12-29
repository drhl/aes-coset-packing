#!/usr/bin/env python3
"""Independent Verification & Statistical Auditor for CMR Small-AES Experiments:
  - exp19_cmr : 5-round SR(5,4,4,4), N = 50,000 distinct random keys
  - exp21a_cmr: 5-round SR(5,4,4,4), K = 20 fixed keys x R = 2,500 disjoint structures
  - exp20_cmr : 6-round SR(6,4,4,4) 1+3+2, N = 16 distinct random keys
  - exp21b_cmr: 6-round SR(6,4,4,4) 1+3+2, K = 1 fixed key x R = 16 disjoint structures

Modes:
  --cross-check <cpu_csv> <gpu_csv>
  --audit-5r    <csv> --log <log> [--margin-pp 2.0] [--boot 2000]
  --audit-6r    <csv> --log <log> [--boot 2000]
"""
import argparse
import csv
import math
import re
import sys
from collections import defaultdict
import numpy as np


def normal_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def chi2_sf(x: float, df: int) -> float:
    """Upper-tail chi-square p-value using regularized upper incomplete gamma Q(df/2, x/2)."""
    if x <= 0.0:
        return 1.0
    a = 0.5 * df
    z = 0.5 * x
    # Series for P(a, z) if z < a + 1, else Lentz continued fraction for Q(a, z)
    if z < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(500):
            ap += 1.0
            term *= z / ap
            total += term
            if abs(term) < abs(total) * 1e-14:
                break
        p_val = total * math.exp(-z + a * math.log(z) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p_val))
    else:
        b = z + 1.0 - a
        c = 1.0 / 1e-30
        d = 1.0 / b
        h = d
        for i in range(1, 500):
            an = -i * (i - a)
            b += 2.0
            d = an * d + b
            if abs(d) < 1e-30:
                d = 1e-30
            c = b + an / c
            if abs(c) < 1e-30:
                c = 1e-30
            d = 1.0 / d
            delta = d * c
            h *= delta
            if abs(delta - 1.0) < 1e-14:
                break
        q_val = math.exp(-z + a * math.log(z) - math.lgamma(a)) * h
        return max(0.0, min(1.0, q_val))


def exact_mcnemar_p(n10: int, n01: int) -> float:
    n = n10 + n01
    if n == 0:
        return 1.0
    k = min(n10, n01)
    p_tail = sum(math.comb(n, i) for i in range(k + 1)) * (0.5 ** n)
    return min(1.0, 2.0 * p_tail)


def exact_binom_two_sided_p(k: int, n: int, p0: float) -> float:
    pk = math.comb(n, k) * (p0 ** k) * ((1.0 - p0) ** (n - k))
    total = 0.0
    for i in range(n + 1):
        pi = math.comb(n, i) * (p0 ** i) * ((1.0 - p0) ** (n - i))
        if pi <= pk + 1e-15:
            total += pi
    return min(1.0, total)


def wilson_ci95(k: int, n: int):
    z = 1.959963984540054
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)
    return max(0.0, center - half), min(1.0, center + half)


def parse_h_sizes_from_log(log_path: str):
    h_sizes = {}
    with open(log_path, "r", encoding="utf-8", errors="replace") as f:
        text = f.read()
    m_p = re.search(r"\[Offline\]\s+Packed\s+\(mc=4, c=0,1,2,3\):\s+(\d+)\s+entries", text)
    m_b1 = re.search(r"\[Offline\]\s+Bao-A1\s+\(mc=3, c=0,0,0\)\s*:\s+(\d+)\s+entries", text)
    m_b2 = re.search(r"\[Offline\]\s+Bao-A2\s+\(mc=4, c=0,0,0,0\):\s+(\d+)\s+entries", text)
    if m_p:
        h_sizes["p"] = int(m_p.group(1))
    if m_b1:
        h_sizes["b1"] = int(m_b1.group(1))
    if m_b2:
        h_sizes["b2"] = int(m_b2.group(1))
    return h_sizes


def run_cross_check(cpu_csv: str, gpu_csv: str) -> None:
    with open(cpu_csv, "r", newline="") as fc:
        c_rows = list(csv.DictReader(fc))
    with open(gpu_csv, "r", newline="") as fg:
        g_rows = list(csv.DictReader(fg))
    assert len(c_rows) == len(g_rows), f"Row count mismatch: CPU={len(c_rows)} vs GPU={len(g_rows)}"
    skip = ("_sec", "_npre", "_pre36", "_pre40", "_pre44", "_pre48", "_pre52")
    cols = [k for k in c_rows[0].keys() if not k.endswith(skip)]
    diffs = []
    for i, (cr, gr) in enumerate(zip(c_rows, g_rows)):
        for col in cols:
            if cr[col] != gr[col]:
                diffs.append((i + 1, col, cr[col], gr[col]))
    total_cells = len(c_rows) * len(cols)
    print(f"[CROSS-CHECK] Runs={len(c_rows)} | Deterministic cols={len(cols)} | "
          f"Total cells={total_cells} | Exact matches={total_cells - len(diffs)} | Diffs={len(diffs)}")
    if diffs:
        print("  FIRST 10 DIFFS:", diffs[:10])
        sys.exit(1)
    print("[CROSS-CHECK] PASS: 100.000% BIT-EXACT CPU-vs-GPU IDENTITY CONFIRMED!")


def run_audit_5r(csv_path: str, log_path: str, margin_pp: float, n_boot: int) -> None:
    h_sizes = parse_h_sizes_from_log(log_path)
    assert all(k in h_sizes for k in ("p", "b1", "b2")), f"Could not parse all 3 |H| sizes from {log_path}: {h_sizes}"
    with open(csv_path, "r", newline="") as f:
        rows = list(csv.DictReader(f))
    N = len(rows)
    assert N > 0, "Empty CSV"
    margin_frac = margin_pp / 100.0

    def arr_i(col):
        return np.array([int(r[col]) for r in rows], dtype=np.int64)

    def arr_f(col):
        return np.array([float(r[col]) for r in rows], dtype=np.float64)

    MC_VAL = {"p": 4, "b1": 3, "b2": 4}
    NAMES = {
        "p":  "Packed (mc=4, c=0,1,2,3, D=2^16, 16 translates)",
        "b1": "Scaled-Bao A1 (mc=3, c=0,0,0, D=2^16, 1 translate)",
        "b2": "Scaled-Bao A2 (mc=4, c=0,0,0,0, D=2^20, 1 translate)",
    }

    mks = [r["mk_hex"] for r in rows]
    unique_mks = sorted(set(mks))
    n_unique = len(unique_mks)
    is_fixed = n_unique < N

    print("=" * 100)
    print(f"INDEPENDENT PYTHON AUDIT (5-ROUND CMR SR(5,4,4,4)): {csv_path}")
    print(f"  N_runs = {N} | Unique 64-bit keys = {n_unique} | Mode = {'FIXED-KEY REPEATED STRUCTURES' if is_fixed else 'RANDOM KEYS'}")
    print(f"  CMR |H| sizes from log: Packed={h_sizes['p']}, Bao-A1={h_sizes['b1']}, Bao-A2={h_sizes['b2']}")
    print(f"  Margin = +/-{margin_pp:.2f} pp | Bootstrap B = {n_boot}")
    print("=" * 100)

    print(f"[Integrity] Wrong keys accepted: p={arr_i('p_wrong').sum()}, b1={arr_i('b1_wrong').sum()}, b2={arr_i('b2_wrong').sum()}")
    assert arr_i("p_wrong").sum() == 0
    assert arr_i("b1_wrong").sum() == 0
    assert arr_i("b2_wrong").sum() == 0

    p_theory = 1.0 - math.exp(-1.0)
    for tag in ("p", "b1", "b2"):
        raw = int(arr_i(f"{tag}_raw").sum())
        rec = int(arr_i(f"{tag}_rec").sum())
        ok = int(arr_i(f"{tag}_ok").sum())
        col = int(arr_i(f"{tag}_col").sum())
        lo, hi = wilson_ci95(ok, N)
        rate = ok / N
        z = (rate - p_theory) / math.sqrt(p_theory * (1.0 - p_theory) / N)
        pval = 2.0 * normal_sf(abs(z))
        sb_ok = arr_i(f"{tag}_sb").sum() / ok if ok else 0.0
        hp_ok = arr_i(f"{tag}_hp").sum() / ok if ok else 0.0
        sec_ok = arr_f(f"{tag}_sec").sum() / ok if ok else 0.0
        print(f"  [{NAMES[tag]}]")
        print(f"    Funnel : raw={raw}/{N} | rec={rec}/{N} (col_bkt={col}) | key_ok={ok}/{N} "
              f"({100*rate:.3f}%, Wilson95 [{100*lo:.3f}%, {100*hi:.3f}%])")
        print(f"    vs 1-1/e (63.212%): z={z:+.3f}, two-sided p={pval:.4g} | "
              f"Cost/ok: {sb_ok:.4e} SB, {hp_ok:.4e} H-prb, {sec_ok:.4f} gpu-s")
        assert raw == rec == ok, f"Funnel drop detected for {tag}: raw={raw}, rec={rec}, ok={ok}"

    print()
    for cmp_label, btag in (
        ("[A1] EQUAL DATA (D=2^16, identical CTs): Packed vs Scaled-Bao A1", "b1"),
        ("[A2] DATA SAVINGS (equal mc=4, |H|~2^20): Packed(D=2^16) vs Scaled-Bao A2(D=2^20)", "b2"),
    ):
        ok_p = arr_i("p_ok")
        ok_b = arr_i(f"{btag}_ok")
        n11 = int(np.sum((ok_p == 1) & (ok_b == 1)))
        n10 = int(np.sum((ok_p == 1) & (ok_b == 0)))
        n01 = int(np.sum((ok_p == 0) & (ok_b == 1)))
        n00 = int(np.sum((ok_p == 0) & (ok_b == 0)))
        diff = (n10 - n01) / N
        p10, p01 = n10 / N, n01 / N
        se = math.sqrt(max(0.0, (p10 + p01 - diff * diff) / N))
        ci90 = (diff - 1.6448536269514722 * se, diff + 1.6448536269514722 * se)
        ci95 = (diff - 1.9599639845400540 * se, diff + 1.9599639845400540 * se)
        tost_p = max(normal_sf((diff + margin_frac) / se), normal_sf((margin_frac - diff) / se)) if se > 0 else 0.0
        pass90 = (ci90[0] >= -margin_frac) and (ci90[1] <= margin_frac)
        pass95 = (ci95[0] >= -margin_frac) and (ci95[1] <= margin_frac)
        mcn_z = (n10 - n01) / math.sqrt(n10 + n01) if (n10 + n01) > 0 else 0.0
        mcn_p = 2.0 * normal_sf(abs(mcn_z))
        rng = np.random.default_rng(20261208)
        dvec = ok_p - ok_b
        b_diffs = np.mean(dvec[rng.integers(0, N, size=(n_boot, N))], axis=1)
        b_lo, b_hi = np.quantile(b_diffs, [0.025, 0.975])
        print("-" * 100)
        print(cmp_label)
        print(f"  2x2: both_ok={n11} | only_packed={n10} | only_bao={n01} | both_fail={n00} | disc={100*(p10+p01):.3f}%")
        print(f"  Diff = {100*diff:+.3f} pp (SE={100*se:.3f} pp)")
        print(f"  90% CI [{100*ci90[0]:+.3f}, {100*ci90[1]:+.3f}] pp | 95% CI [{100*ci95[0]:+.3f}, {100*ci95[1]:+.3f}] pp "
              f"| Boot95 [{100*b_lo:+.3f}, {100*b_hi:+.3f}] pp")
        print(f"  TOST (+/-{margin_pp:.2f} pp, alpha=0.05): {'PASS' if pass90 else 'FAIL'} (p={tost_p:.4g}) | "
              f"Strict 95%: {'PASS' if pass95 else 'FAIL'} | McNemar z={mcn_z:+.3f} (p={mcn_p:.4g})")

    # If fixed-key mode: full within-key vs between-key decomposition & homogeneity tests!
    if is_fixed:
        by_key = defaultdict(list)
        for idx, r in enumerate(rows):
            by_key[(int(r["key_id"]), r["mk_hex"])].append(idx)
        keys_sorted = sorted(by_key.keys())
        K = len(keys_sorted)
        Rs = [len(by_key[k]) for k in keys_sorted]
        assert len(set(Rs)) == 1, f"Unequal structures per key: {Rs}"
        R = Rs[0]
        print()
        print("=" * 100)
        print(f"[FIXED-KEY WITHIN-KEY vs BETWEEN-KEY DECOMPOSITION] K = {K} fixed keys x R = {R} disjoint structures")
        print("=" * 100)
        print("  Key |       mk_hex     | Pack ok/R (rate%) [Wilson95]    | BaoA1 ok/R (rate%) | BaoA2 ok/R (rate%) | P-A1(pp) | P_fp48 | B1_fp52 | B2_fp48")
        print("  ----+------------------+---------------------------------+--------------------+--------------------+----------+--------+---------+--------")
        ok_k = {t: np.zeros(K, dtype=np.float64) for t in ("p", "b1", "b2")}
        fp_k = {t: np.zeros(K, dtype=np.float64) for t in ("p", "b1", "b2")}
        diff_a1_k = np.zeros(K, dtype=np.float64)
        diff_a2_k = np.zeros(K, dtype=np.float64)
        for ki, (kid, mk) in enumerate(keys_sorted):
            idxs = by_key[(kid, mk)]
            s_p = sum(int(rows[i]["p_ok"]) for i in idxs)
            s_b1 = sum(int(rows[i]["b1_ok"]) for i in idxs)
            s_b2 = sum(int(rows[i]["b2_ok"]) for i in idxs)
            f_p = sum(int(rows[i]["p_fp48"]) for i in idxs)
            f_b1 = sum(int(rows[i]["b1_fp52"]) for i in idxs)
            f_b2 = sum(int(rows[i]["b2_fp48"]) for i in idxs)
            ok_k["p"][ki] = s_p
            ok_k["b1"][ki] = s_b1
            ok_k["b2"][ki] = s_b2
            fp_k["p"][ki] = f_p
            fp_k["b1"][ki] = f_b1
            fp_k["b2"][ki] = f_b2
            diff_a1_k[ki] = (s_p - s_b1) / R
            diff_a2_k[ki] = (s_p - s_b2) / R
            lo, hi = wilson_ci95(s_p, R)
            print(f"  {kid:3d} | {mk} | {s_p:4d}/{R} ({100*s_p/R:5.2f}%) [{100*lo:5.2f},{100*hi:5.2f}] | "
                  f"{s_b1:4d}/{R} ({100*s_b1/R:5.2f}%)   | {s_b2:4d}/{R} ({100*s_b2/R:5.2f}%)   | "
                  f"{100*(s_p-s_b1)/R:+7.2f}  | {f_p:6d} | {f_b1:7d} | {f_b2:7d}")
        print()
        for tag, lbl in (("p", "Packed"), ("b1", "Bao-A1"), ("b2", "Bao-A2")):
            rates = ok_k[tag] / R
            pbar = float(np.mean(rates))
            obs_var = float(np.var(rates, ddof=1))
            binom_var = pbar * (1.0 - pbar) / R
            chi2_rec = float(np.sum((ok_k[tag] - R * pbar) ** 2 / (R * pbar * (1.0 - pbar))))
            p_chi2_rec = chi2_sf(chi2_rec, K - 1)
            tau2 = max(0.0, obs_var - binom_var)
            # Poisson dispersion across K keys for full-width FP counts
            f_mean = float(np.mean(fp_k[tag]))
            chi2_fp = float(np.sum((fp_k[tag] - f_mean) ** 2 / f_mean)) if f_mean > 0 else 0.0
            p_chi2_fp = chi2_sf(chi2_fp, K - 1) if f_mean > 0 else 1.0
            print(f"  [{lbl:6s}] Mean rate = {100*pbar:.3f}% | Range = [{100*rates.min():.2f}%, {100*rates.max():.2f}%] | "
                  f"Obs SD = {100*math.sqrt(obs_var):.3f} pp vs Binom SD = {100*math.sqrt(binom_var):.3f} pp "
                  f"(excess tau = {100*math.sqrt(tau2):.3f} pp)")
            print(f"           Between-key homogeneity chi2({K-1}) = {chi2_rec:.3f} (p = {p_chi2_rec:.4g}) | "
                  f"Full-width FP Poisson chi2({K-1}) = {chi2_fp:.3f} (p = {p_chi2_fp:.4g}, mean={f_mean:.1f}/key)")
        # Key-cluster SE for paired differences across K fixed keys
        for d_arr, cname in ((diff_a1_k, "Packed - Bao-A1"), (diff_a2_k, "Packed - Bao-A2")):
            md = float(np.mean(d_arr))
            se_k = float(np.std(d_arr, ddof=1) / math.sqrt(K))
            print(f"  [Key-Cluster {cname}] Mean = {100*md:+.3f} pp | Key-cluster SE = {100*se_k:.3f} pp | "
                  f"Per-key range = [{100*d_arr.min():+.2f}, {100*d_arr.max():+.2f}] pp")

    print()
    rng = np.random.default_rng(2026120801)
    idx_mat = rng.integers(0, N, size=(n_boot, N))
    for tag in ("p", "b1", "b2"):
        widths = (36, 40, 44, 48, 52) if tag == "b1" else (36, 40, 44, 48)
        H = float(h_sizes[tag])
        npost = arr_i(f"{tag}_npost").astype(np.float64) * H
        npre = arr_i(f"{tag}_npre").astype(np.float64) * H
        print("=" * 100)
        print(f"[INDEPENDENT FP AUDIT] {NAMES[tag]} (|H| = {int(H)})")
        print("=" * 100)
        for b in widths:
            fpo = arr_i(f"{tag}_fp{b}").astype(np.float64)
            fpr = arr_i(f"{tag}_pre{b}").astype(np.float64)
            mod = 2.0 ** (-b)
            s_fpo, s_npo = fpo.sum(), npost.sum()
            s_fpr, s_npr = fpr.sum(), npre.sum()
            r_po = s_fpo / s_npo
            r_pr = s_fpr / s_npr
            b_po, b_pr, b_ra = [], [], []
            for start in range(0, n_boot, 200):
                sl = idx_mat[start:start + 200]
                bp_f = fpo[sl].sum(axis=1)
                bp_n = npost[sl].sum(axis=1)
                bq_f = fpr[sl].sum(axis=1)
                bq_n = npre[sl].sum(axis=1)
                rp_v = bp_f / bp_n
                rq_v = bq_f / bq_n
                b_po.append(rp_v / mod)
                b_pr.append(rq_v / mod)
                valid = bq_f > 0
                if np.any(valid):
                    b_ra.append(rp_v[valid] / rq_v[valid])
            b_po = np.concatenate(b_po)
            b_pr = np.concatenate(b_pr)
            b_ra = np.concatenate(b_ra) if b_ra else np.array([])
            po_lo, po_hi = np.quantile(b_po, [0.025, 0.975])
            pr_lo, pr_hi = np.quantile(b_pr, [0.025, 0.975])
            z_po = int(np.sum(fpo == 0))
            z_pr = int(np.sum(fpr == 0))
            print(f"  b={b}b (M={b//4+MC_VAL[tag]}) | POST: {int(s_fpo):10d} / {s_npo:.4e} (exp {s_npo*mod:10.2f}, "
                  f"rel={r_po/mod:.4f}, boot95 [{po_lo:.4f}, {po_hi:.4f}], z={z_po}/{N})")
            print(f"             | PRE : {int(s_fpr):10d} / {s_npr:.4e} (exp {s_npr*mod:10.2f}, "
                  f"rel={r_pr/mod:.4f}, boot95 [{pr_lo:.4f}, {pr_hi:.4f}], z={z_pr}/{N})")
            if s_fpr > 0 and len(b_ra) >= 40:
                ra_lo, ra_hi = np.quantile(b_ra, [0.025, 0.975])
                print(f"             | POST/PRE = {r_po/r_pr:.4f} (boot95 [{ra_lo:.4f}, {ra_hi:.4f}], valid={len(b_ra)}/{n_boot})")

    print("=" * 100)
    print("[INDEPENDENT CROSS-METHOD POST FP] Packed (16 trans/2^12 dsets) vs Bao-A2 (1 trans/2^16 dsets)")
    print("=" * 100)
    npo_p = arr_i("p_npost").astype(np.float64) * h_sizes["p"]
    npo_b2 = arr_i("b2_npost").astype(np.float64) * h_sizes["b2"]
    for b in (36, 40, 44, 48):
        fp_p = arr_i(f"p_fp{b}").astype(np.float64)
        fp_b2 = arr_i(f"b2_fp{b}").astype(np.float64)
        rat = (fp_p.sum() / npo_p.sum()) / (fp_b2.sum() / npo_b2.sum())
        b_rat = []
        for start in range(0, n_boot, 200):
            sl = idx_mat[start:start + 200]
            r1 = fp_p[sl].sum(axis=1) / npo_p[sl].sum(axis=1)
            r2 = fp_b2[sl].sum(axis=1) / npo_b2[sl].sum(axis=1)
            v = r2 > 0
            if np.any(v):
                b_rat.append(r1[v] / r2[v])
        b_rat = np.concatenate(b_rat)
        lo, hi = np.quantile(b_rat, [0.025, 0.975])
        print(f"  b={b}b (M={b//4+4}) | r_post(Packed)/r_post(Bao-A2) = {rat:.4f} (paired boot95 [{lo:.4f}, {hi:.4f}])")


def run_audit_6r(csv_path: str, log_path: str, n_boot: int) -> None:
    h_sizes = parse_h_sizes_from_log(log_path)
    assert all(k in h_sizes for k in ("p", "b1")), f"Could not parse 6R |H| sizes from {log_path}: {h_sizes}"
    with open(csv_path, "r", newline="") as f:
        rows = list(csv.DictReader(f))
    N = len(rows)
    assert N > 0, "Empty CSV"

    def arr_i(col):
        return np.array([int(r[col]) for r in rows], dtype=np.int64)

    mks = [r["mk_hex"] for r in rows]
    c48s = [r["const48_hex"] for r in rows]
    n_unique_mk = len(set(mks))
    n_unique_c48 = len(set(c48s))
    is_fixed = (n_unique_mk == 1 and N > 1)

    print("=" * 100)
    print(f"INDEPENDENT PYTHON AUDIT (6-ROUND CMR SR(6,4,4,4) 1+3+2): {csv_path}")
    print(f"  N_trials = {N} | Unique keys = {n_unique_mk} | Unique const48 = {n_unique_c48} | "
          f"Mode = {'FIXED-KEY REPEATED STRUCTURES' if is_fixed else 'DISTINCT RANDOM KEYS'}")
    print(f"  CMR |H| sizes from log: Packed={h_sizes['p']}, Bao-A1={h_sizes['b1']}")
    print("=" * 100)

    if is_fixed:
        assert n_unique_c48 == N, f"Duplicate const48 in fixed-key 6R run: {n_unique_c48}/{N}"
    else:
        assert n_unique_mk == N, f"Duplicate keys in random-key 6R run: {n_unique_mk}/{N}"

    assert arr_i("p_wrong").sum() == 0
    assert arr_i("b1_wrong").sum() == 0
    print(f"[Integrity] Wrong keys accepted: Packed=0, Bao-A1=0 | "
          f"All false matches rejected: Packed={int((arr_i('p_fm_wk0')+arr_i('p_fm_tk0')).sum())}, "
          f"Bao-A1={int((arr_i('b1_fm_wk0')+arr_i('b1_fm_tk0')).sum())}")

    # Per-trial table
    print("\n  Tr | Key | Str |       mk_hex     |  const48_hex | P_raw/cnt | P_ok | P_fp48 | B1_raw/cnt | B1_ok | B1_fp52")
    print("  ---+-----+-----+------------------+--------------+-----------+------+--------+------------+-------+--------")
    for r in rows:
        print(f"  {int(r['trial_id']):2d} | {int(r['key_id']):3d} | {int(r['struct_id']):3d} | "
              f"{r['mk_hex']} | {r['const48_hex']} | "
              f"  {r['p_raw']}/{int(r['p_rawcnt']):2d}    |  {r['p_ok']}   | {int(r['p_fpw48'])+int(r['p_fpt48']):6d} | "
              f"   {r['b1_raw']}/{int(r['b1_rawcnt']):2d}    |   {r['b1_ok']}   | {int(r['b1_fpw52'])+int(r['b1_fpt52']):6d}")
    print()

    p_theory = 1.0 - math.exp(-1.0)
    for tag, lbl, fb in (("p", "Packed (48b)", 48), ("b1", "Scaled-Bao A1 (52b)", 52)):
        raw = int(arr_i(f"{tag}_raw").sum())
        rec = int(arr_i(f"{tag}_rec").sum())
        ok = int(arr_i(f"{tag}_ok").sum())
        col = int(arr_i(f"{tag}_col").sum())
        assert raw == rec == ok, f"6R funnel drop for {tag}: raw={raw}, rec={rec}, ok={ok}"
        lo, hi = wilson_ci95(ok, N)
        p_bin = exact_binom_two_sided_p(ok, N, p_theory)
        f_tot = (arr_i(f"{tag}_fpw{fb}") + arr_i(f"{tag}_fpt{fb}")).astype(np.float64)
        f_mean = float(f_tot.mean())
        f_sd = float(f_tot.std(ddof=1)) if N > 1 else 0.0
        chi2_fp = float(np.sum((f_tot - f_mean) ** 2 / f_mean)) if (N > 1 and f_mean > 0) else 0.0
        p_chi2_fp = chi2_sf(chi2_fp, N - 1) if N > 1 else 1.0
        print(f"  [{lbl}] Funnel: raw={raw}/{N} | rec={rec}/{N} (col={col}) | ok={ok}/{N} "
              f"({100*ok/N:.2f}%, Wilson95 [{100*lo:.2f}%, {100*hi:.2f}%], exact binom p vs 1-1/e = {p_bin:.4g})")
        print(f"    Full-width FP/trial: mean={f_mean:.2f}, SD={f_sd:.2f} (Poisson sqrt(mean)={math.sqrt(f_mean):.2f}), "
              f"range=[{int(f_tot.min())}, {int(f_tot.max())}], Poisson disp chi2({N-1})={chi2_fp:.3f} (p={p_chi2_fp:.4g})")

    ok_p = arr_i("p_ok")
    ok_b = arr_i("b1_ok")
    n11 = int(np.sum((ok_p == 1) & (ok_b == 1)))
    n10 = int(np.sum((ok_p == 1) & (ok_b == 0)))
    n01 = int(np.sum((ok_p == 0) & (ok_b == 1)))
    n00 = int(np.sum((ok_p == 0) & (ok_b == 0)))
    print(f"  [Paired 2x2] both_ok={n11} | only_packed={n10} | only_bao={n01} | both_fail={n00} | "
          f"exact McNemar p = {exact_mcnemar_p(n10, n01):.4g}\n")

    rng = np.random.default_rng(2026120806)
    idx_mat = rng.integers(0, N, size=(n_boot, N))
    for tag, lbl, widths, mc in (
        ("p", "6-Round CMR Packed", (36, 40, 44, 48), 4),
        ("b1", "6-Round CMR Scaled-Bao A1", (36, 40, 44, 48, 52), 3),
    ):
        H = float(h_sizes[tag])
        nwk0 = arr_i(f"{tag}_nwk0").astype(np.float64) * H
        ntk0 = arr_i(f"{tag}_ntk0").astype(np.float64) * H
        nall = nwk0 + ntk0
        npre = arr_i(f"{tag}_npre").astype(np.float64) * H
        print("=" * 100)
        print(f"[INDEPENDENT 6R FP AUDIT] {lbl} (mc={mc}, |H|={int(H)}, N={N}, B={n_boot} trial-cluster bootstrap)")
        print("=" * 100)
        for b in widths:
            fw = arr_i(f"{tag}_fpw{b}").astype(np.float64)
            ft = arr_i(f"{tag}_fpt{b}").astype(np.float64)
            fa = fw + ft
            fp = arr_i(f"{tag}_pre{b}").astype(np.float64)
            mod = 2.0 ** (-b)
            r_all = fa.sum() / nall.sum()
            r_wk0 = fw.sum() / nwk0.sum()
            r_tk0 = ft.sum() / ntk0.sum()
            r_pre = fp.sum() / npre.sum()
            bp_f = fa[idx_mat].sum(axis=1)
            bp_n = nall[idx_mat].sum(axis=1)
            bq_f = fp[idx_mat].sum(axis=1)
            bq_n = npre[idx_mat].sum(axis=1)
            rp_v = bp_f / bp_n
            rq_v = bq_f / bq_n
            po_lo, po_hi = np.quantile(rp_v / mod, [0.025, 0.975])
            pr_lo, pr_hi = np.quantile(rq_v / mod, [0.025, 0.975])
            valid = bq_f > 0
            ra_lo, ra_hi = np.quantile(rp_v[valid] / rq_v[valid], [0.025, 0.975]) if np.any(valid) else (0.0, 0.0)
            print(f"  b={b}b (M={b//4+mc}) | POST(all): {int(fa.sum()):11d} / {nall.sum():.4e} (exp {nall.sum()*mod:10.2f}, "
                  f"rel={r_all/mod:.4f}, boot95 [{po_lo:.4f}, {po_hi:.4f}])")
            print(f"             |   wrong-K0: {int(fw.sum()):11d} (rel={r_wk0/mod:.4f}) | "
                  f"true-K0: {int(ft.sum()):7d} (exp {ntk0.sum()*mod:7.2f}, rel={r_tk0/mod:.4f})")
            print(f"             | PRE (all) : {int(fp.sum()):11d} / {npre.sum():.4e} (exp {npre.sum()*mod:10.2f}, "
                  f"rel={r_pre/mod:.4f}, boot95 [{pr_lo:.4f}, {pr_hi:.4f}])")
            print(f"             | POST/PRE  = {r_all/r_pre:.4f} (boot95 [{ra_lo:.4f}, {ra_hi:.4f}], valid={int(valid.sum())}/{n_boot})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cross-check", nargs=2, metavar=("CPU_CSV", "GPU_CSV"))
    ap.add_argument("--audit-5r", metavar="CSV")
    ap.add_argument("--audit-6r", metavar="CSV")
    ap.add_argument("--log", metavar="LOG_PATH")
    ap.add_argument("--margin-pp", type=float, default=2.0)
    ap.add_argument("--boot", type=int, default=2000)
    args = ap.parse_args()
    if args.cross_check:
        run_cross_check(args.cross_check[0], args.cross_check[1])
    if args.audit_5r:
        assert args.log, "--log is required for --audit-5r"
        run_audit_5r(args.audit_5r, args.log, args.margin_pp, args.boot)
    if args.audit_6r:
        assert args.log, "--log is required for --audit-6r"
        run_audit_6r(args.audit_6r, args.log, args.boot)


if __name__ == "__main__":
    main()
