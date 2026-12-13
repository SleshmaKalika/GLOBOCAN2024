# MIR-HDI Spearman correlation for each site in the full sample and under the
# four restriction schemes, with
#   - the HDI-matched null for Schemes A-C (Figure 2, Supplementary Table S3)
#   - paired bootstrap CIs for delta rho = rho_restricted - rho_full, Schemes A-D
#     (Supplementary Table S2)
#   Scheme A: registry-based incidence (methods 1, 2a, 2b)
#   Scheme B: observed mortality (methods 1, 2a, 2b)
#   Scheme C: independent MIR (A and B)
#   Scheme D: no method 3b in either component
# HDI-matched null: 10,000 random subsets of distinct countries from the full
# sample, with the same number of countries in each HDI quartile as the
# restricted sample. One-sided p = (k + 1) / (N + 1), where k counts subsets
# with a correlation at least as close to zero as the restricted one. P values
# are BH-adjusted across sites within each scheme.

# Input:  data/processed/merged_all_sites.csv, data/raw/country_estimation_methods.csv
# Output: tables/hdi_matched_subsampling.csv, tables/scheme_delta_rho_bootstrap.csv

import csv
import os
from collections import defaultdict

import numpy as np
from scipy import stats

np.random.seed(2024)

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
PROC = os.path.join(BASE, "data", "processed")
TABLES = os.path.join(BASE, "tables")

N_SUB = 10000
N_BOOT = 2000
MIN_CASES = 100
INC_OBS = {"1", "2a", "2b"}
MORT_OBS = {"1", "2a", "2b"}


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {os.path.normpath(path)}")


def spearman_rho(x, y):
    if len(x) < 5:
        return np.nan, 1.0
    rho, p = stats.spearmanr(x, y)
    return rho, p


def benjamini_hochberg(pvals):
    n = len(pvals)
    valid = sorted([(i, p) for i, p in enumerate(pvals) if not np.isnan(p)], key=lambda x: x[1])
    adjusted = [np.nan] * n
    prev = 1.0
    m = len(valid)
    for k, (i, p) in enumerate(reversed(valid)):
        rank = m - k
        prev = min(prev, p * m / rank)
        adjusted[i] = prev
    return adjusted


def fmt(x, digits):
    return "" if np.isnan(x) else round(x, digits)


merged = read_csv(os.path.join(PROC, "merged_all_sites.csv"))
methods = {r["country_code"]: r for r in
           read_csv(os.path.join(BASE, "data", "raw", "country_estimation_methods.csv"))}

# Eligible records: both sexes, individual sites, HDI available, >= 100 cases, ASIR > 0
site_data = defaultdict(list)
for row in merged:
    if row["sex"] != "0" or row["cancer_code"] in ("39", "40"):
        continue
    cc = row["country_code"]
    if cc not in methods or not row["hdi_value"] or not row["mir"]:
        continue
    cases = float(row["cases"])
    if cases < MIN_CASES or float(row["asir"]) <= 0:
        continue
    site_data[(row["cancer_code"], row["short_label"])].append({
        "hdi": float(row["hdi_value"]), "mir": float(row["mir"]), "cc": cc,
        "inc": methods[cc]["incidence_method_code"], "mort": methods[cc]["mortality_method_code"],
        "cases": cases,
    })
sites = sorted(site_data.items(), key=lambda x: int(x[0][0]))
print(f"Sites: {len(sites)}")

# Quartile cut-points from the distinct HDI values of all eligible records
all_hdis = sorted(set(r["hdi"] for rows in site_data.values() for r in rows))
q25, q50, q75 = np.percentile(all_hdis, [25, 50, 75])
print(f"HDI quartile cut-points: {q25:.3f}, {q50:.3f}, {q75:.3f}")


def hdi_quartile(h):
    if h < q25:
        return 0
    if h < q50:
        return 1
    if h < q75:
        return 2
    return 3


def hdi_matched_null(rows, hdis, mirs, idx, rho_full):
    # Returns rho_restricted, null median, null 2.5% and 97.5%, one-sided p
    rho_s, _ = spearman_rho(hdis[idx], mirs[idx])

    restricted_counts = [0, 0, 0, 0]
    for h in hdis[idx]:
        restricted_counts[hdi_quartile(h)] += 1
    full_by_q = defaultdict(list)
    for i, r in enumerate(rows):
        full_by_q[hdi_quartile(r["hdi"])].append(i)
    if any(len(full_by_q[q]) < restricted_counts[q] for q in range(4)):
        return rho_s, np.nan, np.nan, np.nan, np.nan

    null = []
    for _ in range(N_SUB):
        draw = []
        for q in range(4):
            if restricted_counts[q] > 0:
                draw.extend(np.random.choice(full_by_q[q], size=restricted_counts[q], replace=False))
        r, _ = spearman_rho(hdis[draw], mirs[draw])
        if not np.isnan(r):
            null.append(r)
    null = np.array(null)

    # "At least as close to zero": above rho_s if the full-sample correlation is negative
    k = np.sum(null >= rho_s) if rho_full < 0 else np.sum(null <= rho_s)
    p = (k + 1) / (len(null) + 1)
    return rho_s, np.median(null), np.percentile(null, 2.5), np.percentile(null, 97.5), p


# HDI-matched null, Schemes A-C
null_cols = ["n", "rho", "null_median", "null_ci_lo", "null_ci_hi", "p_sub", "p_bh"]
null_results = []
for (code, site_name), rows in sites:
    if len(rows) < 10:
        continue
    hdis = np.array([r["hdi"] for r in rows])
    mirs = np.array([r["mir"] for r in rows])
    rho_full, _ = spearman_rho(hdis, mirs)

    schemes = {
        "A": np.array([i for i, r in enumerate(rows) if r["inc"] in INC_OBS]),
        "B": np.array([i for i, r in enumerate(rows) if r["mort"] in MORT_OBS]),
        "C": np.array([i for i, r in enumerate(rows) if r["inc"] in INC_OBS and r["mort"] in MORT_OBS]),
    }
    out = {"cancer_code": code, "site_name": site_name, "n_full": len(rows), "rho_full": round(rho_full, 4)}

    for s, idx in schemes.items():
        if len(idx) < 5:
            out.update({f"{s}_{c}": "" for c in null_cols})
            continue
        rho_s, med, lo, hi, p = hdi_matched_null(rows, hdis, mirs, idx, rho_full)
        out.update({f"{s}_n": len(idx), f"{s}_rho": round(rho_s, 4), f"{s}_null_median": fmt(med, 4),
                    f"{s}_null_ci_lo": fmt(lo, 4), f"{s}_null_ci_hi": fmt(hi, 4),
                    f"{s}_p_sub": fmt(p, 6), f"{s}_p_bh": ""})

    # check: all countries within the HDI range of the Scheme C countries
    c_idx = schemes["C"]
    if len(c_idx) >= 5:
        lo_h, hi_h = hdis[c_idx].min(), hdis[c_idx].max()
        in_range = (hdis >= lo_h) & (hdis <= hi_h)
        rho_range = spearman_rho(hdis[in_range], mirs[in_range])[0] if in_range.sum() >= 5 else np.nan
        out.update({"C_hdi_range": f"{lo_h:.3f}-{hi_h:.3f}", "C_n_range": int(in_range.sum()),
                    "C_rho_range": fmt(rho_range, 4)})
    else:
        out.update({"C_hdi_range": "", "C_n_range": "", "C_rho_range": ""})
    null_results.append(out)

for s in ["A", "B", "C"]:
    pvals = [float(r[f"{s}_p_sub"]) if r[f"{s}_p_sub"] != "" else np.nan for r in null_results]
    for r, a in zip(null_results, benjamini_hochberg(pvals)):
        r[f"{s}_p_bh"] = fmt(a, 6)

fields = ["cancer_code", "site_name", "n_full", "rho_full"]
fields += [f"{s}_{c}" for s in ["A", "B", "C"] for c in null_cols]
fields += ["C_hdi_range", "C_n_range", "C_rho_range"]
write_csv(os.path.join(TABLES, "hdi_matched_subsampling.csv"), null_results, fields)


# Paired bootstrap for delta rho, Schemes A-D. Countries are resampled with
# replacement; in each resample rho is computed for all resampled countries
# and for the resampled countries that belong to the scheme.
# The ref_* columns come from random subsets of the same size, not matched on HDI. 
boot_cols = ["n", "rho", "p", "delta_rho", "ci_lo", "ci_hi", "ref_median", "ref_ci_lo", "ref_ci_hi"]
boot_results = []
for (code, site_name), rows in sites:
    n_full = len(rows)
    if n_full < 10:
        continue
    hdis = np.array([r["hdi"] for r in rows])
    mirs = np.array([r["mir"] for r in rows])
    rho_full, _ = spearman_rho(hdis, mirs)

    schemes = {
        "A": [i for i, r in enumerate(rows) if r["inc"] in INC_OBS],
        "B": [i for i, r in enumerate(rows) if r["mort"] in MORT_OBS],
        "C": [i for i, r in enumerate(rows) if r["inc"] in INC_OBS and r["mort"] in MORT_OBS],
        "D": [i for i, r in enumerate(rows) if r["inc"] != "3b" and r["mort"] != "3b"],
    }
    out = {"cancer_code": code, "site_name": site_name, "n_full": n_full, "rho_full": round(rho_full, 4)}

    for s, idx in schemes.items():
        n_s = len(idx)
        if n_s < 5:
            out.update({f"{s}_{c}": "" for c in boot_cols})
            continue
        rho_s, p_s = spearman_rho(hdis[idx], mirs[idx])

        deltas = []
        for _ in range(N_BOOT):
            resample = np.random.choice(n_full, size=n_full, replace=True)
            rho_b_full, _ = spearman_rho(hdis[resample], mirs[resample])
            resample_s = resample[np.isin(resample, idx)]
            if len(resample_s) < 5:
                continue
            rho_b_s, _ = spearman_rho(hdis[resample_s], mirs[resample_s])
            if not np.isnan(rho_b_full) and not np.isnan(rho_b_s):
                deltas.append(rho_b_s - rho_b_full)
        ci_lo, ci_hi = np.percentile(deltas, [2.5, 97.5]) if deltas else (np.nan, np.nan)

        ref = []
        for _ in range(N_BOOT):
            rand_idx = np.random.choice(n_full, size=n_s, replace=False)
            rho_r, _ = spearman_rho(hdis[rand_idx], mirs[rand_idx])
            if not np.isnan(rho_r):
                ref.append(rho_r - rho_full)
        if ref:
            ref_med, ref_lo, ref_hi = np.median(ref), np.percentile(ref, 2.5), np.percentile(ref, 97.5)
        else:
            ref_med = ref_lo = ref_hi = np.nan

        out.update({f"{s}_n": n_s, f"{s}_rho": round(rho_s, 4), f"{s}_p": round(p_s, 6),
                    f"{s}_delta_rho": round(rho_s - rho_full, 4),
                    f"{s}_ci_lo": fmt(ci_lo, 4), f"{s}_ci_hi": fmt(ci_hi, 4),
                    f"{s}_ref_median": fmt(ref_med, 4), f"{s}_ref_ci_lo": fmt(ref_lo, 4),
                    f"{s}_ref_ci_hi": fmt(ref_hi, 4)})
    boot_results.append(out)

fields = ["cancer_code", "site_name", "n_full", "rho_full"]
fields += [f"{s}_{c}" for s in ["A", "B", "C", "D"] for c in boot_cols]
write_csv(os.path.join(TABLES, "scheme_delta_rho_bootstrap.csv"), boot_results, fields)

print("\nMedian |delta rho| by scheme:")
for s in ["A", "B", "C", "D"]:
    d = [float(r[f"{s}_delta_rho"]) for r in boot_results if r[f"{s}_delta_rho"] != ""]
    attenuated = sum(1 for r in boot_results if r[f"{s}_delta_rho"] != ""
                     and abs(float(r[f"{s}_rho"])) < abs(float(r["rho_full"])))
    print(f"  {s}: {np.median(np.abs(d)):.3f} ({attenuated} of {len(d)} sites closer to zero)")

for s in ["A", "B", "C"]:
    sig = [r["site_name"] for r in null_results if r[f"{s}_p_bh"] != "" and r[f"{s}_p_bh"] < 0.05]
    print(f"Scheme {s}, BH p < 0.05: {sig if sig else 'none'}")

c_rows = [r for r in null_results if r["C_p_sub"] != ""]
within = [r for r in c_rows if r["C_null_ci_lo"] <= r["C_rho"] <= r["C_null_ci_hi"]]
nominal = [r["site_name"] for r in c_rows if r["C_p_sub"] < 0.05]
outside = [r["site_name"] for r in c_rows if r not in within]
widths = [r["C_null_ci_hi"] - r["C_null_ci_lo"] for r in c_rows]
print(f"Scheme C: {len(within)} of {len(c_rows)} sites within the null interval; "
      f"median interval width {np.median(widths):.2f}; median n {np.median([r['C_n'] for r in c_rows]):.0f}")
print(f"  one-sided p < 0.05: {nominal}")
print(f"  outside the null interval: {outside}")
for r in null_results:
    if r["site_name"] in ("Thyroid", "Ovary"):
        print(f"  {r['site_name']}: full {r['rho_full']}, C {r['C_rho']}, null {r['C_null_ci_lo']} to "
              f"{r['C_null_ci_hi']} (median {r['C_null_median']}), p {r['C_p_sub']}, BH p {r['C_p_bh']}; "
              f"Scheme A p {r['A_p_sub']}, Scheme B p {r['B_p_sub']}")
