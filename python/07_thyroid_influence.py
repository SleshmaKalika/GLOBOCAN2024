# Checks for thyroid, the only site with BH-significant attenuation under Scheme C:
#   1. leave-one-out: drop each independent-MIR country in turn and recompute rho
#   2. HDI-matched null with HDI deciles instead of quartiles
# Input:  data/processed/merged_all_sites.csv, data/raw/country_estimation_methods.csv
# Output: tables/thyroid_leave_one_out.csv, tables/thyroid_influence_summary.csv

import csv
import os
from collections import defaultdict

import numpy as np
from scipy import stats

np.random.seed(2024)

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
PROC = os.path.join(BASE, "data", "processed")
RAW = os.path.join(BASE, "data", "raw")
TABLES = os.path.join(BASE, "tables")

THYROID = "32"
MIN_CASES = 100
N_SUB = 10000
OBSERVED = {"1", "2a", "2b"}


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
        return np.nan
    return stats.spearmanr(x, y)[0]


merged = read_csv(os.path.join(PROC, "merged_all_sites.csv"))
methods = {r["country_code"]: r for r in read_csv(os.path.join(RAW, "country_estimation_methods.csv"))}

# Same eligibility as 06_mir_hdi_schemes.py
rows = []
for row in merged:
    if row["sex"] != "0" or row["cancer_code"] != THYROID:
        continue
    cc = row["country_code"]
    if cc not in methods or not row["hdi_value"] or not row["mir"]:
        continue
    if float(row["cases"]) < MIN_CASES or float(row["asir"]) <= 0:
        continue
    m = methods[cc]
    rows.append({
        "country": m["country_name"], "cc": cc, "hdi": float(row["hdi_value"]),
        "mir": float(row["mir"]), "cases": float(row["cases"]),
        "independent": m["incidence_method_code"] in OBSERVED and m["mortality_method_code"] in OBSERVED,
    })
indep = [r for r in rows if r["independent"]]

hdis = np.array([r["hdi"] for r in rows])
mirs = np.array([r["mir"] for r in rows])
hdis_c = np.array([r["hdi"] for r in indep])
mirs_c = np.array([r["mir"] for r in indep])
rho_full = spearman_rho(hdis, mirs)
rho_c = spearman_rho(hdis_c, mirs_c)
print(f"Thyroid: all countries n = {len(rows)}, rho = {rho_full:.4f}; "
      f"independent MIR n = {len(indep)}, rho = {rho_c:.4f}")


# 1. Leave-one-out
loo = []
for i, r in enumerate(indep):
    keep = np.arange(len(indep)) != i
    rho_i = spearman_rho(hdis_c[keep], mirs_c[keep])
    loo.append({"country": r["country"], "country_code": r["cc"], "hdi": r["hdi"], "mir": r["mir"],
                "cases": r["cases"], "rho_without": round(rho_i, 4), "delta_rho": round(rho_i - rho_c, 4)})
loo.sort(key=lambda x: -abs(x["delta_rho"]))
loo_rhos = [x["rho_without"] for x in loo]
print(f"Leave-one-out rho: {min(loo_rhos):.2f} to {max(loo_rhos):.2f}")
for x in loo[:5]:
    print(f"  without {x['country']}: {x['rho_without']}")


# 2. Decile-matched null. Decile cut-points come from the distinct HDI values of the thyroid records.
cuts = [np.percentile(sorted(set(hdis)), p) for p in range(10, 100, 10)]


def hdi_decile(h):
    for i, b in enumerate(cuts):
        if h < b:
            return i
    return len(cuts)


counts = [0] * 10
for h in hdis_c:
    counts[hdi_decile(h)] += 1
full_by_d = defaultdict(list)
for i, h in enumerate(hdis):
    full_by_d[hdi_decile(h)].append(i)
if any(len(full_by_d[d]) < counts[d] for d in range(10)):
    raise SystemExit("Some HDI deciles have fewer countries than the independent-MIR sample needs")

null = []
for _ in range(N_SUB):
    draw = []
    for d in range(10):
        if counts[d] > 0:
            draw.extend(np.random.choice(full_by_d[d], size=counts[d], replace=False))
    r = spearman_rho(hdis[draw], mirs[draw])
    if not np.isnan(r):
        null.append(r)
null = np.array(null)
p_dec = (np.sum(null >= rho_c) + 1) / (len(null) + 1)
print(f"Decile-matched null: median {np.median(null):.4f}, "
      f"95% {np.percentile(null, 2.5):.4f} to {np.percentile(null, 97.5):.4f}, one-sided p = {p_dec:.6f}")


write_csv(os.path.join(TABLES, "thyroid_leave_one_out.csv"), loo,
          ["country", "country_code", "hdi", "mir", "cases", "rho_without", "delta_rho"])
write_csv(os.path.join(TABLES, "thyroid_influence_summary.csv"), [
    {"analysis": "thyroid_full_sample", "n": len(rows), "value": round(rho_full, 4)},
    {"analysis": "thyroid_independent_mir_rho", "n": len(indep), "value": round(rho_c, 4)},
    {"analysis": "thyroid_loo_rho_min", "n": len(indep) - 1, "value": min(loo_rhos)},
    {"analysis": "thyroid_loo_rho_max", "n": len(indep) - 1, "value": max(loo_rhos)},
    {"analysis": "thyroid_decile_null_p", "n": len(indep), "value": round(p_dec, 6)},
], ["analysis", "n", "value"])
