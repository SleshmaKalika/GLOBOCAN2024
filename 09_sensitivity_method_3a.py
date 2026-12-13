# Sensitivity analysis: Scheme A with incidence method 3a counted as
# registry-based. Same records as 06_mir_hdi_schemes.py.
# Input:  data/processed/merged_all_sites.csv
# Output: tables/sensitivity_3a_scheme_a.csv

from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
TABLES_DIR = BASE_DIR / "tables"

OBSERVED = {"1", "2a", "2b"}
MIN_CASES = 100

df = pd.read_csv(PROCESSED_DIR / "merged_all_sites.csv", dtype={"incidence_method_code": str})
df = df[
    (df["sex"] == 0)
    & (~df["cancer_code"].isin([39, 40]))
    & (df["cases"] >= MIN_CASES)
    & (df["asir"] > 0)
    & df["hdi_value"].notna()
    & df["mir"].notna()
]

rows = []
for (code, site), g in df.groupby(["cancer_code", "short_label"]):
    a = g[g["incidence_method_code"].isin(OBSERVED)]
    a3 = g[g["incidence_method_code"].isin(OBSERVED | {"3a"})]
    rho_full = spearmanr(g["hdi_value"], g["mir"])[0]
    rho_a = spearmanr(a["hdi_value"], a["mir"])[0]
    rho_a3 = spearmanr(a3["hdi_value"], a3["mir"])[0]
    rows.append({
        "cancer_code": code, "site_name": site, "n_full": len(g), "rho_full": round(rho_full, 4),
        "A_n": len(a), "A_rho": round(rho_a, 4), "A_delta_rho": round(rho_a - rho_full, 4),
        "A3a_n": len(a3), "A3a_rho": round(rho_a3, 4), "A3a_delta_rho": round(rho_a3 - rho_full, 4),
    })

out = pd.DataFrame(rows).sort_values("cancer_code")
out.to_csv(TABLES_DIR / "sensitivity_3a_scheme_a.csv", index=False)

print(f"Sites: {len(out)}")
print(f"Median |delta rho|, Scheme A:      {out['A_delta_rho'].abs().median():.3f}")
print(f"Median |delta rho|, Scheme A + 3a: {out['A3a_delta_rho'].abs().median():.3f}")
