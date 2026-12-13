# Across the 37 sites, correlate the share of cases in low- and medium-HDI
# countries (HDI < 0.70) with the incidence observed fraction, first as
# classified and then with incidence method 3a counted as registry-based.
# Input:  data/processed/merged_all_sites.csv, tables/incidence_composition_by_site.csv,
#      tables/composition_3a_reclassified.csv
# Output: tables/hdi_share_by_site.csv, tables/hdi_share_correlation.csv

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
TABLES_DIR = BASE_DIR / "tables"

SEED = 7913
N_BOOT = 10000

merged = pd.read_csv(PROCESSED_DIR / "merged_all_sites.csv")
incidence = pd.read_csv(TABLES_DIR / "incidence_composition_by_site.csv")
reclass = pd.read_csv(TABLES_DIR / "composition_3a_reclassified.csv")

df = merged[(merged["sex"] == 0) & (~merged["cancer_code"].isin([39, 40]))]
df = df.assign(low_medium_cases=df["cases"].where(df["hdi_tier"].isin(["Low", "Medium"]), 0))

share = (
    df.groupby(["cancer_code", "short_label"])
    .agg(total_cases=("cases", "sum"), low_medium_hdi_cases=("low_medium_cases", "sum"))
    .reset_index()
    .rename(columns={"short_label": "site_name"})
)
share["low_medium_hdi_case_share"] = share["low_medium_hdi_cases"] / share["total_cases"]
share = share.merge(incidence[["cancer_code", "observed_frac"]], on="cancer_code")
share = share.merge(reclass[["cancer_code", "inc_obs_frac_3a_reclass"]], on="cancer_code")
share = share.rename(columns={"observed_frac": "observed_fraction",
                              "inc_obs_frac_3a_reclass": "observed_fraction_3a"})

x = share["low_medium_hdi_case_share"].values
y = share["observed_fraction"].values
rho, p = stats.spearmanr(x, y)
rho_3a, p_3a = stats.spearmanr(x, share["observed_fraction_3a"].values)

# Percentile bootstrap CI, resampling sites
rng = np.random.default_rng(SEED)
n = len(share)
boot = np.empty(N_BOOT)
for i in range(N_BOOT):
    idx = rng.choice(n, size=n, replace=True)
    boot[i], _ = stats.spearmanr(x[idx], y[idx])
ci_lo, ci_hi = np.percentile(boot, [2.5, 97.5])

print(f"Sites: {n}")
print(f"Spearman rho = {rho:.2f} (95% CI {ci_lo:.2f} to {ci_hi:.2f}), p = {p:.3f}")
print(f"With incidence method 3a counted as registry-based: rho = {rho_3a:.2f}, p = {p_3a:.1e}")

share[["cancer_code", "site_name", "low_medium_hdi_case_share", "observed_fraction",
       "observed_fraction_3a"]].to_csv(TABLES_DIR / "hdi_share_by_site.csv", index=False)
pd.DataFrame([{
    "rho": rho, "p_value": p, "ci_lower": ci_lo, "ci_upper": ci_hi, "n_sites": n,
    "bootstrap_replicates": N_BOOT, "bootstrap_seed": SEED,
    "rho_3a_reclass": rho_3a, "p_value_3a_reclass": p_3a,
}]).to_csv(TABLES_DIR / "hdi_share_correlation.csv", index=False)
