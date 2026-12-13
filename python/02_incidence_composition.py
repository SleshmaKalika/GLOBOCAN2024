# Incidence estimation method composition by cancer site: the share of global
# estimated new cases (both sexes) that comes from countries using each method.
# Used for Table 3 (incidence observed fraction) and Figure 1A.
# Input:  data/processed/merged_all_sites.csv
# Output: tables/incidence_composition_by_site.csv

from pathlib import Path

import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
TABLES_DIR = BASE_DIR / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["1", "2a", "2b", "3a", "3b", "3c", "4", "5"]
OBSERVED = ["1", "2a", "2b"]        
MODELED = ["3a", "3b", "3c", "4", "5"]

merged = pd.read_csv(PROCESSED_DIR / "merged_all_sites.csv")
df = merged[(merged["sex"] == 0) & (~merged["cancer_code"].isin([39, 40]))].copy()
df["incidence_method_code"] = df["incidence_method_code"].astype(str).str.strip()
print(f"Sites: {df['cancer_code'].nunique()}, countries: {df['country_code'].nunique()}")

comp = (
    df.groupby(["cancer_code", "label", "short_label", "incidence_method_code"])["cases"].sum()
    .reset_index()
    .pivot_table(index=["cancer_code", "label", "short_label"], columns="incidence_method_code",
                 values="cases", fill_value=0)
    .reset_index()
)
for m in METHODS:
    if m not in comp.columns:
        comp[m] = 0

comp["total_global_cases"] = sum(comp[m] for m in METHODS)
comp["observed_frac"] = sum(comp[m] for m in OBSERVED) / comp["total_global_cases"]
comp["modeled_frac"] = sum(comp[m] for m in MODELED) / comp["total_global_cases"]
comp["method_3b_frac"] = comp["3b"] / comp["total_global_cases"]

comp = comp.sort_values("observed_frac").reset_index(drop=True)
comp["rank"] = range(1, len(comp) + 1)

out = comp[["rank", "short_label", "label", "cancer_code", "total_global_cases"] + METHODS
           + ["observed_frac", "modeled_frac", "method_3b_frac"]]
out = out.rename(columns={m: f"cases_method_{m}" for m in METHODS})
out = out.rename(columns={"short_label": "site_name", "label": "site_full_name"})
out.to_csv(TABLES_DIR / "incidence_composition_by_site.csv", index=False)

print(f"Lowest observed fraction: {out.iloc[0]['site_name']} ({out.iloc[0]['observed_frac']:.3f})")
print(f"Highest observed fraction: {out.iloc[-1]['site_name']} ({out.iloc[-1]['observed_frac']:.3f})")
print(f"Median observed fraction: {out['observed_frac'].median():.3f}")
