# Country counts by incidence and mortality method (Tables 1 and 2), and for
# each site the share of global cases from countries with observed incidence,
# observed mortality, and both (independent MIR) (Table 3).
# Input:  data/processed/merged_all_sites.csv, data/processed/country_crosswalk.csv
# Output: tables/mortality_composition_by_site.csv, tables/joint_method_crosstab.csv

from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
TABLES_DIR = BASE_DIR / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

OBSERVED = ["1", "2a", "2b"]  
CHINA = 156
STATUSES = ["both_observed", "inc_only_observed", "mort_only_observed", "both_modeled"]


def joint_status(d):
    inc_obs = d["incidence_method_code"].isin(OBSERVED)
    mort_obs = d["mortality_method_code"].isin(OBSERVED)
    return np.select([inc_obs & mort_obs, inc_obs & ~mort_obs, ~inc_obs & mort_obs],
                     STATUSES[:3], default="both_modeled")


crosswalk = pd.read_csv(PROCESSED_DIR / "country_crosswalk.csv", dtype=str)
merged = pd.read_csv(PROCESSED_DIR / "merged_all_sites.csv",
                     dtype={"incidence_method_code": str, "mortality_method_code": str})
df = merged[(merged["sex"] == 0) & (~merged["cancer_code"].isin([39, 40]))].copy()

crosswalk["status"] = joint_status(crosswalk)
df["status"] = joint_status(df)

print("Countries by incidence method:")
print(crosswalk["incidence_method_code"].value_counts().sort_index().to_string())
print("Countries by mortality method:")
print(crosswalk["mortality_method_code"].value_counts().sort_index().to_string())

crosstab = []
for s in STATUSES:
    names = sorted(crosswalk.loc[crosswalk["status"] == s, "country_name"])
    crosstab.append({"joint_status": s, "n_countries": len(names), "country_list": "; ".join(names)})
    print(f"{s}: {len(names)}")
pd.DataFrame(crosstab).to_csv(TABLES_DIR / "joint_method_crosstab.csv", index=False)

rows = []
for code, site in df.groupby("cancer_code"):
    total = site["cases"].sum()
    by_status = {s: site.loc[site["status"] == s, "cases"].sum() for s in STATUSES}
    rows.append({
        "site_name": site["short_label"].iloc[0],
        "site_full_name": site["label"].iloc[0],
        "cancer_code": code,
        "total_global_cases": total,
        "independent_mir_frac": by_status["both_observed"] / total,
        "inc_observed_frac": (by_status["both_observed"] + by_status["inc_only_observed"]) / total,
        "mort_observed_frac": (by_status["both_observed"] + by_status["mort_only_observed"]) / total,
        "cases_both_observed": by_status["both_observed"],
        "cases_inc_only_observed": by_status["inc_only_observed"],
        "cases_mort_only_observed": by_status["mort_only_observed"],
        "cases_both_modeled": by_status["both_modeled"],
    })

out = pd.DataFrame(rows).sort_values("independent_mir_frac").reset_index(drop=True)
out.to_csv(TABLES_DIR / "mortality_composition_by_site.csv", index=False)

for col in ["inc_observed_frac", "mort_observed_frac", "independent_mir_frac"]:
    lo, hi = out.loc[out[col].idxmin()], out.loc[out[col].idxmax()]
    print(f"{col}: median {out[col].median():.3f}, "
          f"range {lo[col]:.3f} ({lo['site_name']}) to {hi[col]:.3f} ({hi['site_name']})")

# Share of all estimated cases (37 sites summed) in independent-MIR countries
total = df["cases"].sum()
indep = df.loc[df["status"] == "both_observed", "cases"].sum()
no_china = df["country_code"] != CHINA
total_nc = df.loc[no_china, "cases"].sum()
indep_nc = df.loc[no_china & (df["status"] == "both_observed"), "cases"].sum()
print(f"Cases in independent-MIR countries: {indep / 1e6:.1f} of {total / 1e6:.1f} million "
      f"({indep / total:.1%}); excluding China {indep_nc / total_nc:.1%}")
print(f"China's share of cases: {1 - total_nc / total:.1%}")
