# Sensitivity analysis: exclude China, India, or both, and recompute
#   - the incidence observed and independent-MIR fractions for each site
#   - the full-sample MIR-HDI correlation for each site
#
# Input:  data/processed/merged_all_sites.csv
# Output: tables/sensitivity_china_india_composition.csv,
#      tables/sensitivity_china_india_mir_hdi.csv

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
TABLES_DIR = BASE_DIR / "tables"

CHINA, INDIA = 156, 356
SCENARIOS = {"excl_china": {CHINA}, "excl_india": {INDIA}, "excl_both": {CHINA, INDIA}}
OBSERVED = ["1", "2a", "2b"]
MIN_CASES = 100

merged = pd.read_csv(PROCESSED_DIR / "merged_all_sites.csv",
                     dtype={"incidence_method_code": str, "mortality_method_code": str})
df = merged[(merged["sex"] == 0) & (~merged["cancer_code"].isin([39, 40]))].copy()
df["inc_obs"] = df["incidence_method_code"].isin(OBSERVED)
df["indep"] = df["inc_obs"] & df["mortality_method_code"].isin(OBSERVED)

total = df["cases"].sum()
for name, code in [("China", CHINA), ("India", INDIA)]:
    c = df[df["country_code"] == code]
    print(f"{name}: incidence method {c['incidence_method_code'].iloc[0]}, "
          f"mortality method {c['mortality_method_code'].iloc[0]}, {c['cases'].sum() / total:.1%} of cases")


def fractions(d):
    t = d["cases"].sum()
    return t, d.loc[d["inc_obs"], "cases"].sum() / t, d.loc[d["indep"], "cases"].sum() / t


def rho(d):
    if len(d) < 5:
        return len(d), np.nan, np.nan
    r, p = stats.spearmanr(d["mir"], d["hdi_value"])
    return len(d), r, p


comp_rows, rho_rows = [], []
for code, site in df.groupby("cancer_code"):
    base = {"site_name": site["short_label"].iloc[0], "cancer_code": code}

    t0, inc0, ind0 = fractions(site)
    comp = dict(base, total_cases_baseline=t0, inc_obs_frac_baseline=inc0, indep_mir_frac_baseline=ind0)

    eligible = site[(site["cases"] >= MIN_CASES) & (site["asir"] > 0)
                    & site["mir"].notna() & site["hdi_value"].notna()]
    n0, r0, p0 = rho(eligible)
    mir_hdi = dict(base, n_baseline=n0, rho_baseline=r0, p_baseline=p0)

    for s, codes in SCENARIOS.items():
        t, inc, ind = fractions(site[~site["country_code"].isin(codes)])
        comp.update({f"total_cases_{s}": t, f"inc_obs_frac_{s}": inc, f"indep_mir_frac_{s}": ind,
                     f"change_inc_obs_frac_{s}": inc - inc0, f"change_indep_mir_frac_{s}": ind - ind0})
        n, r, p = rho(eligible[~eligible["country_code"].isin(codes)])
        mir_hdi.update({f"n_{s}": n, f"rho_{s}": r, f"p_{s}": p, f"delta_rho_{s}": r - r0})

    comp_rows.append(comp)
    rho_rows.append(mir_hdi)

comp = pd.DataFrame(comp_rows)
mir_hdi = pd.DataFrame(rho_rows)
comp.to_csv(TABLES_DIR / "sensitivity_china_india_composition.csv", index=False)
mir_hdi.to_csv(TABLES_DIR / "sensitivity_china_india_mir_hdi.csv", index=False)

for s in SCENARIOS:
    print(f"{s}: median change in incidence observed fraction {comp[f'change_inc_obs_frac_{s}'].median():+.3f}, "
          f"in independent-MIR fraction {comp[f'change_indep_mir_frac_{s}'].median():+.3f}; "
          f"median |change in rho| {mir_hdi[f'delta_rho_{s}'].abs().median():.4f}")

biggest = comp.loc[comp["change_inc_obs_frac_excl_both"].idxmin()]
print(f"Largest drop, both excluded: {biggest['site_name']} "
      f"{biggest['inc_obs_frac_baseline']:.2f} to {biggest['inc_obs_frac_excl_both']:.2f}")

flips = mir_hdi[(mir_hdi["rho_baseline"] * mir_hdi["rho_excl_both"] < 0)
                | ((mir_hdi["p_baseline"] < 0.05) != (mir_hdi["p_excl_both"] < 0.05))]
print(f"Sites where the correlation changes sign or crosses p = 0.05 (both excluded): "
      f"{flips['site_name'].tolist() if len(flips) else 'none'}")
