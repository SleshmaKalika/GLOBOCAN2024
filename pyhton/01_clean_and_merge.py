# Merge GLOBOCAN incidence and mortality with method codes and HDI, and compute
# MIR = ASMR / ASIR for every country, site and sex.
# Input:  data/raw/*.csv
# Output: data/processed/country_crosswalk.csv, data/processed/merged_all_sites.csv

from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "data" / "raw"
PROCESSED_DIR = BASE_DIR / "data" / "processed"
PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

methods = pd.read_csv(RAW_DIR / "country_estimation_methods.csv", dtype={"mortality_method_code": str})
globocan = pd.read_csv(RAW_DIR / "globocan_all_sites_all_countries.csv")
hdi = pd.read_csv(RAW_DIR / "hdi_by_country.csv")
sites = pd.read_csv(RAW_DIR / "cancer_sites_dictionary.csv")

methods["incidence_method_code"] = methods["incidence_method_code"].astype(str).str.strip()
methods["mortality_method_code"] = methods["mortality_method_code"].astype(str).str.strip()

valid_codes = {"1", "2a", "2b", "3a", "3b", "3c", "4", "5"}
unknown = methods[~methods["incidence_method_code"].isin(valid_codes)]
if len(unknown) > 0:
    raise SystemExit(f"Unknown incidence method codes:\n{unknown}")


# Nine territories have no HDI of their own, they get the HDI of the
# administering country. DPR Korea has no HDI.
ADMINISTERING_COUNTRY = {
    "GUF": "FRA", "GLP": "FRA", "MTQ": "FRA", "REU": "FRA", "PYF": "FRA", "NCL": "FRA",
    "GUM": "USA", "PRI": "USA",
    "CUW": "NLD",
}


def hdi_tier(value):
    # UNDP cut-points
    if pd.isna(value):
        return np.nan
    if value < 0.550:
        return "Low"
    if value < 0.700:
        return "Medium"
    if value < 0.800:
        return "High"
    return "Very High"


hdi_by_iso3 = hdi.set_index("country_iso3")["hdi_value"]
for territory, admin in ADMINISTERING_COUNTRY.items():
    mask = hdi["country_iso3"] == territory
    hdi.loc[mask, "hdi_value"] = hdi_by_iso3[admin]
    hdi.loc[mask, "hdi_tier"] = hdi_tier(hdi_by_iso3[admin])
    print(f"{territory}: HDI {hdi_by_iso3[admin]} from {admin}")

missing = hdi[hdi["hdi_value"].isna()]
print(f"Countries without HDI: {len(missing)} {missing['country_iso3'].tolist()}")

crosswalk = methods[["country_name", "country_code", "country_iso3",
                     "incidence_method_code", "mortality_method_code"]].merge(
    hdi[["country_code", "hdi_value", "hdi_tier"]], on="country_code", how="left")
crosswalk.to_csv(PROCESSED_DIR / "country_crosswalk.csv", index=False)
print(f"Countries: {len(crosswalk)}")


# GLOBOCAN rows: type 0 = incidence, 1 = mortality; sex 0 = both, 1 = male, 2 = female
inc = globocan[globocan["type"] == 0].rename(
    columns={"total": "cases", "asr": "asir", "crude_rate": "crude_incidence_rate"})
mort = globocan[globocan["type"] == 1].rename(
    columns={"total": "deaths", "asr": "asmr", "crude_rate": "crude_mortality_rate"})
inc["sex_label"] = inc["sex"].map({0: "both", 1: "male", 2: "female"})

merged = (
    inc[["country_code", "sex", "sex_label", "cancer_code", "cases", "total_pop", "asir",
         "crude_incidence_rate"]]
    .merge(mort[["country_code", "sex", "cancer_code", "deaths", "asmr", "crude_mortality_rate"]],
           on=["country_code", "sex", "cancer_code"], how="outer")
    .merge(crosswalk, on="country_code", how="left")
    .merge(sites[["cancer_code", "label", "short_label"]], on="cancer_code", how="left")
)

merged["asir"] = pd.to_numeric(merged["asir"], errors="coerce")
merged["asmr"] = pd.to_numeric(merged["asmr"], errors="coerce")
merged["hdi_value"] = pd.to_numeric(merged["hdi_value"], errors="coerce")
merged["mir"] = np.where(merged["asir"] > 0, merged["asmr"] / merged["asir"], np.nan)

print(f"Rows: {len(merged)}, countries: {merged['country_code'].nunique()}")
print(f"Rows without method codes: {merged['incidence_method_code'].isna().sum()}")
print(f"Rows with MIR > 1: {(merged['mir'] > 1).sum()}")
print(f"Rows with cases > 0 but ASIR = 0: {((merged['cases'] > 0) & (merged['asir'] == 0)).sum()}")
# Codes 39 and 40 are the all-cancers totals, the rest are the individual sites
print(f"Individual sites: {merged.loc[~merged['cancer_code'].isin([39, 40]), 'cancer_code'].nunique()}")

merged.to_csv(PROCESSED_DIR / "merged_all_sites.csv", index=False)
print(f"Saved {PROCESSED_DIR / 'merged_all_sites.csv'}")
