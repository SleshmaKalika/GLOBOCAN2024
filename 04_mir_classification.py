# Classify each country's MIR (Supplementary Table S1) and compute, for each
# site, the share of cases by MIR class. Also recomputes the incidence observed
# fraction with incidence method 3a counted as registry-based (sensitivity).
#   independent: incidence and mortality both observed (methods 1, 2a, 2b)
#   derived:     one component computed from the other with a ratio (method 3a, 3b or 3c)
#                - own-data ratio if the method is 3a, otherwise external model
#   separate:    neither of the above (only South Africa: incidence 4, mortality 1)
#
# Input:  data/raw/country_estimation_methods.csv, data/raw/hdi_by_country.csv,
#      data/processed/country_crosswalk.csv, data/processed/merged_all_sites.csv
# Output: tables/country_mir_classification.csv, tables/mir_classification_by_site.csv,
#      tables/composition_3a_reclassified.csv

import csv
import os
import statistics
import unicodedata

import numpy as np

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
RAW = os.path.join(BASE, "data", "raw")
PROC = os.path.join(BASE, "data", "processed")
TABLES = os.path.join(BASE, "tables")
os.makedirs(TABLES, exist_ok=True)

OBSERVED = {"1", "2a", "2b"}
RATIO_METHODS = {"3a", "3b", "3c"}


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {os.path.normpath(path)}")


def sort_key(name):
    return unicodedata.normalize("NFKD", name).encode("ascii", "ignore").decode().lower()


methods = read_csv(os.path.join(RAW, "country_estimation_methods.csv"))
raw_hdi = {r["country_code"]: r["hdi_value"] for r in read_csv(os.path.join(RAW, "hdi_by_country.csv"))}
crosswalk = {r["country_code"]: r for r in read_csv(os.path.join(PROC, "country_crosswalk.csv"))}
merged = read_csv(os.path.join(PROC, "merged_all_sites.csv"))

countries = {}
for m in methods:
    cc = m["country_code"]
    inc, mort = m["incidence_method_code"], m["mortality_method_code"]

    if inc in OBSERVED and mort in OBSERVED:
        mir_class, derived_component = "independent", "none"
    elif inc in RATIO_METHODS:
        mir_class, derived_component = "derived", "incidence from mortality"
    elif mort in RATIO_METHODS:
        mir_class, derived_component = "derived", "mortality from incidence"
    else:
        mir_class, derived_component = "separate", "none"

    if mir_class != "derived":
        ratio_source = "none"
    elif "3a" in (inc, mort):
        ratio_source = "own-data ratio (method 3a)"
    else:
        ratio_source = "external model"

    hdi = crosswalk[cc]["hdi_value"]
    if hdi == "":
        hdi_source = "missing (excluded from HDI analyses)"
    elif raw_hdi.get(cc, "") == "":
        hdi_source = "administering country's HDI"
    else:
        hdi_source = "UNDP"

    countries[cc] = {
        "country": m["country_name"],
        "iso3": m["country_iso3"],
        "un_m49_code": cc,
        "incidence_method": inc,
        "mortality_method": mort,
        "incidence_status": "registry-based" if inc in OBSERVED else "modeled",
        "mortality_status": "observed" if mort in OBSERVED else "modeled",
        "mir_class": mir_class,
        "derived_component": derived_component,
        "derived_ratio_source": ratio_source,
        "method_3b_hdi_scaled": "yes" if "3b" in (inc, mort) else "no",
        "hdi": hdi,
        "hdi_source": hdi_source,
    }

table_s1 = sorted(countries.values(), key=lambda r: sort_key(r["country"]))
write_csv(os.path.join(TABLES, "country_mir_classification.csv"), table_s1, list(table_s1[0].keys()))


def count(field, value):
    return sum(1 for r in table_s1 if r[field] == value)


print(f"Countries: {len(table_s1)}")
print(f"Registry-based incidence: {count('incidence_status', 'registry-based')}, "
      f"observed mortality: {count('mortality_status', 'observed')}")
print(f"Independent MIR: {count('mir_class', 'independent')}, derived: {count('mir_class', 'derived')} "
      f"(own-data {count('derived_ratio_source', 'own-data ratio (method 3a)')}, "
      f"external {count('derived_ratio_source', 'external model')}), "
      f"separate: {count('mir_class', 'separate')}")
print(f"Mortality from incidence: {count('derived_component', 'mortality from incidence')}, "
      f"incidence from mortality: {count('derived_component', 'incidence from mortality')}")
print(f"Method 3b (HDI-scaled) in either component: {count('method_3b_hdi_scaled', 'yes')}")

# Country-level HDI of independent-MIR countries vs all countries with HDI
for label, rows in [("All countries", table_s1),
                    ("Independent MIR", [r for r in table_s1 if r["mir_class"] == "independent"])]:
    h = np.array([float(r["hdi"]) for r in rows if r["hdi"] != ""])
    tiers = {"low/medium": int((h < 0.70).sum()), "high": int(((h >= 0.70) & (h < 0.80)).sum()),
             "very high": int((h >= 0.80).sum())}
    print(f"{label}: n = {len(h)}, median HDI {np.median(h):.2f} "
          f"(IQR {np.percentile(h, 25):.2f}-{np.percentile(h, 75):.2f}), {tiers}")


# Case shares by MIR class for each site (both sexes, 37 sites)
site_rows = [r for r in merged if r["sex"] == "0" and r["cancer_code"] not in ("39", "40")]

by_site = {}
for r in site_rows:
    c = countries.get(r["country_code"])
    if c is None:
        continue
    key = int(r["cancer_code"])
    s = by_site.setdefault(key, {"cancer_code": r["cancer_code"], "site_name": r["short_label"],
                                 "total": 0.0, "independent": 0.0, "derived": 0.0, "method_3b": 0.0,
                                 "mort_from_inc": 0.0, "inc_from_mort": 0.0,
                                 "inc_obs": 0.0, "inc_obs_3a": 0.0, "indep_3a": 0.0})
    cases = float(r["cases"])
    inc, mort = c["incidence_method"], c["mortality_method"]
    s["total"] += cases
    if c["mir_class"] == "independent":
        s["independent"] += cases
    else:
        s["derived"] += cases   # includes South Africa (classified separately)
    if c["method_3b_hdi_scaled"] == "yes":
        s["method_3b"] += cases
    if c["derived_component"] == "mortality from incidence":
        s["mort_from_inc"] += cases
    if c["derived_component"] == "incidence from mortality":
        s["inc_from_mort"] += cases
    if inc in OBSERVED:
        s["inc_obs"] += cases
    if inc in OBSERVED or inc == "3a":
        s["inc_obs_3a"] += cases
        if mort in OBSERVED:
            s["indep_3a"] += cases

class_rows, reclass_rows = [], []
for key in sorted(by_site):
    s = by_site[key]
    t = s["total"]
    class_rows.append({
        "cancer_code": s["cancer_code"], "site_name": s["site_name"], "total_cases": int(t),
        "frac_independent": round(s["independent"] / t, 4),
        "frac_derived": round(s["derived"] / t, 4),
        "frac_method_3b": round(s["method_3b"] / t, 4),
        "frac_mort_from_inc": round(s["mort_from_inc"] / t, 4),
        "frac_inc_from_mort": round(s["inc_from_mort"] / t, 4),
    })
    reclass_rows.append({
        "cancer_code": s["cancer_code"], "site_name": s["site_name"], "total_cases": int(t),
        "inc_obs_frac_original": round(s["inc_obs"] / t, 4),
        "inc_obs_frac_3a_reclass": round(s["inc_obs_3a"] / t, 4),
        "change_inc_obs": round((s["inc_obs_3a"] - s["inc_obs"]) / t, 4),
        "indep_mir_frac_original": round(s["independent"] / t, 4),
        "indep_mir_frac_3a_reclass": round(s["indep_3a"] / t, 4),
        "change_indep_mir": round((s["indep_3a"] - s["independent"]) / t, 4),
    })

write_csv(os.path.join(TABLES, "mir_classification_by_site.csv"), class_rows, list(class_rows[0].keys()))
write_csv(os.path.join(TABLES, "composition_3a_reclassified.csv"), reclass_rows, list(reclass_rows[0].keys()))

changes = [r["change_inc_obs"] for r in reclass_rows]
top = max(reclass_rows, key=lambda r: r["change_inc_obs"])
print(f"Incidence method 3a counted as registry-based: incidence observed fraction up by a median "
      f"of {statistics.median(changes):.2f} (largest {top['change_inc_obs']:.2f}, {top['site_name']})")
