# Download GLOBOCAN 2024 estimates, estimation method codes and HDI from the
# Global Cancer Observatory (GCO) API into data/raw/.
# The files used for the paper were downloaded in September 2026. The API can be
# updated by IARC, so a new download may not match those files exactly.

import csv
import json
import os
import time
import urllib.error
import urllib.request

BASE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
RAW_DIR = os.path.join(BASE_DIR, "data", "raw")
os.makedirs(RAW_DIR, exist_ok=True)

API_BASE = "https://gco-api.iarc.fr/api/globocan/v3/2024"
METHODS_SOURCE = "GCO API: gco-api.iarc.fr/api/globocan/v3/2024/meta/populations/all/"


def api_get(endpoint):
    req = urllib.request.Request(f"{API_BASE}/{endpoint}", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def write_rows(filename, header, rows):
    path = os.path.join(RAW_DIR, filename)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"Saved {path} ({len(rows)} rows)")


# Countries, with their incidence and mortality method codes and HDI.
# Codes of 900 and above are regions and income groups, not countries.
populations = api_get("meta/populations/all/")
countries = [p for p in populations if p["country_code"] < 900]
print(f"{len(countries)} countries")

write_rows(
    "country_estimation_methods.csv",
    ["country_name", "country_code", "country_iso3", "incidence_method_code",
     "mortality_method_code", "globocan_edition", "source"],
    [[c["label"], c["country_code"], c.get("country_iso3", ""), c.get("method_incidence", ""),
      c.get("method_mortality", ""), "2024", METHODS_SOURCE] for c in countries],
)

hdi_groups = {"1": "Low", "2": "Medium", "3": "High", "4": "Very High"}
write_rows(
    "hdi_by_country.csv",
    ["country_name", "country_code", "country_iso3", "hdi_value", "hdi_tier"],
    [[c["label"], c["country_code"], c.get("country_iso3", ""), c.get("hdi_value", ""),
      hdi_groups.get(str(c.get("hdi_group", "")), "")] for c in countries],
)

cancers = api_get("meta/cancers/all/")
write_rows(
    "cancer_sites_dictionary.csv",
    ["cancer_code", "label", "short_label", "ICD", "gender"],
    [[c["cancer"], c["label"], c["short_label"], c.get("ICD", ""), c.get("gender", 0)] for c in cancers],
)

# Incidence (type 0) and mortality (type 1) for both sexes, males and females, all sites.
codes = [c["country_code"] for c in countries]
query = "all/?group_CRC=0&include_nmsc=1&include_nmsc_other=1"
data = []
for start in range(0, len(codes), 30):
    batch = codes[start:start + 30]
    try:
        data += api_get(f"data/rate/0_1/0_1_2/{'_'.join(map(str, batch))}/{query}").get("dataset", [])
    except urllib.error.HTTPError as e:
        print(f"Batch starting at {start} failed ({e}); retrying one country at a time")
        for code in batch:
            try:
                data += api_get(f"data/rate/0_1/0_1_2/{code}/{query}").get("dataset", [])
            except Exception as e2:
                print(f"  country {code} failed: {e2}")
            time.sleep(0.3)
    time.sleep(0.5)

write_rows(
    "globocan_all_sites_all_countries.csv",
    ["country_code", "sex", "type", "cancer_code", "total", "total_pop", "asr",
     "crude_rate", "cum_risk_74", "rank"],
    [[r["country_code"], r["sex"], r["type"], r["cancer_code"], r["total"], r["total_pop"],
      r["asr"], r["crude_rate"], r.get("cum_risk_74", ""), r.get("rank", "")] for r in data],
)
print(f"Countries with data: {len(set(r['country_code'] for r in data))}")
