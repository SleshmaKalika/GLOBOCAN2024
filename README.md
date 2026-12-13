# GLOBOCAN2024
# Observed versus modeled data in GLOBOCAN 2024

Code for "Observed Versus Modeled Data in GLOBOCAN 2024: Variation Across Cancer Sites and Implications for the Mortality-to-Incidence Ratio" (preprint on medRxiv, https://doi.org/10.64898/2026.11.17.26368346).

## Data

Public data from the Global Cancer Observatory (GCO, https://gco.iarc.who.int/today/). HDI values from the UNDP Human Development Report 2023-2024.

`code/python/00_download_data.py` downloads the four files below into `data/raw/`:

| File | Contents |
|---|---|
| `globocan_all_sites_all_countries.csv` | Estimated cases, deaths and age-standardized rates by country, sex and site |
| `country_estimation_methods.csv` | Incidence and mortality method codes for the 186 countries |
| `hdi_by_country.csv` | HDI and HDI group |
| `cancer_sites_dictionary.csv` | Site codes and labels |

## Scripts

| Script | What it does | Paper |
|---|---|---|
| `00_download_data.py` | Downloads the raw files from the GCO API | Data sources |
| `01_clean_and_merge.py` | Merges incidence, mortality, method codes and HDI. Assigns the administering country's HDI to 9 territories and computes MIR = ASMR / ASIR | Data sources |
| `02_incidence_composition.py` | Share of global cases by incidence method for each site | Table 3, Figure 1A |
| `03_mortality_composition.py` | Country counts by method; incidence observed, mortality observed and independent-MIR fractions by site; overall case share in independent-MIR countries | Tables 1 to 3 |
| `04_mir_classification.py` | Classifies each country's MIR as independent, derived (own-data or external ratio) or separate; recomputes the incidence observed fraction with method 3a counted as registry-based | Supplementary Table S1 |
| `05_hdi_share_correlation.py` | Across sites, the correlation between the low- and medium-HDI case share and the incidence observed fraction | Results |
| `06_mir_hdi_schemes.py` | MIR-HDI correlations under Schemes A to D, the paired bootstrap for the change in correlation, and the HDI-matched null | Figure 2, Supplementary Tables S2 and S3 |
| `07_thyroid_influence.py` | Thyroid leave-one-out analysis and the null matched on HDI deciles | Results |
| `08_sensitivity_china_india.py` | Excludes China, India or both | Results |
| `09_sensitivity_method_3a.py` | Scheme A with incidence method 3a counted as registry-based | Results |
| `run_all.py` | Runs scripts 01 to 09 in order | |
| `fig1_composition_twopanel.R` | Figure 1 | |
| `fig2_dotplot_null.R` | Figure 2 | |
| `fig3_thyroid_illustration.R` | Figure 3 | |

## Terms used in the code

- **Observed:** incidence methods 1, 2a and 2b count as registry-based, and mortality methods 1, 2a and 2b as observed. All other methods count as modeled.
- **Independent MIR:** both components observed (41 countries).
- **Derived MIR:** one component computed from the other with a mortality-to-incidence ratio, i.e. method 3a, 3b or 3c (144 countries).
- **Separate:** South Africa (incidence method 4, mortality method 1), which fits neither definition.
- **Eligible records for the MIR-HDI analyses:**
  - both sexes;
  - at least 100 estimated cases;
  - an incidence rate above zero;
  - a known HDI, which excludes DPR Korea.
- **Schemes:**
  - A: registry-based incidence
  - B: observed mortality
  - C: independent MIR
  - D: no method 3b in either component
