# Analysis code: Is adult influenza vaccination higher in Korean districts with more contact with preventive services?

Archived version: https://doi.org/10.5281/zenodo.24626917

Analysis code for a district-level study of adult influenza vaccination coverage in Korea.
The code builds a district-year panel of the age–sex standardised influenza vaccination rate among adults
(Korea Community Health Survey, 229 districts, 2011–2024), fits a spatio-temporal Fay–Herriot model with a BYM2
spatial term in R-INLA, runs the prespecified robustness analyses and produces every number and figure reported in the paper.

No data are included. Source data are public aggregate statistics (Korea Community Health Survey table
DT_INFLUENZA and the Korean Statistical Information Service, https://kosis.kr); the processed district-year
panel is available from the author on reasonable request.

## Inputs (set as environment variables)
| Variable | Content |
|---|---|
| `ST_GPT_DB` | SQLite file of the harmonised district-year research dataset (table `region_year`), opened read-only |
| `ST_FLU_RAW` | Original KOSIS table `DT_INFLUENZA` (JSON) used to take the Jeju and Seogwipo city values |
| `ST_SHP` | District boundary shapefile with a `region` column (default `00_shp/final.shp`) |
| `02_panel/MASTER_시군구_연도_wide.parquet` | District-year master panel read by the panel builder (file name kept as distributed) |

## Order
```bash
python3 04_analysis/FLU/gate/code/06_village_corrections.py     # village sports facility corrections
python3 01_scripts/99FL_flu_fh_prep.py                          # outcome, standard errors, Jeju correction
python3 04_analysis/FLU/build_pool_flu.py                       # covariate pool
python3 04_analysis/FLU/gate/code/10_flu_cell_gate.py           # pre-fit cell checks
python3 04_analysis/FLU/make_sets_flu.py                        # prespecified covariate sets (fixed before fitting)
ST_VER=std3 python3 01_scripts/80_build_disease_panel_v.py FLU  # standardised panel and VIF screening
bash 04_analysis/FLU/run_fh_chain.sh                            # Fay–Herriot models (one R process, one thread)
python3 04_analysis/FLU/90_flu_numbers.py                       # numbers_flu.json
python3 04_analysis/FLU/figs_flu.py                             # Fig. 1–3
```
Models were fitted with R 4.6.0 and R-INLA 25.10.19 (integrated nested Laplace approximation, https://www.r-inla.org), one thread. Newer INLA versions may shift DIC and WAIC values slightly.
Requirements: Python 3.9+ (pandas, numpy, geopandas, matplotlib, pillow, pyarrow), R 4.x with INLA, sf, spdep,
jsonlite, arrow and dplyr.

## Korean identifiers
Some strings in the code are Korean because they are data identifiers: district and province names
(e.g. 제주도제주시, 세종시세종시), source column names of the master panel and the research dataset
(e.g. `vil__계`, `eloc__…고령인구비율…`), keywords read from configuration text in `_st_config.py`,
Korean labels in `_var_labels.json`, and the name of the master panel file. They are listed in `hangul_identifiers.txt`.

## License
MIT. Author: Seongdae Kim, Hongik University (ORCID 0000-0002-1525-0091).
