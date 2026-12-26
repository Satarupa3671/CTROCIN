# Data for the county analysis

The repository contains no data files. The county analysis reads five files, which must be placed at the paths below, relative to the repository root. `run_county_analysis.sh` checks them against `data/SHA256SUMS` before it starts. The simulations need no data.

| Path | Content | Used for |
|---|---|---|
| `data/mortality/Compressed Mortality, 2012.txt` | Deaths and population by county and age class, 2012 | County age-at-death distributions |
| `data/exposure/county_pm25.csv` | Annual county mean PM2.5 (µg/m³), 2000–2018; columns `fips`, `pm25`, `year` | Exposure (2000–2012 average; 2012 and 2000–2016 in sensitivity analyses) |
| `data/confounder/census_county_interpolated.csv` | Census/ACS county covariates by year | 13 of the 19 adjustment variables, the age shares used for imputation, and the groups |
| `data/confounder/brfss_county_interpolated.csv` | Smoking rate and mean body mass index by county and year | 2 adjustment variables |
| `data/confounder/temp_seasonal_county.csv` | Summer and winter mean of daily maximum temperature (K) and maximum relative humidity (%) by county and year | 4 adjustment variables |

Only the 2012 rows of the three covariate files are used.

## Sources and how to obtain the files

### Mortality: CDC WONDER Compressed Mortality File

Source: National Center for Health Statistics, Compressed Mortality File 1999–2016 on the CDC WONDER online database. The file used for the paper is a CDC WONDER export with the following query parameters, as recorded in the notes at the end of the file:

| Parameter | Value |
|---|---|
| Dataset | Compressed Mortality, 1999–2016 |
| Year | 2012 |
| Group by | County; Age Group |
| Show totals | Disabled |
| Show zero values | False |
| Show suppressed | False |
| Rates per | 100,000 |
| Query date | Oct 24, 2023 |

The export notes give the access page as `http://wonder.cdc.gov/cmf-icd10.html`. Export the results as a tab-delimited text file with notes and save it as `data/mortality/Compressed Mortality, 2012.txt`. CDC suppresses counts of 1–9 deaths, and rows with zero deaths are hidden, so an age class with fewer than 10 deaths does not appear; `R/01_preprocess.R` imputes these classes. The reader skips the notes at the end of the file.

A new export has a different query date in its notes and therefore a different checksum, even when the data rows agree. In that case compare the data rows with a colleague's copy, or run with `SKIP_DATA_CHECKSUM=1`.

### Exposure: ensemble PM2.5 model

Source: daily PM2.5 predictions on 1-km grids for the contiguous United States from the ensemble model of Di et al. (2019, *Environment International* 130, 104909), distributed by the NASA Socioeconomic Data and Applications Center (SEDAC) as "Daily and Annual PM2.5 Concentrations for the Contiguous United States, 1-km Grids, Version 1.10 (2000–2016)", doi:10.7927/g2n9-ca10. The file holds annual county means: grid-cell predictions averaged within each county and year.

[author to confirm] The file also contains the years 2017 and 2018, which the cited SEDAC version does not cover, and the code that averaged the grid cells over counties is not in the project archive. State the source of the 2017–2018 values and of the county aggregation. The analysis uses only 2000–2016.

### Census/ACS covariates

`census_county_interpolated.csv` has one row per county and year with `fips`, `NAME`, `land_area`, `year`, `hispanic_pct`, `poverty`, `poverty_mcare`, `population`, `median_house_value`, `blk_pct`, `white_pct`, `native_pct`, `asian_pct`, `no_grad`, `no_grad_mcare`, `median_household_income`, `owner_occupied`, `median_age`, `age_pct_0_14`, `age_pct_15_44`, `age_pct_45_65`, `age_pct_65_plus` and `population_density`.

[author to confirm] The origin of this file (which decennial census and American Community Survey tables, and how values between survey years were interpolated) is not documented in the project archive.

### BRFSS smoking and body mass index

`brfss_county_interpolated.csv` has `fips`, `smoke_rate`, `mean_bmi` and `year`, from the Behavioral Risk Factor Surveillance System.

[author to confirm] The survey years, the county-level aggregation and the interpolation are not documented in the project archive.

### gridMET temperature and humidity

`temp_seasonal_county.csv` has `fips`, `year`, `summer_tmmx`, `summer_rmax`, `winter_tmmx` and `winter_rmax`: seasonal averages of daily maximum temperature (kelvin) and daily maximum relative humidity (percent), from gridMET.

[author to confirm] The definition of the seasons and the code that averaged the gridMET cells over counties are not documented in the project archive.

## Checksums

`data/SHA256SUMS` lists the SHA-256 checksums of the files used for the paper, with paths relative to `data/`:

```text
0e6949d0c02842ea7b4a03f2507b6e8705f21dcf54e84ba98ea842403cd19615  mortality/Compressed Mortality, 2012.txt
f04856b55ec9ccfdd4e0879d96816eef873b6b126b7639200b454bf6bf5f399c  confounder/brfss_county_interpolated.csv
14437f5ae3dd56359ecebe17d1bfbb4d120687f10e4b7f3fff9cb8fe60b8ca6e  confounder/census_county_interpolated.csv
790d6a6d7b2ac8ffe850ff4e189db4a1f445a59f8056157411d286a4af099915  confounder/temp_seasonal_county.csv
b131c8a91b661b641bc5718a0212bcb79ddf16d8983f4e55f10b3273ac9c868e  exposure/county_pm25.csv
```

To check the files by hand:

```bash
cd data && shasum -a 256 -c SHA256SUMS     # or: sha256sum -c SHA256SUMS
```
