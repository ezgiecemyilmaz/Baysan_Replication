# When the Opposition Comes Knocking

Ezgi Ecem Yılmaz · GU4724 · Fall 2026

[Read the report](essay.pdf)

This project replicates Tables 1 and 2 of Ceren Baysan’s [Persistent Polarizing Effects of Persuasion: Experimental Evidence from Turkey](https://doi.org/10.1257/aer.20201892) (2022). It examines incomplete canvassing and whether campaign effects vary with prior CHP support or changes in that support.

## Reproduce the analysis

Open `Baysan_Replication.Rproj` in RStudio. From the project root, install any missing packages once and run the five scripts in order.

```r
install.packages(c("haven", "dplyr", "fixest", "ggplot2"))
```

```r
source("scripts/01_replication_table1.R")
source("scripts/02_replication_table2.R")
source("scripts/03_extension_cace.R")
source("scripts/04_extension_heterogeneity.R")
source("scripts/05_extension_continuous.R")
```

The scripts write estimates to `output/tables/` and plots to `output/figures/`. Check the `All_Match` column in `table1_validation.csv` and `table2_validation.csv` for comparisons with the published tables at their printed precision.

| Script | Analysis |
| --- | --- |
| 01 | Vote share by campaign and quartile |
| 02 | Turnout overall and by quartile |
| 03 | 2017 canvassing, CACE estimates, and sensitivity to partial contact |
| 04 | Change in CHP vote share between the two 2015 elections |
| 05 | Linear and quadratic interactions with prior CHP support |

## Data

The two Stata files in `data/` come from [Baysan’s replication archive, version 1](https://www.openicpsr.org/openicpsr/project/172061/version/V1/view). They contain neighborhood and ballot-box observations. R reads both directly with `haven`.