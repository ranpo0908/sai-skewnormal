# R Code for “Stochastic arrangement increasing property of skew-normal distributions”

This repository contains the R code and supporting files for the paper

 Jiajie Lu, Xiaohu Li (2026).  
 Stochastic arrangement increasing property of skew-normal distributions.  
 Journal of Multivariate Analysis, Volume 212, 105544.  
 DOI [10.1016j.jmva.2025.105544](httpsdoi.org10.1016j.jmva.2025.105544)

The scripts reproduce the numerical examples and data analysis presented in the paper, including simulation studies and real-data experiments on the stochastic arrangement increasing (SAI) property for skew-normal distributions.

---

## Project structure

- `new_data_inc_expd.Rmd` – main R Markdown file for data analysis and figures.
- `requirements.txt` – list of required R packages.
- `data` – folder for raw or processed data used in the examples.
- `scripts` – additional helper scripts, if any.

---

## Dependencies

The analysis was developed and tested in R (version X.Y.Z or later).  
Required R packages are listed in `requirements.txt`

- `tidyr`
- `dplyr`
- `quantmod`
- `sn`
- `ks`
- `ggplot2`
- `MASS`
- `mvtnorm`
- `e1071`
- `nortest`
- `tseries`

You can install them directly in R via

```r
pkgs - scan(requirements.txt, what = character())
to_install - setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)  0) {
  install.packages(to_install)
}
